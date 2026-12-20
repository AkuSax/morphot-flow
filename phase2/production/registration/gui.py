"""Graphical blinded registration review UI for the 288 landmark overlays (s04).

Launch locally with:
    python -m phase2.production.registration.gui

Or run a read-only geometry self-check across all overlay PNGs without opening a window:
    python -m phase2.production.registration.gui --verify-geometry-only

Coordinator scoring stays strictly separate (never accessible to the reviewer UI):
    python -m phase2.production.registration.cli score --csv ... --key-path ...

Design guarantees:
  - Never accepts, loads, reads, or displays ``overlay_key.json``, sample/slide/donor/TMA
    identifiers, automated centroids/offsets, pass/fail outcomes, or accuracy metrics.
  - Detects exact matplotlib inner axes spine rectangles directly from each PNG image and
    maps clicks between canvas coordinates and physical ``[0, 30] um`` coordinates across
    arbitrary window resize, zoom (``1.0x..8.0x``), pan, and High-DPI display scaling.
  - Saves every annotation atomically through ``blinded_review.record_review_mark``,
    preserving ``.bak`` backups, overwrite protection, and append-only JSONL history.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import shutil
from typing import Any

import numpy as np
from PIL import Image

from phase2.production.registration.blinded_review import (
    DEFAULT_WINDOW_UM,
    REVIEW_COLUMNS,
    _is_row_blank,
    _parse_coord,
    assert_no_metadata_leak,
    read_review_csv,
    record_review_mark,
)

DEFAULT_BLINDED_CSV = Path("local/phase2/registration-s03/blinded_review_sheet.csv")
DEFAULT_OVERLAYS_DIR = Path("local/phase2/b1-s01/vm/overlays")
MIN_ZOOM = 1.0
MAX_ZOOM = 8.0
DEFAULT_BOUNDARY_EPS_PX = 0.5


def refuse_key_path(path: Path | str) -> None:
    """Hard-reject any attempt to pass an overlay key file into the reviewer-facing UI."""
    name = Path(path).name.lower()
    if "overlay_key" in name or (name.endswith(".json") and "key" in name):
        raise ValueError(
            f"reviewer UI refuses to access key file {Path(path).name!r}; "
            "pass only the blinded review CSV and overlay PNG directory"
        )


@dataclass(frozen=True)
class PanelBox:
    """Exact inner axes spine rectangle in native PNG image pixels."""

    name: str  # "he" or "tx"
    x0: float
    y0: float
    x1: float
    y1: float

    @property
    def width(self) -> float:
        return self.x1 - self.x0

    @property
    def height(self) -> float:
        return self.y1 - self.y0

    @property
    def aspect_ratio(self) -> float:
        return self.width / self.height if self.height > 0 else 0.0

    def contains(self, img_x: float, img_y: float, *, eps_px: float = DEFAULT_BOUNDARY_EPS_PX) -> bool:
        return (
            (self.x0 - eps_px) <= img_x <= (self.x1 + eps_px)
            and (self.y0 - eps_px) <= img_y <= (self.y1 + eps_px)
        )


@dataclass(frozen=True)
class OverlayGeometry:
    """Detected dual-panel geometry for a single rendered overlay PNG."""

    image_width: int
    image_height: int
    he_panel: PanelBox
    tx_panel: PanelBox
    window_um: float = DEFAULT_WINDOW_UM

    def panel(self, name: str) -> PanelBox:
        if name == "he":
            return self.he_panel
        if name == "tx":
            return self.tx_panel
        raise ValueError(f"panel must be 'he' or 'tx', got {name!r}")

    def to_dict(self) -> dict[str, Any]:
        return {
            "image_width": self.image_width,
            "image_height": self.image_height,
            "window_um": self.window_um,
            "he_panel": {
                "x0": self.he_panel.x0,
                "y0": self.he_panel.y0,
                "x1": self.he_panel.x1,
                "y1": self.he_panel.y1,
                "width": self.he_panel.width,
                "height": self.he_panel.height,
                "aspect_ratio": round(self.he_panel.aspect_ratio, 6),
            },
            "tx_panel": {
                "x0": self.tx_panel.x0,
                "y0": self.tx_panel.y0,
                "x1": self.tx_panel.x1,
                "y1": self.tx_panel.y1,
                "width": self.tx_panel.width,
                "height": self.tx_panel.height,
                "aspect_ratio": round(self.tx_panel.aspect_ratio, 6),
            },
        }


@dataclass(frozen=True)
class DisplayTransform:
    """Exact invertible mapping between native image pixels and Tkinter canvas coords.

    Supports arbitrary window resize, zoom, pan, and High-DPI display scaling without
    altering the underlying physical ``[0, window_um]`` coordinates.
    """

    canvas_width: float
    canvas_height: float
    image_width: int
    image_height: int
    zoom: float = 1.0
    pan_x: float = 0.0
    pan_y: float = 0.0
    dpi_scale: float = 1.0

    def __post_init__(self) -> None:
        if self.canvas_width <= 0 or self.canvas_height <= 0:
            raise ValueError("canvas dimensions must be positive")
        if self.image_width <= 0 or self.image_height <= 0:
            raise ValueError("image dimensions must be positive")
        if not math.isfinite(self.zoom) or self.zoom < MIN_ZOOM or self.zoom > MAX_ZOOM:
            raise ValueError(f"zoom must be in [{MIN_ZOOM}, {MAX_ZOOM}], got {self.zoom}")
        if not math.isfinite(self.dpi_scale) or self.dpi_scale <= 0:
            raise ValueError(f"dpi_scale must be positive, got {self.dpi_scale}")

    @property
    def fit_scale(self) -> float:
        return min(self.canvas_width / self.image_width, self.canvas_height / self.image_height)

    @property
    def scale(self) -> float:
        return self.fit_scale * self.zoom

    @property
    def origin_x(self) -> float:
        return (self.canvas_width - self.image_width * self.scale) / 2.0 + self.pan_x

    @property
    def origin_y(self) -> float:
        return (self.canvas_height - self.image_height * self.scale) / 2.0 + self.pan_y

    def canvas_to_image(self, canvas_x: float, canvas_y: float) -> tuple[float, float]:
        eff_scale = self.scale * self.dpi_scale
        img_x = (canvas_x - self.origin_x * self.dpi_scale) / eff_scale
        img_y = (canvas_y - self.origin_y * self.dpi_scale) / eff_scale
        return img_x, img_y

    def image_to_canvas(self, img_x: float, img_y: float) -> tuple[float, float]:
        eff_scale = self.scale * self.dpi_scale
        canvas_x = (self.origin_x + img_x * self.scale) * self.dpi_scale
        canvas_y = (self.origin_y + img_y * self.scale) * self.dpi_scale
        # Algebraically identical to origin*dpi_scale + img*eff_scale
        _ = eff_scale
        return canvas_x, canvas_y


def _as_rgb_array(image: Image.Image | np.ndarray | Path | str) -> np.ndarray:
    if isinstance(image, (str, Path)):
        with Image.open(image) as im:
            return np.asarray(im.convert("RGB"), dtype=np.uint8)
    if isinstance(image, Image.Image):
        return np.asarray(image.convert("RGB"), dtype=np.uint8)
    if isinstance(image, np.ndarray):
        if image.ndim == 2:
            return np.stack([image, image, image], axis=-1).astype(np.uint8, copy=False)
        if image.ndim == 3 and image.shape[2] >= 3:
            return image[:, :, :3].astype(np.uint8, copy=False)
    raise ValueError("image must be a PIL Image, RGB/grayscale numpy array, or image file path")


def _find_contiguous_runs(indices: np.ndarray) -> list[tuple[int, int]]:
    if indices.size == 0:
        return []
    runs: list[tuple[int, int]] = []
    start = int(indices[0])
    prev = start
    for raw in indices[1:]:
        val = int(raw)
        if val > prev + 1:
            runs.append((start, prev))
            start = val
        prev = val
    runs.append((start, prev))
    return runs


def _weighted_spine_center(profile: np.ndarray, start: int, end: int) -> float:
    """Return the darkness-weighted center coordinate across a contiguous spine run."""
    if start == end:
        return float(start)
    seg = profile[start : end + 1].astype(np.float64)
    total = float(seg.sum())
    if total <= 0.0:
        return float(start + end) / 2.0
    coords = np.arange(start, end + 1, dtype=np.float64)
    return float((coords * seg).sum() / total)


def detect_panel_boxes(
    image: Image.Image | np.ndarray | Path | str,
    *,
    window_um: float = DEFAULT_WINDOW_UM,
    dark_threshold: int = 60,
) -> OverlayGeometry:
    """Detect the exact inner axes spine rectangles of the H&E and transcript panels.

    Matches the dual-axes layout produced by ``phase2.b1.overlays.render`` (``figsize=(8, 4),
    dpi=110`` -> ``880x440`` PNG with black rectangular spines), while remaining general to
    other render resolutions and aspect-preserving rescalings.
    """
    if not math.isfinite(window_um) or window_um <= 0.0:
        raise ValueError(f"window_um must be finite and positive, got {window_um}")
    rgb = _as_rgb_array(image)
    height, width = int(rgb.shape[0]), int(rgb.shape[1])
    if width < 64 or height < 32:
        raise ValueError(f"overlay image too small for dual-panel detection: {width}x{height}")

    dark = (rgb[:, :, 0] < dark_threshold) & (rgb[:, :, 1] < dark_threshold) & (rgb[:, :, 2] < dark_threshold)
    half_w = width // 2

    # Step 1: Detect the shared top and bottom horizontal spines that span both halves.
    left_row_counts = dark[:, :half_w].sum(axis=1)
    right_row_counts = dark[:, half_w:].sum(axis=1)
    min_h_span = 0.65 * half_w
    h_candidates = np.where((left_row_counts >= min_h_span) & (right_row_counts >= min_h_span))[0]
    h_runs = _find_contiguous_runs(h_candidates)
    if len(h_runs) < 2:
        raise ValueError(
            f"failed to detect top/bottom panel spines in {width}x{height} overlay "
            f"(found {len(h_runs)} horizontal run(s))"
        )
    # Pick outermost top and bottom spines if extra lines exist.
    h_profile = (left_row_counts + right_row_counts).astype(np.float64)
    y0 = _weighted_spine_center(h_profile, h_runs[0][0], h_runs[0][1])
    y1 = _weighted_spine_center(h_profile, h_runs[-1][0], h_runs[-1][1])
    span_y = y1 - y0
    if span_y < 0.30 * height:
        raise ValueError(f"detected horizontal panel span too small: {span_y:.2f} px in height {height}")

    # Step 2: Detect the 4 vertical spines strictly inside [y0, y1] (left panel x0..x1, right panel x2..x3).
    iy0 = max(0, int(math.floor(y0)))
    iy1 = min(height - 1, int(math.ceil(y1)))
    band = dark[iy0 : iy1 + 1, :]
    col_counts = band.sum(axis=0)
    min_v_span = 0.90 * (iy1 - iy0 + 1)
    v_candidates = np.where(col_counts >= min_v_span)[0]
    v_runs = _find_contiguous_runs(v_candidates)
    v_profile = col_counts.astype(np.float64)
    v_edges: list[float] = []
    for s, e in v_runs:
        if (e - s) <= 4:
            v_edges.append(_weighted_spine_center(v_profile, s, e))
        else:
            # Handle solid-dark / all-black panels (e.g. out-of-bounds tissue crop)
            # where the entire panel interior meets the dark threshold: its exact
            # left and right spine edges are the run endpoints ``s`` and ``e``.
            v_edges.append(float(s))
            v_edges.append(float(e))
    if len(v_edges) != 4:
        raise ValueError(
            f"expected 4 vertical panel spines (2 panels x 2 edges), found {len(v_edges)} "
            f"in {width}x{height} overlay (runs={v_runs})"
        )

    x0, x1, x2, x3 = v_edges

    he_panel = PanelBox(name="he", x0=x0, y0=y0, x1=x1, y1=y1)
    tx_panel = PanelBox(name="tx", x0=x2, y0=y0, x1=x3, y1=y1)

    for panel in (he_panel, tx_panel):
        if panel.width <= 0 or panel.height <= 0:
            raise ValueError(f"degenerate {panel.name} panel box: {panel}")
        if not (0.95 <= panel.aspect_ratio <= 1.05):
            raise ValueError(
                f"{panel.name} panel aspect ratio out of square bounds: {panel.aspect_ratio:.4f}"
            )
    if abs(he_panel.width - tx_panel.width) > 3.0:
        raise ValueError(
            f"left/right panel width mismatch: he={he_panel.width:.2f} vs tx={tx_panel.width:.2f}"
        )
    if tx_panel.x0 <= he_panel.x1:
        raise ValueError(f"overlapping panels: he.x1={he_panel.x1:.2f}, tx.x0={tx_panel.x0:.2f}")

    return OverlayGeometry(
        image_width=width,
        image_height=height,
        he_panel=he_panel,
        tx_panel=tx_panel,
        window_um=float(window_um),
    )


def image_to_um(
    img_x: float,
    img_y: float,
    geometry: OverlayGeometry,
    *,
    boundary_eps_px: float = DEFAULT_BOUNDARY_EPS_PX,
) -> tuple[str, float, float] | None:
    """Convert native PNG pixel coordinates to ``(panel, x_um, y_um)`` or ``None`` if outside."""
    if not (math.isfinite(img_x) and math.isfinite(img_y)):
        return None
    for panel in (geometry.he_panel, geometry.tx_panel):
        if panel.contains(img_x, img_y, eps_px=boundary_eps_px):
            x_um = (img_x - panel.x0) / panel.width * geometry.window_um
            y_um = (img_y - panel.y0) / panel.height * geometry.window_um
            x_um = min(geometry.window_um, max(0.0, x_um))
            y_um = min(geometry.window_um, max(0.0, y_um))
            return panel.name, x_um, y_um
    return None


def um_to_image(
    panel_name: str,
    x_um: float,
    y_um: float,
    geometry: OverlayGeometry,
) -> tuple[float, float]:
    """Convert physical ``(panel, x_um, y_um)`` coordinates to native PNG pixel coordinates."""
    panel = geometry.panel(panel_name)
    if not (math.isfinite(x_um) and math.isfinite(y_um)):
        raise ValueError("coordinates must be finite")
    if x_um < 0.0 or x_um > geometry.window_um or y_um < 0.0 or y_um > geometry.window_um:
        raise ValueError(
            f"coordinates ({x_um}, {y_um}) outside [0, {geometry.window_um}] um"
        )
    img_x = panel.x0 + (x_um / geometry.window_um) * panel.width
    img_y = panel.y0 + (y_um / geometry.window_um) * panel.height
    return img_x, img_y


def canvas_to_um(
    canvas_x: float,
    canvas_y: float,
    geometry: OverlayGeometry,
    transform: DisplayTransform,
    *,
    boundary_eps_px: float = DEFAULT_BOUNDARY_EPS_PX,
) -> tuple[str, float, float] | None:
    """Convert Tkinter canvas coordinates directly to ``(panel, x_um, y_um)`` or ``None``."""
    img_x, img_y = transform.canvas_to_image(canvas_x, canvas_y)
    return image_to_um(img_x, img_y, geometry, boundary_eps_px=boundary_eps_px)


def um_to_canvas(
    panel_name: str,
    x_um: float,
    y_um: float,
    geometry: OverlayGeometry,
    transform: DisplayTransform,
) -> tuple[float, float]:
    """Convert physical ``(panel, x_um, y_um)`` coordinates directly to Tkinter canvas coordinates."""
    img_x, img_y = um_to_image(panel_name, x_um, y_um, geometry)
    return transform.image_to_canvas(img_x, img_y)


def verify_overlays_geometry(
    overlays_dir: Path | str,
    *,
    window_um: float = DEFAULT_WINDOW_UM,
) -> dict[str, Any]:
    """Read-only geometry verification over every PNG in ``overlays_dir``.

    Prints zero private metadata; checks that every PNG detects both square axes panels
    cleanly with consistent pixel bounds.
    """
    ov_dir = Path(overlays_dir)
    if not ov_dir.is_dir():
        raise ValueError(f"overlays directory not found: {ov_dir}")
    pngs = sorted(ov_dir.glob("*.png"))
    if not pngs:
        raise ValueError(f"no PNG overlays found in {ov_dir}")

    unique_geometries: set[tuple[Any, ...]] = set()
    failures: list[dict[str, str]] = []
    aspect_ratios: list[float] = []
    first_geom: OverlayGeometry | None = None

    for p in pngs:
        try:
            geom = detect_panel_boxes(p, window_um=window_um)
        except ValueError as exc:
            failures.append({"file": p.name, "error": str(exc)})
            continue
        if first_geom is None:
            first_geom = geom
        sig = (
            geom.image_width,
            geom.image_height,
            round(geom.he_panel.x0, 2),
            round(geom.he_panel.y0, 2),
            round(geom.he_panel.x1, 2),
            round(geom.he_panel.y1, 2),
            round(geom.tx_panel.x0, 2),
            round(geom.tx_panel.y0, 2),
            round(geom.tx_panel.x1, 2),
            round(geom.tx_panel.y1, 2),
        )
        unique_geometries.add(sig)
        aspect_ratios.extend([geom.he_panel.aspect_ratio, geom.tx_panel.aspect_ratio])

    return {
        "verified": len(failures) == 0,
        "n_pngs": len(pngs),
        "n_detected": len(pngs) - len(failures),
        "n_failed": len(failures),
        "n_unique_geometries": len(unique_geometries),
        "min_aspect_ratio": round(min(aspect_ratios), 6) if aspect_ratios else None,
        "max_aspect_ratio": round(max(aspect_ratios), 6) if aspect_ratios else None,
        "sample_geometry": first_geom.to_dict() if first_geom is not None else None,
        "failures": failures[:5],
    }


def restore_from_backup(csv_path: Path | str, *, backup_path: Path | str | None = None) -> Path:
    """Restore a blinded review CSV from its ``.bak`` backup after validating schema."""
    target = Path(csv_path)
    bak = Path(backup_path) if backup_path is not None else target.with_suffix(target.suffix + ".bak")
    refuse_key_path(target)
    refuse_key_path(bak)
    if not bak.is_file():
        raise FileNotFoundError(f"backup file not found: {bak}")
    # Validate backup before replacing target.
    _ = read_review_csv(bak)
    shutil.copy2(bak, target)
    return target


class ReviewSessionController:
    """Headless blinded review session state and persistence controller.

    Holds zero private metadata (no overlay key, sample, slide, donor, TMA, offsets,
    expected answers, pass/fail, or accuracy).
    """

    def __init__(
        self,
        csv_path: Path | str = DEFAULT_BLINDED_CSV,
        overlays_dir: Path | str = DEFAULT_OVERLAYS_DIR,
        *,
        window_um: float = DEFAULT_WINDOW_UM,
        dpi_scale: float = 1.0,
        history_path: Path | str | None = None,
    ) -> None:
        self.csv_path = Path(csv_path)
        self.overlays_dir = Path(overlays_dir)
        refuse_key_path(self.csv_path)
        refuse_key_path(self.overlays_dir)
        if not math.isfinite(window_um) or window_um <= 0.0:
            raise ValueError(f"window_um must be finite and positive, got {window_um}")
        if not math.isfinite(dpi_scale) or dpi_scale <= 0.0:
            raise ValueError(f"dpi_scale must be positive, got {dpi_scale}")

        self.window_um = float(window_um)
        self.dpi_scale = float(dpi_scale)
        self.history_path = Path(history_path) if history_path is not None else None

        if not self.csv_path.is_file():
            raise FileNotFoundError(f"blinded review CSV not found: {self.csv_path}")
        if not self.overlays_dir.is_dir():
            raise FileNotFoundError(f"overlays directory not found: {self.overlays_dir}")

        self.rows: list[dict[str, str]] = read_review_csv(self.csv_path)
        if not self.rows:
            raise ValueError(f"blinded review CSV is empty: {self.csv_path}")
        assert_no_metadata_leak(self.rows, allowed_keys=REVIEW_COLUMNS)

        self.zoom: float = 1.0
        self.pan_x: float = 0.0
        self.pan_y: float = 0.0
        self.pending_he: tuple[float, float] | None = None
        self.pending_tx: tuple[float, float] | None = None
        self._click_history: list[tuple[str, tuple[float, float] | None]] = []
        self.last_message: str = ""

        # Automatically resume from the first incomplete (blank) row.
        first_blank = self._find_first_unreviewed(start=0)
        self.current_index: int = first_blank if first_blank is not None else 0

    @property
    def current_row(self) -> dict[str, str]:
        return self.rows[self.current_index]

    @property
    def current_code(self) -> str:
        return self.current_row["code"].strip()

    @property
    def current_png_path(self) -> Path:
        return self.overlays_dir / f"{self.current_code}.png"

    @property
    def current_is_completed(self) -> bool:
        return not _is_row_blank(self.current_row)

    def saved_marks_for_current(self) -> dict[str, Any]:
        row = self.current_row
        if _is_row_blank(row):
            return {"usable": None, "he": None, "tx": None, "note": ""}
        usable = row["usable(y/n)"].strip().lower()
        note = row["note"].strip()
        if usable in ("n", "no"):
            return {"usable": "n", "he": None, "tx": None, "note": note}
        hx, hok_x = _parse_coord(row["he_x_um"], self.window_um)
        hy, hok_y = _parse_coord(row["he_y_um"], self.window_um)
        tx, tok_x = _parse_coord(row["tx_x_um"], self.window_um)
        ty, tok_y = _parse_coord(row["tx_y_um"], self.window_um)
        he = (hx, hy) if (hok_x and hok_y and hx is not None and hy is not None) else None
        tx_pt = (tx, ty) if (tok_x and tok_y and tx is not None and ty is not None) else None
        return {"usable": usable, "he": he, "tx": tx_pt, "note": note}

    def reload_rows(self) -> None:
        self.rows = read_review_csv(self.csv_path)

    def _find_first_unreviewed(self, *, start: int = 0) -> int | None:
        n = len(self.rows)
        for offset in range(n):
            idx = (start + offset) % n
            if _is_row_blank(self.rows[idx]):
                return idx
        return None

    def make_transform(self, canvas_width: float, canvas_height: float, geometry: OverlayGeometry) -> DisplayTransform:
        return DisplayTransform(
            canvas_width=canvas_width,
            canvas_height=canvas_height,
            image_width=geometry.image_width,
            image_height=geometry.image_height,
            zoom=self.zoom,
            pan_x=self.pan_x,
            pan_y=self.pan_y,
            dpi_scale=self.dpi_scale,
        )

    def handle_canvas_click(
        self,
        canvas_x: float,
        canvas_y: float,
        geometry: OverlayGeometry,
        transform: DisplayTransform,
        *,
        boundary_eps_px: float = DEFAULT_BOUNDARY_EPS_PX,
    ) -> dict[str, Any]:
        hit = canvas_to_um(canvas_x, canvas_y, geometry, transform, boundary_eps_px=boundary_eps_px)
        if hit is None:
            self.last_message = (
                "Click outside panel boundaries. Click inside the left (H&E) "
                "or right (nuclear transcripts) square panel."
            )
            return {"accepted": False, "panel": None, "reason": self.last_message}

        panel_name, x_um, y_um = hit
        if panel_name == "he":
            self._click_history.append(("he", self.pending_he))
            self.pending_he = (x_um, y_um)
            label = "H&E"
        else:
            self._click_history.append(("tx", self.pending_tx))
            self.pending_tx = (x_um, y_um)
            label = "nuclear transcripts"

        self.last_message = f"Marked {label}: ({x_um:.2f}, {y_um:.2f}) um"
        return {
            "accepted": True,
            "panel": panel_name,
            "x_um": x_um,
            "y_um": y_um,
            "message": self.last_message,
        }

    def undo_last_click(self) -> str | None:
        if not self._click_history:
            self.last_message = "Nothing to undo."
            return None
        panel_name, prev_value = self._click_history.pop()
        if panel_name == "he":
            self.pending_he = prev_value
            label = "H&E"
        else:
            self.pending_tx = prev_value
            label = "nuclear transcripts"
        self.last_message = f"Undid last {label} click."
        return panel_name

    def clear_pending(self) -> None:
        self.pending_he = None
        self.pending_tx = None
        self._click_history.clear()
        self.last_message = "Cleared pending marks."

    def save_current_usable(
        self,
        *,
        note: str = "",
        allow_amend_reason: str | None = None,
        advance: bool = True,
    ) -> dict[str, Any]:
        if self.pending_he is None or self.pending_tx is None:
            missing = []
            if self.pending_he is None:
                missing.append("H&E (left panel)")
            if self.pending_tx is None:
                missing.append("nuclear transcripts (right panel)")
            raise ValueError(f"Missing required mark(s): {', '.join(missing)}")

        res = record_review_mark(
            self.csv_path,
            code=self.current_code,
            usable="y",
            he_x_um=self.pending_he[0],
            he_y_um=self.pending_he[1],
            tx_x_um=self.pending_tx[0],
            tx_y_um=self.pending_tx[1],
            note=note,
            allow_amend_reason=allow_amend_reason,
            window_um=self.window_um,
            history_path=self.history_path,
        )
        self.reload_rows()
        self.pending_he = None
        self.pending_tx = None
        self._click_history.clear()
        self.last_message = f"Saved ({res['action']}) for {res['code']}."
        if advance:
            self.jump_next_unreviewed(wrap=True)
        return res

    def save_current_unusable(
        self,
        *,
        reason: str,
        allow_amend_reason: str | None = None,
        advance: bool = True,
    ) -> dict[str, Any]:
        reason_clean = str(reason or "").strip()
        if not reason_clean:
            raise ValueError("A non-empty reason is required to mark an overlay unusable.")
        effective_amend = allow_amend_reason
        if self.current_is_completed and not effective_amend:
            raise PermissionError(
                f"Overlay {self.current_code!r} is already completed; provide allow_amend_reason to amend."
            )
        res = record_review_mark(
            self.csv_path,
            code=self.current_code,
            usable="n",
            note=reason_clean,
            allow_amend_reason=effective_amend,
            window_um=self.window_um,
            history_path=self.history_path,
        )
        self.reload_rows()
        self.pending_he = None
        self.pending_tx = None
        self._click_history.clear()
        self.last_message = f"Marked unusable ({res['action']}) for {res['code']}."
        if advance:
            self.jump_next_unreviewed(wrap=True)
        return res

    def go_to_index(self, index: int) -> None:
        if not (0 <= index < len(self.rows)):
            raise IndexError(f"row index out of range: {index}")
        self.current_index = index
        self.pending_he = None
        self.pending_tx = None
        self._click_history.clear()

    def go_next(self) -> bool:
        if self.current_index + 1 >= len(self.rows):
            self.last_message = "Already at last overlay."
            return False
        self.go_to_index(self.current_index + 1)
        return True

    def go_prev(self) -> bool:
        if self.current_index <= 0:
            self.last_message = "Already at first overlay."
            return False
        self.go_to_index(self.current_index - 1)
        return True

    def jump_next_unreviewed(self, *, wrap: bool = True) -> bool:
        start = (self.current_index + 1) % len(self.rows)
        found = self._find_first_unreviewed(start=start)
        if found is None:
            self.last_message = "All overlays have been reviewed."
            return False
        if not wrap and found < self.current_index:
            self.last_message = "No further unreviewed overlays ahead."
            return False
        self.go_to_index(found)
        return True

    def set_zoom(self, zoom: float) -> float:
        self.zoom = max(MIN_ZOOM, min(MAX_ZOOM, float(zoom)))
        if self.zoom == MIN_ZOOM:
            self.pan_x = 0.0
            self.pan_y = 0.0
        return self.zoom

    def zoom_in(self, factor: float = 1.25) -> float:
        return self.set_zoom(self.zoom * factor)

    def zoom_out(self, factor: float = 1.25) -> float:
        return self.set_zoom(self.zoom / factor)

    def pan_by(self, dx: float, dy: float) -> None:
        self.pan_x += float(dx)
        self.pan_y += float(dy)

    def reset_view(self) -> None:
        self.zoom = 1.0
        self.pan_x = 0.0
        self.pan_y = 0.0

    def progress_summary(self) -> dict[str, Any]:
        """Return strictly aggregate blinded progress (zero private metadata)."""
        n_usable = 0
        n_unusable = 0
        n_invalid = 0
        n_blank = 0
        for row in self.rows:
            if _is_row_blank(row):
                n_blank += 1
                continue
            u = row["usable(y/n)"].strip().lower()
            if u in ("n", "no"):
                n_unusable += 1
            elif u in ("y", "yes"):
                parsed = [
                    _parse_coord(row[col], self.window_um)
                    for col in ("he_x_um", "he_y_um", "tx_x_um", "tx_y_um")
                ]
                if all(ok and val is not None for val, ok in parsed):
                    n_usable += 1
                else:
                    n_invalid += 1
            else:
                n_invalid += 1
        completed = n_usable + n_unusable
        total = len(self.rows)
        return {
            "total": total,
            "completed": completed,
            "remaining": n_blank,
            "usable": n_usable,
            "unusable": n_unusable,
            "invalid": n_invalid,
            "current_index": self.current_index,
            "queue_position": self.current_index + 1,
            "current_code": self.current_code,
            "current_is_completed": self.current_is_completed,
        }


def _enable_windows_dpi_awareness() -> None:
    try:
        import ctypes

        ctypes.windll.shcore.SetProcessDpiAwareness(1)
    except Exception:
        pass


class BlindedReviewApp:
    """Tkinter + Pillow graphical blinded landmark review application."""

    def __init__(self, root: Any, controller: ReviewSessionController) -> None:
        import tkinter as tk
        from tkinter import messagebox, simpledialog

        self._tk = tk
        self._messagebox = messagebox
        self._simpledialog = simpledialog
        self.root = root
        self.controller = controller
        self.root.title("Blinded Registration Review (s04)")
        self.root.geometry("1120x680")
        self.root.minsize(760, 480)

        self._current_image: Image.Image | None = None
        self._current_geometry: OverlayGeometry | None = None
        self._current_transform: DisplayTransform | None = None
        self._photo_image: Any = None
        self._drag_origin: tuple[int, int] | None = None

        self._build_ui()
        self._bind_events()
        self._load_current_overlay()

    def _build_ui(self) -> None:
        tk = self._tk
        top = tk.Frame(self.root, padx=10, pady=6)
        top.pack(fill=tk.X)

        self.header_var = tk.StringVar(value="")
        tk.Label(top, textvariable=self.header_var, font=("Segoe UI", 11, "bold")).pack(side=tk.LEFT)

        self.coords_var = tk.StringVar(value="Hover over a panel to inspect um coordinates")
        tk.Label(top, textvariable=self.coords_var, font=("Consolas", 9)).pack(side=tk.RIGHT)

        self.canvas = tk.Canvas(self.root, bg="#1e1e1e", cursor="crosshair", highlightthickness=0)
        self.canvas.pack(fill=tk.BOTH, expand=True, padx=8, pady=4)

        controls = tk.Frame(self.root, padx=10, pady=6)
        controls.pack(fill=tk.X)

        tk.Button(controls, text="Prev (P)", command=self._on_prev).pack(side=tk.LEFT, padx=2)
        tk.Button(controls, text="Next (N)", command=self._on_next).pack(side=tk.LEFT, padx=2)
        tk.Button(controls, text="Next Unreviewed (J)", command=self._on_jump_unreviewed).pack(side=tk.LEFT, padx=2)
        tk.Button(controls, text="Zoom -", command=self._on_zoom_out).pack(side=tk.LEFT, padx=6)
        tk.Button(controls, text="Zoom +", command=self._on_zoom_in).pack(side=tk.LEFT, padx=2)
        tk.Button(controls, text="Reset (0)", command=self._on_reset_view).pack(side=tk.LEFT, padx=2)
        tk.Button(controls, text="Undo (Ctrl+Z)", command=self._on_undo).pack(side=tk.LEFT, padx=6)
        tk.Button(controls, text="Clear (Esc)", command=self._on_clear).pack(side=tk.LEFT, padx=2)
        tk.Button(controls, text="Mark Unusable (U)", command=self._on_unusable).pack(side=tk.RIGHT, padx=4)
        tk.Button(
            controls,
            text="Save & Next (Enter)",
            command=self._on_save,
            bg="#2e7d32",
            fg="white",
        ).pack(side=tk.RIGHT, padx=4)

        status_bar = tk.Frame(self.root, padx=10, pady=4)
        status_bar.pack(fill=tk.X)
        self.status_var = tk.StringVar(value="")
        tk.Label(status_bar, textvariable=self.status_var, anchor="w").pack(fill=tk.X)

    def _bind_events(self) -> None:
        self.canvas.bind("<Configure>", lambda _e: self._redraw())
        self.canvas.bind("<Button-1>", self._on_left_click)
        self.canvas.bind("<Motion>", self._on_mouse_move)
        self.canvas.bind("<MouseWheel>", self._on_mouse_wheel)
        self.canvas.bind("<Button-2>", self._on_pan_start)
        self.canvas.bind("<B2-Motion>", self._on_pan_drag)
        self.canvas.bind("<Shift-Button-1>", self._on_pan_start)
        self.canvas.bind("<Shift-B1-Motion>", self._on_pan_drag)

        self.root.bind("<Left>", lambda _e: self._on_prev())
        self.root.bind("p", lambda _e: self._on_prev())
        self.root.bind("P", lambda _e: self._on_prev())
        self.root.bind("<Right>", lambda _e: self._on_next())
        self.root.bind("n", lambda _e: self._on_next())
        self.root.bind("N", lambda _e: self._on_next())
        self.root.bind("j", lambda _e: self._on_jump_unreviewed())
        self.root.bind("J", lambda _e: self._on_jump_unreviewed())
        self.root.bind("<plus>", lambda _e: self._on_zoom_in())
        self.root.bind("<equal>", lambda _e: self._on_zoom_in())
        self.root.bind("<minus>", lambda _e: self._on_zoom_out())
        self.root.bind("0", lambda _e: self._on_reset_view())
        self.root.bind("<Control-z>", lambda _e: self._on_undo())
        self.root.bind("<BackSpace>", lambda _e: self._on_undo())
        self.root.bind("<Escape>", lambda _e: self._on_clear())
        self.root.bind("u", lambda _e: self._on_unusable())
        self.root.bind("U", lambda _e: self._on_unusable())
        self.root.bind("<Return>", lambda _e: self._on_save())
        self.root.bind("s", lambda _e: self._on_save())
        self.root.bind("S", lambda _e: self._on_save())

    def _load_current_overlay(self) -> None:
        png = self.controller.current_png_path
        if not png.is_file():
            self._current_image = None
            self._current_geometry = None
            self.status_var.set(f"Missing overlay image: {png.name}")
            self._update_header()
            return
        with Image.open(png) as im:
            self._current_image = im.convert("RGB")
        self._current_geometry = detect_panel_boxes(self._current_image, window_um=self.controller.window_um)
        self.controller.reset_view()
        self._update_header()
        self._redraw()
        saved = self.controller.saved_marks_for_current()
        if saved["usable"] == "y":
            self.status_var.set("Already saved (usable). Click panels and press Save to amend (reason required).")
        elif saved["usable"] == "n":
            self.status_var.set(f"Already saved (unusable): {saved['note']}")
        else:
            self.status_var.set("Click the nucleus center in the LEFT (H&E) and RIGHT (nuclear transcripts) panels.")

    def _update_header(self) -> None:
        s = self.controller.progress_summary()
        self.header_var.set(
            f"Code: {s['current_code']}   |   Queue {s['queue_position']} / {s['total']}   |   "
            f"{s['completed']} / {s['total']} reviewed ({s['remaining']} remaining)   |   "
            f"Zoom: {self.controller.zoom:.2f}x"
        )

    def _redraw(self) -> None:
        if self._current_image is None or self._current_geometry is None:
            return
        cw = max(1, int(self.canvas.winfo_width()))
        ch = max(1, int(self.canvas.winfo_height()))
        transform = self.controller.make_transform(cw, ch, self._current_geometry)
        self._current_transform = transform

        draw_w = max(1, int(round(self._current_image.width * transform.scale)))
        draw_h = max(1, int(round(self._current_image.height * transform.scale)))
        resized = self._current_image.resize((draw_w, draw_h), Image.Resampling.LANCZOS)

        from PIL import ImageTk

        self._photo_image = ImageTk.PhotoImage(resized)
        self.canvas.delete("all")
        self.canvas.create_image(
            int(round(transform.origin_x)),
            int(round(transform.origin_y)),
            anchor="nw",
            image=self._photo_image,
        )

        # Draw saved marks (dashed subtle ring) if no pending replacement on that panel.
        saved = self.controller.saved_marks_for_current()
        if saved["usable"] == "y":
            if self.controller.pending_he is None and saved["he"] is not None:
                self._draw_marker("he", saved["he"][0], saved["he"][1], color="#00bfa5", saved=True)
            if self.controller.pending_tx is None and saved["tx"] is not None:
                self._draw_marker("tx", saved["tx"][0], saved["tx"][1], color="#ff9800", saved=True)

        # Draw active pending marks.
        if self.controller.pending_he is not None:
            self._draw_marker("he", self.controller.pending_he[0], self.controller.pending_he[1], color="#00e676", saved=False)
        if self.controller.pending_tx is not None:
            self._draw_marker("tx", self.controller.pending_tx[0], self.controller.pending_tx[1], color="#ff3d00", saved=False)

    def _draw_marker(self, panel_name: str, x_um: float, y_um: float, *, color: str, saved: bool) -> None:
        assert self._current_geometry is not None and self._current_transform is not None
        cx, cy = um_to_canvas(panel_name, x_um, y_um, self._current_geometry, self._current_transform)
        # Convert to logical canvas coords if dpi_scale != 1.0
        cx /= self._current_transform.dpi_scale
        cy /= self._current_transform.dpi_scale
        r = 7
        dash = (3, 2) if saved else None
        self.canvas.create_oval(cx - r, cy - r, cx + r, cy + r, outline=color, width=2, dash=dash)
        self.canvas.create_line(cx - 12, cy, cx + 12, cy, fill=color, width=1)
        self.canvas.create_line(cx, cy - 12, cx, cy + 12, fill=color, width=1)
        tag = "HE" if panel_name == "he" else "TX"
        suffix = " [saved]" if saved else ""
        self.canvas.create_text(
            cx + 12,
            cy - 12,
            text=f"{tag} ({x_um:.2f}, {y_um:.2f}){suffix}",
            fill=color,
            anchor="sw",
            font=("Consolas", 9, "bold"),
        )

    def _event_canvas_xy(self, event: Any) -> tuple[float, float]:
        return (
            float(self.canvas.canvasx(event.x)) * self.controller.dpi_scale,
            float(self.canvas.canvasy(event.y)) * self.controller.dpi_scale,
        )

    def _on_left_click(self, event: Any) -> None:
        if self._current_geometry is None or self._current_transform is None:
            return
        cx, cy = self._event_canvas_xy(event)
        res = self.controller.handle_canvas_click(cx, cy, self._current_geometry, self._current_transform)
        self.status_var.set(res.get("message") or res.get("reason", ""))
        self._redraw()

    def _on_mouse_move(self, event: Any) -> None:
        if self._current_geometry is None or self._current_transform is None:
            return
        cx, cy = self._event_canvas_xy(event)
        hit = canvas_to_um(cx, cy, self._current_geometry, self._current_transform)
        if hit is None:
            self.coords_var.set("Outside panels")
        else:
            panel_name, x_um, y_um = hit
            label = "H&E" if panel_name == "he" else "TX"
            self.coords_var.set(f"{label}: x={x_um:.2f} um, y={y_um:.2f} um")

    def _on_mouse_wheel(self, event: Any) -> None:
        if getattr(event, "delta", 0) > 0:
            self.controller.zoom_in(1.2)
        else:
            self.controller.zoom_out(1.2)
        self._update_header()
        self._redraw()

    def _on_pan_start(self, event: Any) -> None:
        self._drag_origin = (int(event.x), int(event.y))

    def _on_pan_drag(self, event: Any) -> None:
        if self._drag_origin is None:
            return
        dx = int(event.x) - self._drag_origin[0]
        dy = int(event.y) - self._drag_origin[1]
        self._drag_origin = (int(event.x), int(event.y))
        self.controller.pan_by(dx, dy)
        self._redraw()

    def _on_zoom_in(self) -> None:
        self.controller.zoom_in()
        self._update_header()
        self._redraw()

    def _on_zoom_out(self) -> None:
        self.controller.zoom_out()
        self._update_header()
        self._redraw()

    def _on_reset_view(self) -> None:
        self.controller.reset_view()
        self._update_header()
        self._redraw()

    def _on_undo(self) -> None:
        self.controller.undo_last_click()
        self.status_var.set(self.controller.last_message)
        self._redraw()

    def _on_clear(self) -> None:
        self.controller.clear_pending()
        self.status_var.set(self.controller.last_message)
        self._redraw()

    def _prompt_amend_reason_if_needed(self) -> str | None:
        if not self.controller.current_is_completed:
            return None
        reason = self._simpledialog.askstring(
            "Amend Completed Annotation",
            f"Overlay {self.controller.current_code} is already saved.\nEnter mandatory amendment reason:",
            parent=self.root,
        )
        if reason is None or not reason.strip():
            self.status_var.set("Amendment cancelled (reason is required).")
            return ""
        return reason.strip()

    def _on_save(self) -> None:
        amend_reason = self._prompt_amend_reason_if_needed()
        if amend_reason == "":
            return
        try:
            res = self.controller.save_current_usable(allow_amend_reason=amend_reason, advance=True)
        except (ValueError, PermissionError) as exc:
            self._messagebox.showwarning("Cannot Save", str(exc), parent=self.root)
            self.status_var.set(str(exc))
            return
        self._load_current_overlay()
        self.status_var.set(f"Saved ({res['action']}) for {res['code']}.")

    def _on_unusable(self) -> None:
        reason = self._simpledialog.askstring(
            "Mark Unusable",
            f"Enter mandatory reason why {self.controller.current_code} is unusable:",
            parent=self.root,
        )
        if reason is None or not reason.strip():
            self.status_var.set("Mark unusable cancelled (reason is required).")
            return
        amend_reason = self._prompt_amend_reason_if_needed()
        if amend_reason == "":
            return
        try:
            res = self.controller.save_current_unusable(
                reason=reason.strip(),
                allow_amend_reason=amend_reason,
                advance=True,
            )
        except (ValueError, PermissionError) as exc:
            self._messagebox.showwarning("Cannot Mark Unusable", str(exc), parent=self.root)
            self.status_var.set(str(exc))
            return
        self._load_current_overlay()
        self.status_var.set(f"Marked unusable ({res['action']}) for {res['code']}.")

    def _on_prev(self) -> None:
        if self.controller.go_prev():
            self._load_current_overlay()
        else:
            self.status_var.set(self.controller.last_message)

    def _on_next(self) -> None:
        if self.controller.go_next():
            self._load_current_overlay()
        else:
            self.status_var.set(self.controller.last_message)

    def _on_jump_unreviewed(self) -> None:
        if self.controller.jump_next_unreviewed(wrap=True):
            self._load_current_overlay()
        else:
            self.status_var.set(self.controller.last_message)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Graphical blinded registration review UI (never accesses overlay_key.json)."
    )
    parser.add_argument("--csv", default=str(DEFAULT_BLINDED_CSV), help="Path to blinded review CSV")
    parser.add_argument("--overlays-dir", default=str(DEFAULT_OVERLAYS_DIR), help="Directory of overlay PNGs")
    parser.add_argument("--window-um", type=float, default=DEFAULT_WINDOW_UM, help="Physical panel span in um")
    parser.add_argument(
        "--verify-geometry-only",
        action="store_true",
        help="Run read-only panel geometry detection across all PNGs and exit without opening a window.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        refuse_key_path(args.csv)
        refuse_key_path(args.overlays_dir)
        if args.verify_geometry_only:
            result = verify_overlays_geometry(args.overlays_dir, window_um=args.window_um)
            print(json.dumps(result, indent=2, sort_keys=True))
            return 0 if result["verified"] else 1

        _enable_windows_dpi_awareness()
        import tkinter as tk

        controller = ReviewSessionController(
            csv_path=args.csv,
            overlays_dir=args.overlays_dir,
            window_um=args.window_um,
        )
        root = tk.Tk()
        BlindedReviewApp(root, controller)
        root.mainloop()
        return 0
    except (OSError, ValueError, PermissionError, json.JSONDecodeError) as exc:
        print(json.dumps({"error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
