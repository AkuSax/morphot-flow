"""GUI-free controller for the s06 blinded registration-validation audit.

Responsibilities (no Tkinter import anywhere in this module):
  - load the coordinator's queue and tutorial files, refusing private/ and key paths;
  - validate answers per judgment (usable / unusable / uncertain, optional flag);
  - append-only response log (``responses/<mode>/events.jsonl``), fsync on every write;
  - replay the log to get the current state (last submission per item that is not retracted);
  - resume position, undo of clicks and of submissions, post-audit notes, ETA;
  - practice feedback (only ever produced by ``PracticeSession``, never by evaluation sessions).

Nothing here displays or stores sample, donor, disease, score or model information. Items carry only
``item`` and ``png``; queue files that contain any other key are refused.
"""
from __future__ import annotations

import json
import math
import os
import re
import statistics
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Sequence

from phase2.production.registration.gui import MAX_ZOOM, MIN_ZOOM, refuse_key_path

APP_VERSION = "s06-ui-0.2.0"
RESPONSE_SCHEMA = "s06.audit_response.v1"
QUEUE_SCHEMA = "s06.audit_queue.v1"
PRACTICE_SCHEMA = "s06.practice.v1"
MODE_PATTERN = re.compile(r"^[a-z]+$")
TUTORIAL_MODE = "tutorial"
PRACTICE_MODE = "practice"
JUDGMENTS = ("usable", "unusable", "uncertain")
FLAG_REASONS = ("ambiguous_nucleus", "multiple_candidates", "poor_image", "no_nucleus", "other")
PANELS = ("he", "tx")
WINDOW_UM = 30.0
PIXEL_UM = 0.2125
DEFAULT_TOLERANCE_UM = 5.0
PRIOR_ACTIVE_S = 50.0
MIN_SUBMISSIONS_FOR_MEDIAN = 3
IDLE_CAP_S = 60.0
NOTE_MAX_CHARS = 2000
ITEM_PATTERN = re.compile(r"^[A-Za-z0-9_-]{1,64}$")
PRACTICE_BASES = ("known_injection", "assumed_native_alignment")
PRACTICE_CONSTRUCTIONS = ("aligned", "displaced", "mismatched")
ASSUMPTION_NOTE = (
    "The expected position assumes the published alignment is correct here; "
    "it is an assumption, not a verified answer."
)
DEFAULT_ROOT = Path(__file__).resolve().parents[3] / "local" / "phase2" / "s06" / "audit"
# Tracked receipt (queue hashes and counts) written by phase2.s06.audit.build for the real root.
DEFAULT_RECEIPT = Path(__file__).resolve().parents[1] / "audit" / "results" / "build_receipt.json"
# Order rules (verify_queue): reduced cannot start once the census (full) has answers; full opens
# before any reduced answer or after the reduced audit is finished; every other mode (escalation
# rounds, targeted, ...) opens only after the reduced audit is finished.
DEV_ENV = "MORPH_S06_DEV"


class AuditError(Exception):
    """Base class for audit-controller errors that the UI shows to the reviewer."""


class QueueMissingError(AuditError):
    pass


class QueueIntegrityError(AuditError):
    """The queue does not match the coordinator's receipt, or its prerequisite is not met."""


class InstanceLockError(AuditError):
    """Another running copy of the app holds this mode."""


class PracticeMissingError(AuditError):
    pass


# ---------------------------------------------------------------- path guards


def guard_path(root: Path | str, path: Path | str) -> Path:
    """Return the resolved path if it lies inside ``root`` and is not private or key material.

    Raises ``ValueError`` for anything under a ``private`` directory, any name containing ``key``
    (including ``overlay_key*.json``), and any path that resolves outside ``root``.
    """
    root_r = Path(root).resolve()
    p = Path(path)
    if not p.is_absolute():
        p = root_r / p
    p = p.resolve()
    try:
        rel = p.relative_to(root_r)
    except ValueError as exc:
        raise ValueError(f"refusing path outside the audit root: {p.name}") from exc
    if any(part.lower() == "private" for part in rel.parts):
        raise ValueError("refusing to access a private/ directory of the audit")
    if "key" in p.name.lower():
        raise ValueError(f"refusing to access key-named file {p.name!r}")
    refuse_key_path(p)
    return p


def _safe_relative_png(value: Any) -> str:
    if not isinstance(value, str) or not value:
        raise ValueError("png must be a non-empty relative path string")
    if value.startswith(("/", "\\")) or re.match(r"^[A-Za-z]:", value):
        raise ValueError("png must be a relative path")
    parts = re.split(r"[\\/]", value)
    if any(part in ("", "..") for part in parts) or parts[0].lower() == "private":
        raise ValueError(f"unsafe png path {value!r}")
    if not value.lower().endswith(".png"):
        raise ValueError("png path must end in .png")
    return value


# ---------------------------------------------------------------- queue / practice files


@dataclass(frozen=True)
class QueueItem:
    item: str
    png: str


@dataclass(frozen=True)
class QueueSpec:
    mode: str
    window_um: float
    pixel_um: float
    items: tuple[QueueItem, ...]


@dataclass(frozen=True)
class PracticeTruth:
    kind: str  # "usable" | "unusable"
    he_um: tuple[float, float] | None
    tx_um: tuple[float, float] | None
    tolerance_um: float
    basis: str  # "known_injection" | "assumed_native_alignment"
    construction: str  # "aligned" | "displaced" | "mismatched"


@dataclass(frozen=True)
class PracticeItem:
    item: str
    png: str
    truth: PracticeTruth
    lesson: str


def _read_json(path: Path) -> Any:
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def _check_item_id(value: Any) -> str:
    if not isinstance(value, str) or not ITEM_PATTERN.match(value):
        raise ValueError(f"invalid item id {value!r}")
    return value


def _check_keys(entry: dict[str, Any], allowed: set[str], where: str) -> None:
    extra = set(entry) - allowed
    if extra:
        # Items must not carry sample/donor/score or any other metadata into the reviewer app.
        raise ValueError(f"{where} carries disallowed keys: {sorted(extra)}")


def _validate_queue_items(raw_items: Any, *, mode: str) -> tuple[QueueItem, ...]:
    if not isinstance(raw_items, list) or not raw_items:
        raise ValueError(f"{mode} queue has no items")
    seen: set[str] = set()
    out: list[QueueItem] = []
    for entry in raw_items:
        if not isinstance(entry, dict):
            raise ValueError("queue item must be an object")
        _check_keys(entry, {"item", "png"}, "queue item")
        if "item" not in entry or "png" not in entry:
            raise ValueError("queue item needs 'item' and 'png'")
        item = _check_item_id(entry["item"])
        if item in seen:
            raise ValueError(f"duplicate item id {item!r} in {mode} queue")
        seen.add(item)
        out.append(QueueItem(item=item, png=_safe_relative_png(entry["png"])))
    return tuple(out)


def receipt_path_for(root: Path | str) -> Path:
    """The tracked receipt for the real audit root; ``<root>/build_receipt.json`` for any other root."""
    root = Path(root).resolve()
    return DEFAULT_RECEIPT if root == DEFAULT_ROOT.resolve() else root / "build_receipt.json"


def _sha256(path: Path) -> str:
    import hashlib
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_queue(root: Path | str, mode: str, path: Path, n_items: int, *, receipt_only=False) -> None:
    """Refuse a queue whose sha256 or item count differs from the receipt, or whose prerequisite
    (a complete reduced audit) is not met."""
    receipt = receipt_path_for(root)
    if not receipt.is_file():
        raise QueueIntegrityError(f"no build receipt found for this audit ({receipt.name})")
    entries = [q for q in _read_json(receipt).get("queues", []) if q.get("mode") == mode]
    if len(entries) != 1:
        raise QueueIntegrityError(f"the {mode} queue is not listed in the build receipt")
    rec = entries[0]
    if rec.get("queue_sha256") != _sha256(path):
        raise QueueIntegrityError(f"the {mode} queue file differs from the one the coordinator built")
    if rec.get("n_items") != n_items:
        raise QueueIntegrityError(f"the {mode} queue has {n_items} items; the receipt says {rec.get('n_items')}")
    if receipt_only:
        return
    if mode == "reduced":
        # Reduced answers must be first looks: refuse once the census (full) has any answer.
        if replay(ResponseLog(root, "full").read()).live:
            raise QueueIntegrityError("the reduced audit cannot start after the full review has begun")
    else:
        reduced_path = guard_path(root, "queue_reduced.json")
        missing = started = 0
        if reduced_path.is_file():
            reduced = load_queue(root, "reduced", verify=False)
            verify_queue(root, "reduced", reduced_path, len(reduced.items), receipt_only=True)
            live = replay(ResponseLog(root, "reduced").read()).live
            missing = sum(1 for it in reduced.items if it.item not in live)
            started = len(reduced.items) - missing
        if mode == "full":
            # Census: either before any reduced answer (census-only path) or after it is finished.
            if started and missing:
                raise QueueIntegrityError(f"finish the reduced audit first ({missing} items left), "
                                          "then open the full review")
        elif missing or not reduced_path.is_file():
            raise QueueIntegrityError(f"the {mode} queue opens only after the reduced audit is finished "
                                      f"({missing} reduced items still unanswered)")


def load_queue(root: Path | str, mode: str, *, verify: bool = True) -> QueueSpec:
    """Load ``queue_<mode>.json``. Raises QueueMissingError if the coordinator has not produced it.

    With ``verify`` (the default, always used by the app) the file must match the build receipt
    (sha256 and item count) and its prerequisite mode must be complete (QueueIntegrityError)."""
    if not isinstance(mode, str) or not MODE_PATTERN.match(mode) or mode == TUTORIAL_MODE:
        raise ValueError(f"invalid audit mode {mode!r}")
    path = guard_path(root, f"queue_{mode}.json")
    if not path.is_file():
        raise QueueMissingError(f"{mode} queue not prepared yet")
    data = _read_json(path)
    if not isinstance(data, dict) or data.get("schema") != QUEUE_SCHEMA:
        raise ValueError(f"{path.name}: schema must be {QUEUE_SCHEMA}")
    if data.get("mode") != mode:
        raise ValueError(f"{path.name}: mode field {data.get('mode')!r} does not match {mode!r}")
    window = float(data.get("window_um", -1))
    pixel = float(data.get("pixel_um", -1))
    if not math.isclose(window, WINDOW_UM) or not math.isclose(pixel, PIXEL_UM):
        raise ValueError(f"{path.name}: window/pixel size does not match the s06 overlay geometry")
    items = _validate_queue_items(data.get("items"), mode=mode)
    if verify:
        verify_queue(root, mode, path, len(items))
    return QueueSpec(mode=mode, window_um=window, pixel_um=pixel, items=items)


def _practice_point(value: Any, name: str) -> tuple[float, float] | None:
    if value is None:
        return None
    if not isinstance(value, list) or len(value) != 2:
        raise ValueError(f"{name} must be [x, y] or null")
    x, y = (float(value[0]), float(value[1]))
    if not (math.isfinite(x) and math.isfinite(y) and 0 <= x <= WINDOW_UM and 0 <= y <= WINDOW_UM):
        raise ValueError(f"{name} outside the 30 um window")
    return (x, y)


def load_practice(root: Path | str) -> list[PracticeItem]:
    """Load the tutorial examples from ``practice/practice.json`` (never evaluation items)."""
    path = guard_path(root, Path("practice") / "practice.json")
    if not path.is_file():
        raise PracticeMissingError("tutorial examples not prepared yet")
    data = _read_json(path)
    if not isinstance(data, dict) or data.get("schema") != PRACTICE_SCHEMA:
        raise ValueError(f"practice.json: schema must be {PRACTICE_SCHEMA}")
    out: list[PracticeItem] = []
    seen: set[str] = set()
    for entry in data.get("items") or []:
        _check_keys(entry, {"item", "png", "truth", "lesson"}, "practice item")
        item = _check_item_id(entry["item"])
        if item in seen:
            raise ValueError(f"duplicate practice item {item!r}")
        seen.add(item)
        truth = entry["truth"]
        # Keys inside truth are read by name only; anything unknown is ignored and never shown.
        kind = truth.get("kind")
        if kind not in ("usable", "unusable"):
            raise ValueError(f"practice item {item!r}: kind must be usable or unusable")
        he = _practice_point(truth.get("he_um"), f"{item}.he_um")
        tx = _practice_point(truth.get("tx_um"), f"{item}.tx_um")
        if kind == "usable" and (he is None or tx is None):
            raise ValueError(f"practice item {item!r}: usable truth needs both points")
        if kind == "unusable" and (he is not None or tx is not None):
            raise ValueError(f"practice item {item!r}: unusable truth must have null points")
        basis = truth.get("basis")
        if basis not in PRACTICE_BASES:
            raise ValueError(f"practice item {item!r}: basis must be one of {PRACTICE_BASES}")
        construction = truth.get("construction")
        if construction not in PRACTICE_CONSTRUCTIONS:
            raise ValueError(f"practice item {item!r}: construction must be one of {PRACTICE_CONSTRUCTIONS}")
        tol = float(truth.get("tolerance_um", DEFAULT_TOLERANCE_UM))
        if construction == "displaced":
            if kind != "usable" or he is None or tx is None:
                raise ValueError(f"practice item {item!r}: displaced items must be usable with both points")
            if math.hypot(he[0] - tx[0], he[1] - tx[1]) <= tol:
                raise ValueError(f"practice item {item!r}: displaced items must be more than {tol} um apart")
        out.append(
            PracticeItem(
                item=item,
                png=_safe_relative_png(entry["png"]),
                truth=PracticeTruth(
                    kind=kind,
                    he_um=he,
                    tx_um=tx,
                    tolerance_um=tol,
                    basis=basis,
                    construction=construction,
                ),
                lesson=str(entry.get("lesson", "")),
            )
        )
    if not out:
        raise ValueError("practice.json has no items")
    return out


# ---------------------------------------------------------------- answer validation


def _clean_point(value: Any, *, name: str) -> list[float] | None:
    if value is None:
        return None
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError(f"{name} must be [x, y] in um or null")
    xs = []
    for v in value:
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(float(v)):
            raise ValueError(f"{name} must contain finite numbers")
        xs.append(float(v))
    x, y = xs
    if not (0.0 <= x <= WINDOW_UM and 0.0 <= y <= WINDOW_UM):
        raise ValueError(f"{name} outside [0, {WINDOW_UM}] um")
    return [round(x, 4), round(y, 4)]


def normalize_answer(
    judgment: str,
    he_um: Any,
    tx_um: Any,
    *,
    flag: bool = False,
    flag_reason: str | None = None,
) -> tuple[list[float] | None, list[float] | None, bool, str | None]:
    """Validate one answer. Returns cleaned (he, tx, flag, flag_reason) or raises ValueError.

    usable: both clicks required. uncertain: 0 to 2 clicks (each panel at most once).
    unusable: no clicks. A flag needs one of FLAG_REASONS; no flag means no reason.
    """
    if judgment not in JUDGMENTS:
        raise ValueError(f"judgment must be one of {JUDGMENTS}")
    he = _clean_point(he_um, name="he_um")
    tx = _clean_point(tx_um, name="tx_um")
    if judgment == "usable" and (he is None or tx is None):
        raise ValueError("Usable needs one click in the H&E panel and one in the transcript panel.")
    if judgment == "unusable" and (he is not None or tx is not None):
        raise ValueError("Unusable must have no clicks. Undo the clicks, or choose Uncertain.")
    if not isinstance(flag, bool):
        raise ValueError("flag must be true or false")
    if flag:
        if flag_reason not in FLAG_REASONS:
            raise ValueError(f"a flag needs a reason: one of {', '.join(FLAG_REASONS)}")
    elif flag_reason is not None:
        raise ValueError("flag_reason given without flag")
    return he, tx, flag, flag_reason


def _dist(a: Any, b: Any) -> float | None:
    if a is None or b is None:
        return None
    return round(math.hypot(a[0] - b[0], a[1] - b[1]), 3)


def practice_feedback(item: PracticeItem, judgment: str, he_click: Any, tx_click: Any) -> dict[str, Any]:
    """Feedback for one practice answer. Only PracticeSession.feedback_for calls this.

    Reports the reviewer's click distances to both expected positions, the reviewer's own H&E-to-transcript
    gap against the 5 um tolerance, and the basis of the expectation. Assumed (native alignment) items never
    get a definitive right/wrong verdict: they carry ASSUMPTION_NOTE instead.
    """
    truth = item.truth
    tol = truth.tolerance_um
    d_he = _dist(he_click, truth.he_um)
    d_tx = _dist(tx_click, truth.tx_um)
    own_gap = _dist(he_click, tx_click)
    expected_gap = _dist(truth.he_um, truth.tx_um)
    within = truth.kind == "usable" and d_he is not None and d_tx is not None and d_he <= tol and d_tx <= tol
    correct = judgment == truth.kind
    known = truth.basis == "known_injection"

    lines: list[str] = []
    if truth.kind == "usable":
        if d_he is not None:
            lines.append(f"Your H&E click is {d_he:.2f} µm from the expected H&E position.")
        if d_tx is not None:
            lines.append(f"Your transcript click is {d_tx:.2f} µm from the expected transcript position.")
        if d_he is None or d_tx is None:
            lines.append("Click both panels to measure the distances.")
        if own_gap is not None:
            rel = "more than" if own_gap > tol else "not more than"
            lines.append(f"Your own H&E-to-transcript gap is {own_gap:.2f} µm, {rel} {tol:g} µm.")
        if known and truth.construction == "displaced" and expected_gap is not None:
            lines.append(
                f"The expected positions are {expected_gap:.2f} µm apart: this example is displaced on purpose."
            )
        if known:
            lines.append(
                f"Correct positions: H&E ({truth.he_um[0]:.2f}, {truth.he_um[1]:.2f}) µm, "
                f"transcripts ({truth.tx_um[0]:.2f}, {truth.tx_um[1]:.2f}) µm."
            )
        if d_he is not None and d_tx is not None:
            where = "" if known else " of the assumed positions"
            lines.append(f"Within {tol:g} µm{where}: {'yes' if within else 'no'}.")
    else:
        lines.append("The expected answer for this example is unusable.")

    if known:
        lines.append("Your judgment: correct." if correct else "Your judgment: not the expected one.")
    else:
        lines.append(ASSUMPTION_NOTE)
        lines.append(
            "Your judgment matches the assumed expectation."
            if correct
            else "Your judgment differs from the assumed expectation."
        )
    lines.append("Lesson: " + item.lesson)
    return {
        "expected": truth.kind,
        "basis": truth.basis,
        "construction": truth.construction,
        "your_judgment": judgment,
        "judgment_correct": correct,
        "distance_he_um": d_he,
        "distance_tx_um": d_tx,
        "own_gap_um": own_gap,
        "tolerance_um": tol,
        "within_tolerance": within,
        "lines": lines,
        "lesson": item.lesson,
    }


# ---------------------------------------------------------------- response log and replay


class ResponseLog:
    """Append-only JSONL log under ``<root>/responses/<mode>/events.jsonl``."""

    def __init__(self, root: Path | str, mode: str) -> None:
        self.root = Path(root).resolve()
        self.path = guard_path(self.root, Path("responses") / mode / "events.jsonl")

    def read(self) -> list[dict[str, Any]]:
        if not self.path.exists():
            return []
        raw = self.path.read_text(encoding="utf-8")
        lines = raw.split("\n")
        ends_clean = raw == "" or raw.endswith("\n")
        events: list[dict[str, Any]] = []
        for idx, line in enumerate(lines):
            if line == "":
                continue
            try:
                ev = json.loads(line)
            except json.JSONDecodeError:
                if idx == len(lines) - 1 and not ends_clean:
                    break  # torn final write from a crash; the answer was never acknowledged
                raise ValueError(f"corrupt response line {idx + 1} in {self.path.name}")
            if not isinstance(ev, dict) or "type" not in ev:
                raise ValueError(f"malformed response event on line {idx + 1}")
            events.append(ev)
        return events

    def append(self, event: dict[str, Any]) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        if self.path.exists() and self.path.stat().st_size > 0:
            with open(self.path, "rb") as fh:
                data = fh.read()
            if not data.endswith(b"\n"):
                tail = data[data.rfind(b"\n") + 1:]
                try:
                    complete = isinstance(json.loads(tail.decode("utf-8")), dict)
                except (UnicodeDecodeError, json.JSONDecodeError):
                    complete = False
                if complete:
                    # A whole event missing only its newline was accepted by read(): keep it.
                    with open(self.path, "ab") as fh:
                        fh.write(b"\n")
                        fh.flush()
                        os.fsync(fh.fileno())
                else:
                    # A torn, never-acknowledged final write (see read()). Remove only that fragment.
                    os.truncate(self.path, data.rfind(b"\n") + 1)
        line = json.dumps(event, sort_keys=True, ensure_ascii=False)
        with open(self.path, "a", encoding="utf-8", newline="\n") as fh:
            fh.write(line + "\n")
            fh.flush()
            os.fsync(fh.fileno())


def _pid_alive(pid: int) -> bool:
    try:
        import psutil  # type: ignore
        return bool(psutil.pid_exists(pid))
    except ImportError:
        pass
    if os.name == "nt":
        import ctypes
        handle = ctypes.windll.kernel32.OpenProcess(0x1000, False, pid)  # QUERY_LIMITED_INFORMATION
        if not handle:
            return False
        code = ctypes.c_ulong()
        ctypes.windll.kernel32.GetExitCodeProcess(handle, ctypes.byref(code))
        ctypes.windll.kernel32.CloseHandle(handle)
        return code.value == 259  # STILL_ACTIVE
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    return True


def acquire_lock(directory: Path) -> Path:
    """One running app per mode. Re-entrant in the same process; a lock left by a dead process
    is replaced."""
    directory.mkdir(parents=True, exist_ok=True)
    lock = directory / "app.lock"
    for _ in range(2):
        try:
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            try:
                pid = int(lock.read_text(encoding="utf-8").strip() or 0)
            except (OSError, ValueError):
                pid = 0
            if pid == os.getpid():
                return lock
            if pid and _pid_alive(pid):
                raise InstanceLockError("this audit is already open in another window; close it first")
            lock.unlink(missing_ok=True)
            continue
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(str(os.getpid()))
        return lock
    raise InstanceLockError("could not take the audit lock")


@dataclass
class ReplayState:
    live: dict[str, dict[str, Any]]  # item -> live submit event
    stack: list[str]  # live items in submission order (last = most recent)
    notes: list[dict[str, Any]]


def replay(events: Sequence[dict[str, Any]]) -> ReplayState:
    """Replay the log. A retract removes the item's live submission; a new submit replaces it."""
    live: dict[str, dict[str, Any]] = {}
    stack: list[str] = []
    notes: list[dict[str, Any]] = []
    for ev in events:
        kind = ev.get("type")
        item = ev.get("item")
        if kind == "submit":
            live[item] = ev
            if item in stack:
                stack.remove(item)
            stack.append(item)
        elif kind == "retract":
            live.pop(item, None)
            if item in stack:
                stack.remove(item)
        elif kind == "note":
            notes.append(ev)
        else:
            raise ValueError(f"unknown response event type {kind!r}")
    return ReplayState(live=live, stack=stack, notes=notes)


def eta_seconds(durations: Sequence[float], remaining: int) -> tuple[float, float, str]:
    """Return (eta_seconds, per_item_seconds, basis). Prior 50 s until 3 submissions exist."""
    if len(durations) < MIN_SUBMISSIONS_FOR_MEDIAN:
        per, basis = PRIOR_ACTIVE_S, "prior"
    else:
        per, basis = float(statistics.median(durations)), "median"
    return per * max(0, remaining), per, basis


def _now_iso(t: float) -> str:
    return datetime.fromtimestamp(t, tz=timezone.utc).isoformat(timespec="milliseconds")


# ---------------------------------------------------------------- view state


@dataclass
class ViewState:
    """Zoom and pan shared by both panels (they are one 880x440 image)."""

    zoom: float = 1.0
    pan_x: float = 0.0
    pan_y: float = 0.0

    def set_zoom(self, zoom: float) -> float:
        self.zoom = max(MIN_ZOOM, min(MAX_ZOOM, float(zoom)))
        if self.zoom == MIN_ZOOM:
            self.pan_x = 0.0
            self.pan_y = 0.0
        return self.zoom

    def zoom_by(self, factor: float) -> float:
        return self.set_zoom(self.zoom * factor)

    def pan_by(self, dx: float, dy: float) -> None:
        self.pan_x += float(dx)
        self.pan_y += float(dy)

    def reset(self) -> None:
        self.zoom, self.pan_x, self.pan_y = 1.0, 0.0, 0.0


# ---------------------------------------------------------------- session


class AuditSession:
    """State machine for one evaluation mode. No feedback is ever produced here."""

    def __init__(
        self,
        root: Path | str,
        mode: str,
        items: Sequence[QueueItem],
        *,
        window_um: float = WINDOW_UM,
        clock: Callable[[], float] = time.time,
        extra_fields: dict[str, Any] | None = None,
    ) -> None:
        if not items:
            raise ValueError("no items to audit")
        ids = [it.item for it in items]
        if len(set(ids)) != len(ids):
            raise ValueError("duplicate item ids")
        self.root = Path(root).resolve()
        self.mode = mode
        self.items: tuple[QueueItem, ...] = tuple(items)
        self.window_um = float(window_um)
        self._clock = clock
        self._extra = dict(extra_fields or {})
        self.log = ResponseLog(self.root, mode)
        acquire_lock(self.log.path.parent)
        self.state = replay(self.log.read())
        self.pending_he: list[float] | None = None
        self.pending_tx: list[float] | None = None
        self._click_history: list[tuple[str, list[float] | None]] = []
        self._t_open: float = self._clock()
        self._t_open_iso: str = _now_iso(self._t_open)
        self._active = 0.0
        self._last_tick: float | None = None
        self.index = self.first_unanswered_index() or 0
        self.enter(self.index)

    # -- read-only properties
    @property
    def total(self) -> int:
        return len(self.items)

    @property
    def current(self) -> QueueItem:
        return self.items[self.index]

    @property
    def is_complete(self) -> bool:
        return all(it.item in self.state.live for it in self.items)

    def is_answered(self, index: int) -> bool:
        return self.items[index].item in self.state.live

    def live_submission(self, index: int) -> dict[str, Any] | None:
        return self.state.live.get(self.items[index].item)

    def first_unanswered_index(self) -> int | None:
        for i in range(self.total):
            if not self.is_answered(i):
                return i
        return None

    def next_unanswered_index(self, after: int) -> int | None:
        for offset in range(1, self.total + 1):
            i = (after + offset) % self.total
            if not self.is_answered(i):
                return i
        return None

    # -- timing
    def _tick(self) -> float:
        now = self._clock()
        if self._last_tick is None:
            self._last_tick = now
        delta = max(0.0, now - self._last_tick)
        self._active += min(delta, IDLE_CAP_S)  # long pauses (breaks) do not count as active time
        self._last_tick = now
        return now

    # -- navigation
    def enter(self, index: int) -> None:
        if not (0 <= index < self.total):
            raise IndexError(f"item index out of range: {index}")
        self.index = index
        live = self.live_submission(index)
        self.pending_he = list(live["he_um"]) if live and live.get("he_um") else None
        self.pending_tx = list(live["tx_um"]) if live and live.get("tx_um") else None
        self._click_history = []
        self._t_open = self._clock()
        self._t_open_iso = _now_iso(self._t_open)
        self._active = 0.0
        self._last_tick = self._t_open

    def go_to(self, index: int) -> None:
        self.enter(index)

    def go_relative(self, delta: int) -> bool:
        target = self.index + delta
        if not (0 <= target < self.total):
            return False
        self.enter(target)
        return True

    # -- clicks
    def click(self, panel: str, x_um: float, y_um: float) -> None:
        if panel not in PANELS:
            raise ValueError("panel must be 'he' or 'tx'")
        self._tick()
        point = _clean_point([x_um, y_um], name=f"{panel} click")
        prev = self.pending_he if panel == "he" else self.pending_tx
        self._click_history.append((panel, list(prev) if prev else None))
        if panel == "he":
            self.pending_he = point
        else:
            self.pending_tx = point

    def undo_click(self) -> str | None:
        self._tick()
        if not self._click_history:
            return None
        panel, prev = self._click_history.pop()
        if panel == "he":
            self.pending_he = prev
        else:
            self.pending_tx = prev
        return panel

    def clear_clicks(self) -> None:
        self._tick()
        self.pending_he = None
        self.pending_tx = None
        self._click_history = []

    # -- writes
    def _event(self, kind: str, **fields: Any) -> dict[str, Any]:
        ev: dict[str, Any] = {"type": kind, "mode": self.mode, "schema": RESPONSE_SCHEMA, "app_version": APP_VERSION}
        ev.update(self._extra)
        ev.update(fields)
        return ev

    def submit(self, judgment: str, *, flag: bool = False, flag_reason: str | None = None) -> dict[str, Any]:
        """Save the current item. A new submit replaces any earlier live answer on replay, so no
        retract is written (a crash can never leave a revised item without an answer)."""
        now = self._tick()
        he, tx, flag_v, reason = normalize_answer(
            judgment, self.pending_he, self.pending_tx, flag=flag, flag_reason=flag_reason
        )
        item = self.current.item
        event = self._event(
            "submit",
            item=item,
            judgment=judgment,
            he_um=he,
            tx_um=tx,
            flag=flag_v,
            flag_reason=reason,
            t_open=self._t_open_iso,
            t_submit=_now_iso(now),
            active_seconds=round(self._active, 3),
        )
        self.log.append(event)
        self.state = replay(self.log.read())
        return event

    def undo_last_submission(self) -> str | None:
        """Retract the answer of the item on screen (never another item). None if it has none."""
        self._tick()
        item = self.current.item
        if item not in self.state.live:
            return None
        self.log.append(self._event("retract", item=item, t_retract=_now_iso(self._clock())))
        self.state = replay(self.log.read())
        self.enter(self.index)
        return item

    def add_note(self, item: str, text: str) -> None:
        if not self.is_complete:
            raise PermissionError("notes open only after every item in this audit has a submission")
        if item not in {it.item for it in self.items}:
            raise ValueError("unknown item for note")
        clean = str(text or "").strip()
        if not clean:
            raise ValueError("note text is empty")
        if len(clean) > NOTE_MAX_CHARS:
            raise ValueError(f"note longer than {NOTE_MAX_CHARS} characters")
        self.log.append(self._event("note", item=item, text=clean, t_note=_now_iso(self._clock())))
        self.state = replay(self.log.read())

    # -- progress
    def progress(self) -> dict[str, Any]:
        done = sum(1 for it in self.items if it.item in self.state.live)
        remaining = self.total - done
        durations = [float(ev["active_seconds"]) for ev in self.state.live.values()]
        eta, per, basis = eta_seconds(durations, remaining)
        return {
            "total": self.total,
            "done": done,
            "remaining": remaining,
            "eta_seconds": round(eta, 1),
            "eta_minutes": int(math.ceil(eta / 60.0)) if remaining else 0,
            "per_item_seconds": round(per, 1),
            "eta_basis": basis,
        }


class PracticeSession(AuditSession):
    """Tutorial answers: logged under responses/practice and flagged practice=true."""

    def __init__(self, root: Path | str, items: Sequence[PracticeItem], *, clock: Callable[[], float] = time.time) -> None:
        self.practice_items = {p.item: p for p in items}
        super().__init__(
            root,
            PRACTICE_MODE,
            [QueueItem(item=p.item, png=p.png) for p in items],
            clock=clock,
            extra_fields={"practice": True},
        )

    def feedback_for(self, event: dict[str, Any]) -> dict[str, Any]:
        return practice_feedback(self.practice_items[event["item"]], event["judgment"], event["he_um"], event["tx_um"])


def practice_complete(root: Path | str, practice_items: Sequence[PracticeItem]) -> bool:
    """True when every tutorial example has a live practice submission."""
    return PracticeSession(root, practice_items).is_complete

