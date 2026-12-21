"""Tkinter front end for the s06 blinded registration audit.

Thin layer only: every decision (validation, persistence, replay, ETA, feedback) lives in
``session.py``. Geometry, canvas mapping and DPI helpers are reused from
``phase2.production.registration.gui``.

Launch from the repository root (normally through ``phase2/s06/ui/audit.ps1``):
    .\\run.ps1 python -m phase2.s06.ui.app --mode reduced
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time
from pathlib import Path
from typing import Any

from PIL import Image

from phase2.production.registration.gui import (
    DisplayTransform,
    OverlayGeometry,
    _enable_windows_dpi_awareness,
    canvas_to_um,
    detect_panel_boxes,
    um_to_canvas,
)
from phase2.s06.ui.session import (
    DEFAULT_ROOT,
    DEV_ENV,
    AuditError,
    FLAG_REASONS,
    MODE_PATTERN,
    TUTORIAL_MODE,
    AuditSession,
    PracticeItem,
    PracticeMissingError,
    PracticeSession,
    QueueMissingError,
    guard_path,
    load_practice,
    load_queue,
    practice_complete,
)

SLIDES: list[dict[str, Any]] = [
    {
        "title": "What this audit is",
        "body": (
            "Each image shows one small region of tissue in two panels.\n"
            "LEFT: the H&E stain (tissue structure, nuclei look dark purple).\n"
            "RIGHT: dots showing where RNA molecules were detected in the same region.\n"
            "The question is whether the two panels line up: does the nucleus you see on the left sit at the "
            "same place as the cluster of dots on the right?"
        ),
    },
    {
        "title": "What to find: the target",
        "body": (
            "TARGET: the isolated, dominant dot cluster in the RIGHT panel, and the LEFT-panel nucleus that matches it. "
            "Identify the match from the pattern of neighbouring nuclei and clusters.\n"
            "Do not click the most obvious nucleus, and do not click whatever sits near the centre of the panel.\n"
            "If you cannot identify the matching nucleus from its neighbours, choose UNCERTAIN. Choose UNUSABLE only "
            "when the two panels clearly show different tissue."
        ),
        "examples": True,
    },
    {
        "title": "How to click, zoom and pan",
        "body": (
            "Click the matching nucleus centre in the LEFT panel, then the target cluster in the RIGHT panel. "
            "A crosshair shows the position in micrometres (µm) as you move the mouse.\n"
            "Zoom with the mouse wheel or the buttons; both panels zoom and pan together. "
            "Pan by holding the right mouse button and dragging."
        ),
    },
    {
        "title": "Usable, Unusable or Uncertain",
        "body": (
            "USABLE (U): you identified the target cluster and its matching nucleus, and you clicked both panels.\n"
            "UNUSABLE (N): the two panels clearly show different tissue, or there is no target to match. Do not click.\n"
            "UNCERTAIN (?): you cannot identify the matching nucleus from its neighbours. Click what you can (0 to 2 clicks)."
        ),
    },
    {
        "title": "Flags",
        "body": (
            "Press F (or tick the flag box) when something makes the item hard: an ambiguous nucleus, several "
            "candidate nuclei, a poor image, no nucleus visible, or something else. Choose the reason from the list. "
            "A flag does not change what you can submit."
        ),
    },
    {
        "title": "Breaks, changes and the practice items",
        "body": (
            "Every answer is saved as soon as you submit it. You can close the window and come back later; the audit "
            "resumes at the first unanswered item. Use Back and Next to revisit an answer; submitting again replaces "
            "the old one.\n"
            "The examples you are about to practise are NOT audit items. They show feedback. The real audit shows "
            "no feedback and no right answers, and you should not look at any other output before judging an item."
        ),
    },
    {
        "title": "Keys",
        "body": (
            "U usable   |   N unusable   |   ? uncertain   |   F flag\n"
            "Ctrl+Z undo last click (if no clicks are pending, retract the last submission)\n"
            "Left / Right arrows: previous / next item   |   mouse wheel or + / -: zoom   |   0: reset view\n"
            "Right-drag: pan   |   Enter is not needed: judgments save immediately"
        ),
    },
]

KEY_HELP = (
    "Keys: U usable | N unusable | ? uncertain | F flag | Ctrl+Z undo | Left/Right navigate | "
    "wheel or +/- zoom | 0 reset | right-drag pan"
)
DEFAULT_STATUS = (
    "TARGET: the isolated dominant dot cluster (right) and the H&E nucleus that matches it by its neighbours (left). "
    "Click both, then U. Cannot identify the match: ? Uncertain. Clearly different tissue: N Unusable."
)
class AuditApp:
    """Tkinter window with three phases: slides, practice (feedback) and evaluation (no feedback)."""

    def __init__(
        self,
        tk_root: Any,
        audit_root: Path | str,
        mode: str,
        *,
        skip_tutorial: bool = False,
        clock: Any = time.time,
    ) -> None:
        import tkinter as tk
        from tkinter import ttk

        self._tk = tk
        self._ttk = ttk
        self.tk_root = tk_root
        self.audit_root = Path(audit_root)
        self.mode = mode
        self.skip_tutorial = skip_tutorial
        self._clock = clock
        self.view_zoom = 1.0
        self.pan_x = 0.0
        self.pan_y = 0.0
        self.session: AuditSession | PracticeSession | None = None
        self.queue: Any = None
        self.practice_items: list[PracticeItem] = []
        self.phase = "idle"
        self._current_frame: Any = None
        self._image: Image.Image | None = None
        self._geometry: OverlayGeometry | None = None
        self._overlay_error: str | None = None
        self._image_cache: dict[str, Image.Image] = {}
        self._transform: DisplayTransform | None = None
        self._photo: Any = None
        self._photo_refs: list[Any] = []
        self._hover: tuple[float, float] | None = None
        self._drag: tuple[int, int] | None = None
        self._slide_index = 0
        self._note_map: dict[str, str] = {}

        self.tk_root.title("s06 registration audit")
        self.tk_root.geometry("1180x820")
        self.tk_root.minsize(900, 600)
        self._build()
        self._bind()
        self._start()

    # ------------------------------------------------------------------ layout

    def _build(self) -> None:
        tk, ttk = self._tk, self._ttk
        root = self.tk_root

        self.frame_message = tk.Frame(root, padx=30, pady=30)
        self.message_var = tk.StringVar(value="")
        tk.Label(
            self.frame_message, textvariable=self.message_var, font=("Segoe UI", 13),
            wraplength=1000, justify="left",
        ).pack(anchor="w")

        self.frame_slides = tk.Frame(root, padx=30, pady=20)
        self.slide_title_var = tk.StringVar(value="")
        self.slide_body_var = tk.StringVar(value="")
        tk.Label(self.frame_slides, textvariable=self.slide_title_var, font=("Segoe UI", 15, "bold")).pack(anchor="w")
        tk.Label(
            self.frame_slides, textvariable=self.slide_body_var, font=("Segoe UI", 11),
            wraplength=1050, justify="left",
        ).pack(anchor="w", pady=8)
        self.slide_images = tk.Frame(self.frame_slides)
        self.slide_images.pack(anchor="w", pady=4)
        slide_btns = tk.Frame(self.frame_slides)
        slide_btns.pack(side="bottom", fill="x", pady=8)
        self.slide_back_btn = tk.Button(slide_btns, text="Back", command=self._slide_back, width=12)
        self.slide_back_btn.pack(side="left")
        self.slide_next_btn = tk.Button(
            slide_btns, text="Next", command=self._slide_next, width=16, bg="#2e7d32", fg="white"
        )
        self.slide_next_btn.pack(side="right")

        self.frame_work = tk.Frame(root)
        top = tk.Frame(self.frame_work, padx=10, pady=6)
        top.pack(fill="x")
        self.header_var = tk.StringVar(value="")
        tk.Label(top, textvariable=self.header_var, font=("Segoe UI", 11, "bold")).pack(side="left")
        self.progress_var = tk.StringVar(value="")
        tk.Label(top, textvariable=self.progress_var, font=("Consolas", 10)).pack(side="right")

        self.canvas = tk.Canvas(self.frame_work, bg="#1e1e1e", cursor="crosshair", highlightthickness=0)
        self.canvas.pack(fill="both", expand=True, padx=8, pady=4)

        self.feedback_var = tk.StringVar(value="")
        self.feedback_label = tk.Label(
            self.frame_work, textvariable=self.feedback_var, font=("Segoe UI", 10),
            wraplength=1100, justify="left", anchor="w", fg="#0d47a1",
        )
        self.feedback_label.pack(fill="x", padx=10)

        row1 = tk.Frame(self.frame_work, padx=10, pady=4)
        row1.pack(fill="x")
        tk.Button(row1, text="< Prev", command=lambda: self._go(-1), width=9).pack(side="left", padx=2)
        tk.Button(row1, text="Next >", command=lambda: self._go(1), width=9).pack(side="left", padx=2)
        tk.Button(row1, text="Zoom -", command=lambda: self._zoom(1 / 1.25), width=8).pack(side="left", padx=(12, 2))
        tk.Button(row1, text="Zoom +", command=lambda: self._zoom(1.25), width=8).pack(side="left", padx=2)
        tk.Button(row1, text="Reset view (0)", command=self._reset_view, width=14).pack(side="left", padx=2)
        tk.Button(row1, text="Clear clicks", command=self._clear_clicks, width=12).pack(side="left", padx=(12, 2))
        tk.Button(row1, text="Undo (Ctrl+Z)", command=self._undo, width=13).pack(side="left", padx=2)

        row2 = tk.Frame(self.frame_work, padx=10, pady=4)
        row2.pack(fill="x")
        tk.Button(
            row2, text="USABLE (U)", command=lambda: self._judge("usable"), width=14,
            bg="#2e7d32", fg="white", font=("Segoe UI", 10, "bold"),
        ).pack(side="left", padx=2)
        tk.Button(
            row2, text="UNUSABLE (N)", command=lambda: self._judge("unusable"), width=14,
            bg="#8e24aa", fg="white", font=("Segoe UI", 10, "bold"),
        ).pack(side="left", padx=2)
        tk.Button(
            row2, text="UNCERTAIN (?)", command=lambda: self._judge("uncertain"), width=14,
            bg="#f9a825", fg="black", font=("Segoe UI", 10, "bold"),
        ).pack(side="left", padx=2)
        self.flag_var = tk.BooleanVar(value=False)
        tk.Checkbutton(row2, text="Flag (F)", variable=self.flag_var).pack(side="left", padx=(16, 2))
        self.reason_var = tk.StringVar(value="")
        self.reason_combo = ttk.Combobox(
            row2, textvariable=self.reason_var, values=list(FLAG_REASONS), state="readonly", width=20
        )
        self.reason_combo.pack(side="left", padx=2)
        self.practice_next_btn = tk.Button(row2, text="Next practice example", command=self._practice_next, width=22)

        status = tk.Frame(self.frame_work, padx=10, pady=2)
        status.pack(fill="x")
        self.status_var = tk.StringVar(value="")
        tk.Label(status, textvariable=self.status_var, anchor="w", justify="left", wraplength=1100).pack(fill="x")
        self.coords_var = tk.StringVar(value="Move the mouse over a panel to read its position in µm")
        tk.Label(status, textvariable=self.coords_var, font=("Consolas", 9), anchor="w").pack(fill="x")
        tk.Label(status, text=KEY_HELP, font=("Segoe UI", 9), fg="#555555", anchor="w").pack(fill="x")

        self.frame_done = tk.Frame(root, padx=24, pady=16)
        self.done_var = tk.StringVar(value="")
        tk.Label(
            self.frame_done, textvariable=self.done_var, font=("Segoe UI", 13, "bold"),
            wraplength=1000, justify="left",
        ).pack(anchor="w", pady=(0, 10))
        self.done_action_btn = tk.Button(self.frame_done, text="", command=self._done_action, width=24)
        self.done_action_btn.pack(anchor="w", pady=4)
        self.notes_frame = tk.Frame(self.frame_done, pady=12)
        tk.Label(
            self.notes_frame,
            text=(
                "Optional notes (available now that every item has an answer). Notes are stored for the "
                "coordinator and never change an answer."
            ),
            font=("Segoe UI", 10), wraplength=1000, justify="left",
        ).pack(anchor="w")
        pick = tk.Frame(self.notes_frame)
        pick.pack(anchor="w", pady=6)
        tk.Label(pick, text="Item:").pack(side="left")
        self.note_item_var = tk.StringVar(value="")
        self.note_item_combo = ttk.Combobox(pick, textvariable=self.note_item_var, state="readonly", width=14)
        self.note_item_combo.pack(side="left", padx=6)
        self.note_text = tk.Text(self.notes_frame, height=5, width=110, wrap="word")
        self.note_text.pack(anchor="w")
        note_row = tk.Frame(self.notes_frame)
        note_row.pack(anchor="w", pady=4)
        tk.Button(note_row, text="Save note", command=self._save_note, width=14).pack(side="left")
        self.note_status_var = tk.StringVar(value="")
        tk.Label(note_row, textvariable=self.note_status_var, font=("Segoe UI", 10)).pack(side="left", padx=10)
        self.notes_frame.pack(anchor="w")

    def _bind(self) -> None:
        c = self.canvas
        c.bind("<Configure>", lambda _e: self._redraw())
        c.bind("<Button-1>", self._on_click)
        c.bind("<Motion>", self._on_motion)
        c.bind("<Leave>", lambda _e: self._clear_hover())
        c.bind("<MouseWheel>", self._on_wheel)
        c.bind("<ButtonPress-3>", self._pan_start)
        c.bind("<B3-Motion>", self._pan_drag)

        r = self.tk_root
        bindings = {
            "u": lambda: self._judge("usable"),
            "n": lambda: self._judge("unusable"),
            "question": lambda: self._judge("uncertain"),
            "f": self._toggle_flag,
            "plus": lambda: self._zoom(1.25),
            "equal": lambda: self._zoom(1.25),
            "minus": lambda: self._zoom(1 / 1.25),
            "0": self._reset_view,
            "Left": lambda: self._go(-1),
            "Right": lambda: self._go(1),
        }
        for key, fn in bindings.items():
            if len(key) == 1 and key.isalpha():
                r.bind(f"<{key.lower()}>", lambda _e, f=fn: self._key(f))
                r.bind(f"<{key.upper()}>", lambda _e, f=fn: self._key(f))
            else:
                r.bind(f"<{key}>", lambda _e, f=fn: self._key(f))
        r.bind("<Control-z>", lambda _e: self._key(self._undo))
        r.bind("<Control-Z>", lambda _e: self._key(self._undo))

    # ------------------------------------------------------------------ phase control

    def _show(self, frame: Any) -> None:
        for f in (self.frame_message, self.frame_slides, self.frame_work, self.frame_done):
            f.pack_forget()
        frame.pack(fill="both", expand=True)
        self._current_frame = frame

    def _message(self, text: str) -> None:
        self.message_var.set(text)
        self.phase = "message"
        self._show(self.frame_message)

    def _start(self) -> None:
        if self.mode == TUTORIAL_MODE:
            try:
                self.practice_items = load_practice(self.audit_root)
            except (PracticeMissingError, ValueError, OSError) as exc:
                self._message(f"{exc}\n\nNothing has been recorded.")
                return
            self._show_slides()
            return
        try:
            self.queue = load_queue(self.audit_root, self.mode)
        except QueueMissingError as exc:
            self._message(f"{exc}.\n\nThe coordinator has not prepared this audit yet. Nothing has been recorded.")
            return
        except (AuditError, ValueError, OSError, json.JSONDecodeError) as exc:
            self._message(f"The {self.mode} queue could not be opened: {exc}\n\nNothing has been recorded.")
            return
        if not self.skip_tutorial:
            try:
                self.practice_items = load_practice(self.audit_root)
                tutorial_done = practice_complete(self.audit_root, self.practice_items)
            except (PracticeMissingError, ValueError, OSError) as exc:
                self._message(f"The tutorial is not available: {exc}\n\nThe audit cannot start yet.")
                return
            if not tutorial_done:
                self._show_slides()
                return
        self._begin_audit()

    def _show_slides(self) -> None:
        self.phase = "slides"
        self._slide_index = 0
        self._render_slide()
        self._show(self.frame_slides)

    def _render_slide(self) -> None:
        slide = SLIDES[self._slide_index]
        self.slide_title_var.set(f"Tutorial {self._slide_index + 1} of {len(SLIDES)}: {slide['title']}")
        self.slide_body_var.set(slide["body"])
        for child in self.slide_images.winfo_children():
            child.destroy()
        self._photo_refs = []
        if slide.get("examples"):
            for kind in ("usable", "unusable"):
                example = next((p for p in self.practice_items if p.truth.kind == kind), None)
                if example is None:
                    continue
                photo = self._thumbnail(example.png)
                col = self._tk.Frame(self.slide_images, padx=8)
                col.pack(side="left", anchor="n")
                if photo is not None:
                    self._photo_refs.append(photo)
                    self._tk.Label(col, image=photo).pack()
                self._tk.Label(col, text=f"Example: {kind.upper()}", font=("Segoe UI", 10, "bold")).pack()
        self.slide_back_btn.configure(state="normal" if self._slide_index > 0 else "disabled")
        last = self._slide_index == len(SLIDES) - 1
        self.slide_next_btn.configure(text="Start practice" if last else "Next")

    def _slide_back(self) -> None:
        if self._slide_index > 0:
            self._slide_index -= 1
            self._render_slide()

    def _slide_next(self) -> None:
        if self._slide_index < len(SLIDES) - 1:
            self._slide_index += 1
            self._render_slide()
        else:
            self._begin_practice()

    def _thumbnail(self, png: str) -> Any:
        from PIL import ImageTk

        try:
            path = guard_path(self.audit_root, self.audit_root / png)
            if not path.is_file():
                return None
            with Image.open(path) as im:
                img = im.convert("RGB")
            img = img.resize((int(img.width * 0.62), int(img.height * 0.62)), Image.Resampling.LANCZOS)
            return ImageTk.PhotoImage(img)
        except (ValueError, OSError):
            return None

    def _begin_practice(self) -> None:
        try:
            self.session = PracticeSession(self.audit_root, self.practice_items)
        except (AuditError, ValueError, OSError) as exc:
            self._message(f"The tutorial could not start: {exc}")
            return
        self.phase = "practice"
        if self.session.is_complete:
            self._show_done()
            return
        self._after_navigation()

    def _begin_audit(self) -> None:
        try:
            self.session = AuditSession(self.audit_root, self.mode, self.queue.items, window_um=self.queue.window_um)
        except (AuditError, ValueError, OSError) as exc:
            self._message(f"The audit could not start: {exc}")
            return
        self.phase = "audit"
        if self.session.is_complete:
            self._show_done()
            return
        self._after_navigation()

    def _after_navigation(self) -> None:
        self._load_item_ui()
        self._show(self.frame_work)
        self._redraw()
        self._refresh_header()

    def _show_done(self) -> None:
        self._show(self.frame_done)
        if self.phase == "practice":
            if self.mode == TUTORIAL_MODE:
                self.done_var.set(
                    "Tutorial complete. You can close this window. When ready, start the audit with "
                    "phase2\\s06\\ui\\audit.ps1 -Mode reduced."
                )
                self.done_action_btn.pack_forget()
            else:
                self.done_var.set("Tutorial complete. Press the button below to start the audit.")
                self.done_action_btn.configure(text="Start the audit")
                self.done_action_btn.pack(anchor="w", pady=4)
            self.notes_frame.pack_forget()
            return
        self.done_var.set("Audit complete; results are scored by the coordinator.")
        self.done_action_btn.configure(text="Back to items (review or change an answer)")
        self.done_action_btn.pack(anchor="w", pady=4)
        self._refresh_note_items()
        self.notes_frame.pack(anchor="w")

    def _done_action(self) -> None:
        if self.phase == "practice":
            self._begin_audit()
        else:
            self._after_navigation()

    def _refresh_note_items(self) -> None:
        s = self.session
        if not isinstance(s, AuditSession):
            return
        self._note_map = {f"Item {i + 1}": it.item for i, it in enumerate(s.items)}
        self.note_item_combo.configure(values=list(self._note_map))
        if not self.note_item_var.get():
            self.note_item_var.set(f"Item {s.index + 1}")

    def _save_note(self) -> None:
        s = self.session
        if not isinstance(s, AuditSession) or isinstance(s, PracticeSession):
            return
        item = self._note_map.get(self.note_item_var.get())
        text = self.note_text.get("1.0", "end")
        try:
            s.add_note(item or "", text)
        except (PermissionError, ValueError) as exc:
            self.note_status_var.set(str(exc))
            return
        self.note_text.delete("1.0", "end")
        self.note_status_var.set("Note saved.")

    # ------------------------------------------------------------------ per-item state

    def _ready(self) -> bool:
        return (
            self._current_frame is self.frame_work
            and self.session is not None
            and self.phase in ("audit", "practice")
        )

    def _load_item_ui(self) -> None:
        s = self.session
        assert s is not None
        live = s.live_submission(s.index)
        self.flag_var.set(bool(live and live.get("flag")))
        self.reason_var.set((live.get("flag_reason") or "") if live else "")
        self.feedback_var.set("")
        if self.phase == "practice":
            self.practice_next_btn.pack(side="left", padx=(16, 2))
        else:
            self.practice_next_btn.pack_forget()
        self._load_overlay()
        if self._overlay_error:
            self.status_var.set(self._overlay_error)
        elif live:
            self.status_var.set(
                "Already answered. Change the clicks or press a judgment key to revise (this replaces the old answer)."
            )
        else:
            self.status_var.set(DEFAULT_STATUS)

    def _load_overlay(self) -> None:
        s = self.session
        assert s is not None
        self._image = None
        self._geometry = None
        self._overlay_error = None
        png = s.current.png
        if png not in self._image_cache:
            try:
                path = guard_path(self.audit_root, self.audit_root / png)
            except ValueError as exc:
                self._overlay_error = str(exc)
                return
            if not path.is_file():
                self._overlay_error = "The overlay image for this item is missing. Choose Uncertain and flag 'other'."
                return
            with Image.open(path) as im:
                self._image_cache = {png: im.convert("RGB").copy()}  # single-entry cache keeps memory flat
        img = self._image_cache[png]
        try:
            geom = detect_panel_boxes(img, window_um=s.window_um)
        except ValueError:
            self._overlay_error = (
                "The two panel frames could not be detected in this image. Choose Uncertain and flag 'poor_image'."
            )
            return
        self._image = img
        self._geometry = geom

    def _refresh_header(self) -> None:
        s = self.session
        if s is None:
            return
        p = s.progress()
        if self.phase == "practice":
            self.header_var.set(f"Tutorial example {s.index + 1} of {s.total} (practice, not scored)")
            self.progress_var.set(f"{p['done']} of {p['total']} examples answered   |   zoom {self.view_zoom:.2f}x")
        else:
            self.header_var.set(f"Item {s.index + 1} of {s.total}")
            self.progress_var.set(
                f"{p['done']} of {p['total']} done   |   about {p['eta_minutes']} min left   |   zoom {self.view_zoom:.2f}x"
            )

    # ------------------------------------------------------------------ actions

    def _typing(self) -> bool:
        try:
            widget = self.tk_root.focus_get()
        except Exception:  # noqa: BLE001 - focus lookup can fail for destroyed widgets
            return False
        return widget is not None and widget.winfo_class() in ("Text", "Entry", "TEntry", "TCombobox")

    def _key(self, fn: Any) -> None:
        if self._typing():
            return
        fn()

    def _judge(self, judgment: str) -> None:
        if not self._ready():
            return
        s = self.session
        assert s is not None
        flag = bool(self.flag_var.get())
        reason = (self.reason_var.get() or None) if flag else None
        if flag and reason is None:
            self.status_var.set("Choose a flag reason from the list first, or untick the flag.")
            return
        try:
            event = s.submit(judgment, flag=flag, flag_reason=reason)
        except ValueError as exc:
            self.status_var.set(str(exc))
            return
        if isinstance(s, PracticeSession):
            self._show_feedback(s.feedback_for(event))
            self.status_var.set("Practice answer saved. Press 'Next practice example' to continue.")
            self._refresh_header()
            self._redraw()
            return
        nxt = s.next_unanswered_index(s.index)
        if nxt is None:
            self._show_done()
            return
        s.enter(nxt)
        self._after_navigation()
        self.status_var.set(f"Saved. Moved to the next unanswered item.")

    def _show_feedback(self, fb: dict[str, Any]) -> None:
        # Feedback exists only in the tutorial; evaluation never calls this.
        self.feedback_var.set("\n".join(fb["lines"]))

    def _practice_next(self) -> None:
        s = self.session
        if s is None or self.phase != "practice":
            return
        nxt = s.next_unanswered_index(s.index)
        if nxt is None:
            self._show_done()
            return
        s.enter(nxt)
        self._after_navigation()

    def _go(self, delta: int) -> None:
        s = self.session
        if s is None:
            return
        if self._current_frame is not self.frame_work:
            self._after_navigation()
            return
        if not s.go_relative(delta):
            self.status_var.set("Already at the " + ("first" if delta < 0 else "last") + " item.")
            return
        self._after_navigation()

    def _undo(self) -> None:
        if not self._ready():
            return
        s = self.session
        assert s is not None
        if s.undo_click() is not None:
            self.status_var.set("Undid the last click.")
            self._redraw()
            return
        item_retracted = s.undo_last_submission()
        if item_retracted is None:
            self.status_var.set("Nothing to undo on this item.")
            return
        self._after_navigation()
        self.status_var.set("Retracted your answer for this item. Submit again to replace it.")

    def _clear_clicks(self) -> None:
        if self._ready():
            self.session.clear_clicks()  # type: ignore[union-attr]
            self._redraw()

    def _toggle_flag(self) -> None:
        if self._ready():
            self.flag_var.set(not bool(self.flag_var.get()))

    def _zoom(self, factor: float) -> None:
        self.view_zoom = max(1.0, min(8.0, self.view_zoom * factor))
        if self.view_zoom == 1.0:
            self.pan_x = self.pan_y = 0.0
        self._redraw()
        self._refresh_header()

    def _reset_view(self) -> None:
        self.view_zoom, self.pan_x, self.pan_y = 1.0, 0.0, 0.0
        self._redraw()
        self._refresh_header()

    # ------------------------------------------------------------------ mouse

    def _on_click(self, event: Any) -> None:
        if self._ready() and self._transform is None:
            self._redraw()  # canvas may not have been mapped yet; build the view mapping now
        if not self._ready() or self._geometry is None or self._transform is None:
            return
        hit = canvas_to_um(float(event.x), float(event.y), self._geometry, self._transform)
        if hit is None:
            self.status_var.set(
                "Outside the panels. Click inside the left (H&E) or right (transcripts) square."
            )
            return
        panel, x, y = hit
        self.session.click(panel, x, y)  # type: ignore[union-attr]
        label = "H&E" if panel == "he" else "transcripts"
        self.status_var.set(f"Marked {label} at {x:.2f}, {y:.2f} µm. Mark both panels, then press U.")
        self._redraw()

    def _on_motion(self, event: Any) -> None:
        self._hover = (float(event.x), float(event.y))
        if self._transform is None or self._geometry is None:
            return
        self.canvas.delete("hover")
        self._draw_hover()

    def _clear_hover(self) -> None:
        self._hover = None
        self.canvas.delete("hover")

    def _on_wheel(self, event: Any) -> None:
        self._zoom(1.2 if getattr(event, "delta", 0) > 0 else 1 / 1.2)

    def _pan_start(self, event: Any) -> None:
        self._drag = (int(event.x), int(event.y))

    def _pan_drag(self, event: Any) -> None:
        if self._drag is None:
            return
        dx = int(event.x) - self._drag[0]
        dy = int(event.y) - self._drag[1]
        self._drag = (int(event.x), int(event.y))
        if self.view_zoom > 1.0:
            self.pan_x += dx
            self.pan_y += dy
            self._redraw()

    # ------------------------------------------------------------------ drawing

    def _clamp_pan(self, cw: int, ch: int) -> None:
        if self._image is None:
            return
        fit = min(cw / self._image.width, ch / self._image.height)
        disp_w = self._image.width * fit * self.view_zoom
        disp_h = self._image.height * fit * self.view_zoom
        max_x = max(0.0, (disp_w - cw) / 2.0)
        max_y = max(0.0, (disp_h - ch) / 2.0)
        self.pan_x = max(-max_x, min(max_x, self.pan_x))
        self.pan_y = max(-max_y, min(max_y, self.pan_y))

    def _redraw(self) -> None:
        from PIL import ImageTk

        c = self.canvas
        c.delete("all")
        self._transform = None
        if not self._ready():
            return
        cw, ch = int(c.winfo_width()), int(c.winfo_height())
        if cw < 50 or ch < 50:
            return
        if self._image is None or self._geometry is None:
            c.create_text(
                cw / 2, ch / 2, text=self._overlay_error or "No image", fill="#ffcc80",
                font=("Segoe UI", 12), width=max(200, cw - 80), justify="center",
            )
            return
        self._clamp_pan(cw, ch)
        img = self._image
        t = DisplayTransform(
            canvas_width=cw, canvas_height=ch, image_width=img.width, image_height=img.height,
            zoom=self.view_zoom, pan_x=self.pan_x, pan_y=self.pan_y, dpi_scale=1.0,
        )
        self._transform = t
        x0, y0 = t.canvas_to_image(0, 0)
        x1, y1 = t.canvas_to_image(cw, ch)
        ix0, iy0 = max(0, int(math.floor(x0))), max(0, int(math.floor(y0)))
        ix1, iy1 = min(img.width, int(math.ceil(x1))), min(img.height, int(math.ceil(y1)))
        if ix1 > ix0 and iy1 > iy0:
            crop = img.crop((ix0, iy0, ix1, iy1))
            dw = max(1, round((ix1 - ix0) * t.scale))
            dh = max(1, round((iy1 - iy0) * t.scale))
            self._photo = ImageTk.PhotoImage(crop.resize((dw, dh), Image.Resampling.LANCZOS))
            cx, cy = t.image_to_canvas(ix0, iy0)
            c.create_image(round(cx), round(cy), anchor="nw", image=self._photo)

        s = self.session
        assert s is not None
        if s.pending_he is not None:
            self._draw_marker("he", s.pending_he, "#00e676")
        if s.pending_tx is not None:
            self._draw_marker("tx", s.pending_tx, "#ff9800")
        self._draw_hover()
        self._refresh_header()

    def _draw_marker(self, panel: str, point: list[float], color: str) -> None:
        assert self._geometry is not None and self._transform is not None
        cx, cy = um_to_canvas(panel, point[0], point[1], self._geometry, self._transform)
        r = 7
        c = self.canvas
        c.create_oval(cx - r, cy - r, cx + r, cy + r, outline=color, width=2)
        c.create_line(cx - 12, cy, cx + 12, cy, fill=color, width=1)
        c.create_line(cx, cy - 12, cx, cy + 12, fill=color, width=1)
        tag = "H&E" if panel == "he" else "transcripts"
        c.create_text(
            cx + 12, cy - 12, text=f"{tag} ({point[0]:.2f}, {point[1]:.2f})", fill=color,
            anchor="sw", font=("Consolas", 9, "bold"),
        )

    def _draw_hover(self) -> None:
        if self._hover is None or self._geometry is None or self._transform is None:
            return
        hit = canvas_to_um(self._hover[0], self._hover[1], self._geometry, self._transform)
        if hit is None:
            self.coords_var.set("Outside the panels")
            return
        panel, x, y = hit
        label = "H&E" if panel == "he" else "transcripts"
        self.coords_var.set(f"{label}: x = {x:.2f} µm, y = {y:.2f} µm")
        # Own-panel crosshair always. The mirrored crosshair in the other panel is tutorial-only and appears
        # only after that practice example has been answered; evaluation never shows it (it would anchor the reviewer).
        mirror_allowed = self.phase == "practice" and self.session is not None and self.session.live_submission(
            self.session.index
        ) is not None
        for other in ("he", "tx"):
            if other != panel and not mirror_allowed:
                continue
            mx, my = um_to_canvas(other, x, y, self._geometry, self._transform)
            color = "#00e5ff" if other == panel else "#90a4ae"
            dash = None if other == panel else (4, 3)
            self.canvas.create_line(mx - 16, my, mx + 16, my, fill=color, dash=dash, tags="hover")
            self.canvas.create_line(mx, my - 16, mx, my + 16, fill=color, dash=dash, tags="hover")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="s06 blinded registration audit (human overlay review).")
    parser.add_argument("--mode", default="reduced", help="tutorial, or the name of a queue_<mode>.json (default reduced)")
    parser.add_argument("--root", default=str(DEFAULT_ROOT), help="audit root (default local/phase2/s06/audit)")
    parser.add_argument(
        "--skip-tutorial",
        action="store_true",
        help="DEV/TEST ONLY: skip the tutorial gate. Not for the real audit.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.skip_tutorial and os.environ.get(DEV_ENV) != "1":
        print(json.dumps({"error": f"--skip-tutorial is for development only (set {DEV_ENV}=1)"}))
        return 2
    if not (args.mode == TUTORIAL_MODE or MODE_PATTERN.match(args.mode)):
        print(json.dumps({"error": f"invalid mode {args.mode!r}"}))
        return 2
    try:
        _enable_windows_dpi_awareness()
        import tkinter as tk

        root = tk.Tk()
        AuditApp(root, args.root, args.mode, skip_tutorial=args.skip_tutorial)
        root.mainloop()
        return 0
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(json.dumps({"error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
