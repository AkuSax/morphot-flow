"""Blinded human registration-validation audit (s06) for Xenium overlays.

Modules:
  session.py  GUI-free controller: queues, append-only responses, replay, ETA, practice feedback.
  app.py      Thin Tkinter layer over session.py (reuses phase2.production.registration.gui geometry).
  test_ui.py  Unit tests (temp dirs, synthetic PNGs) plus an optional headless Tk smoke test.

Launch from the repository root with ``.\\phase2\\s06\\ui\\audit.ps1 -Mode reduced``.
"""
