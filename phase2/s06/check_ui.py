"""Validate review package integrity and start the hidden UI without submitting answers."""
import json
from collections import Counter
from pathlib import Path
from .audit import frame, build, score
from .ui import app
from .screen import HERE
from .extension import plan


def check():
    root = frame.AUDIT_ROOT
    receipt = json.loads((HERE/"audit/results/build_receipt.json").read_text())
    source = frame.load_frame()
    for rec in receipt["queues"]:
        mode = rec["mode"]
        queue = root/f"queue_{mode}.json"
        assert rec["queue_sha256"]==build.sha(queue)
        items = json.loads(queue.read_text())["items"]
        key = score.load_key(root,mode)
        assert len(key)==len(items)==rec["n_items"]
        assert set(key)=={r["item"] for r in items}
        assert all(set(r)=={"item","png"} and (root/r["png"]).is_file() for r in items)
    key = score.load_key(root,"reduced")
    first = [r for r in key.values() if r["role"]=="random"]
    assert Counter(r["sample"] for r in first)=={r["sample"]:2 for r in source}
    assert len(plan(source,{r["code"] for r in first},20261222))==150
    print("Queues verified",score.score(root)["verdict"])


if __name__=="__main__":
    import tkinter as tk
    check()
    import tempfile
    import shutil
    from .ui.session import load_queue
    from .second_reader import DEST
    load_queue(frame.AUDIT_ROOT,"reduced")
    for skip in (False,True):
        # Keep test locks and any generated response directories off the real audit.
        scratch = tempfile.TemporaryDirectory()
        copy = Path(scratch.name)/"packet"
        shutil.copytree(DEST,copy,ignore=shutil.ignore_patterns("responses"))
        w = tk.Tk()
        w.withdraw()
        ui = app.AuditApp(w,str(copy),"reduced",skip_tutorial=skip)
        w.update()
        print(ui.phase)
        w.destroy()
        scratch.cleanup()

