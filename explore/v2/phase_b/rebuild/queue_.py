"""A job queue in a shared folder. A claim is a directory that its owner touches; a claim left alone for ten minutes belongs to a lost machine."""
import json
import os
import socket
import threading
import time
import traceback

import common as C


def claim(name):
    d = C.Q / "claim" / name
    try:
        os.mkdir(d)
    except FileExistsError:
        try:
            # ages are compared on the file server's clock
            beat = C.Q / f"clock.{socket.gethostname()}"
            beat.touch()
            if beat.stat().st_mtime - d.stat().st_mtime < 600:
                return False
            os.rename(d, C.Q / "claim" / f".stale.{name}.{time.time():.0f}")
            os.mkdir(d)
        except OSError:
            return False
    return True


def serve(kinds, handle):
    (C.Q / "claim").mkdir(parents=True, exist_ok=True)
    (C.Q / "done").mkdir(exist_ok=True)
    (C.Q / "failed").mkdir(exist_ok=True)
    tries, host = {}, socket.gethostname()
    while not (C.Q / "STOP").exists():
        got = None
        for p in sorted((C.Q / "jobs").glob("*.json")):
            done = C.Q / "done" / p.name
            if done.exists() or tries.get(p.name, 0) >= 2:
                continue
            job = json.loads(p.read_text())
            if job["kind"] in kinds and claim(p.name):
                got = p.name, job
                break
        if not got:
            time.sleep(20)
            continue
        name, job = got
        if (C.Q / "done" / name).exists():
            continue
        stop = threading.Event()

        def beat():
            while not stop.wait(30):
                try:
                    os.utime(C.Q / "claim" / name)
                except OSError:
                    pass
        threading.Thread(target=beat, daemon=True).start()
        t0 = time.time()
        try:
            note = handle(job) or {}
            C.write(C.Q / "done" / name, json.dumps(dict(job, host=host, seconds=round(time.time() - t0, 1), **note)))
            print("done", name, round(time.time() - t0), "s", note, flush=True)
        except Exception:
            tries[name] = tries.get(name, 0) + 1
            err = traceback.format_exc()
            C.write(C.Q / "failed" / f"{name}.{host}.{tries[name]}", err)
            print("FAILED", name, err, flush=True)
            try:
                os.rmdir(C.Q / "claim" / name)
            except OSError:
                pass
        finally:
            stop.set()
