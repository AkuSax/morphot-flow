"""Blinded queues for the reduced s06 human audit. Copies frozen overlays; edits nothing frozen.

    python -B -m phase2.s06.audit.build                 # reduced + full queues (refuses to overwrite)
    python -B -m phase2.s06.audit.build escalation      # after scoring: queue for escalated samples
    python -B -m phase2.s06.audit.build targeted FILE   # FILE: JSON list of original overlay codes

Layout under local/phase2/s06/audit/ (git-ignored):
    queue_<mode>.json, overlays/<item>.png   public to the review app: item codes and pixels only
    ../coordinator_keys/key_<mode>.json                  item -> original code, sample, donor, role, truth
    ../coordinator_keys/seed_<mode>.txt                  sampling seed (published after the audit closes)
    responses/<mode>/events.jsonl            written only by the review app
"""
from __future__ import annotations

import hashlib
import json
import secrets
import sys
from pathlib import Path

import numpy as np
from PIL import Image

from phase2.s06.audit import frame as fr

PER_SAMPLE_REDUCED = 2
REPEATS_REDUCED = 4
SENTINELS = {"reduced": ("displaced", "displaced", "mismatched", "mismatched"),
             "full": ("displaced", "displaced", "mismatched", "mismatched")}
MIN_REPEAT_GAP = 20
RECEIPT = Path(__file__).with_name("results") / "build_receipt.json"


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def receipt_for(root: Path) -> Path:
    """Tracked receipt for the real audit root; <root>/build_receipt.json for any other root.
    The review app checks every queue against it (phase2/s06/ui/session.verify_queue)."""
    return RECEIPT if Path(root).resolve() == fr.AUDIT_ROOT.resolve() else Path(root) / "build_receipt.json"


def add_to_receipt(root: Path, entry: dict) -> None:
    path = receipt_for(root)
    data = json.loads(path.read_text(encoding="utf-8"))
    if any(q["mode"] == entry["mode"] for q in data["queues"]):
        raise FileExistsError(f"{entry['mode']} already in the receipt")
    data["queues"].append(entry)
    path.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")


def copy_clean(src: Path, dest: Path, compress_level: int = 6) -> None:
    """Re-encode pixels only, so no filename, text chunk or timestamp survives. Repeats use a
    different zlib level so their file bytes differ from the first copy (pixels are identical)."""
    with Image.open(src) as im:
        rgb = im.convert("RGB")
    if rgb.size != (880, 440):
        raise ValueError(f"unexpected overlay size {rgb.size}: {src}")
    Image.frombytes("RGB", rgb.size, rgb.tobytes()).save(dest, format="PNG", optimize=False,
                                                          compress_level=compress_level)


def new_code(taken: set[str]) -> str:
    while True:
        c = secrets.token_hex(4)
        if c not in taken:
            taken.add(c)
            return c


def place_repeats(order: list[dict], repeats: list[dict], rng) -> list[dict]:
    """Insert repeat items at random positions at least MIN_REPEAT_GAP after their first copy."""
    for rep in repeats:
        first = next(i for i, x in enumerate(order) if x.get("code") == rep["code"] and x["role"] != "repeat")
        lo = min(first + MIN_REPEAT_GAP, len(order))
        order.insert(int(rng.integers(lo, len(order) + 1)), rep)
    return order


def select_reduced(frame: list[dict], rng) -> list[dict]:
    by_sample: dict[str, list[dict]] = {}
    for r in frame:
        by_sample.setdefault(r["sample"], []).append(r)
    chosen = []
    for s in sorted(by_sample):
        rows = sorted(by_sample[s], key=lambda r: r["code"])
        for k in rng.choice(len(rows), PER_SAMPLE_REDUCED, replace=False):
            chosen.append(dict(rows[int(k)], role="random"))
    return chosen


def sentinel_pool(root: Path) -> list[dict]:
    data = json.loads((fr.private_dir(root) / "sentinels.json").read_text(encoding="utf-8"))
    return data["sentinels"]


def write_queue(root: Path, mode: str, entries: list[dict], seed: int | None, note: str) -> dict:
    """entries: frame rows with role, or sentinel dicts with role='sentinel'."""
    q, key_path = root / f"queue_{mode}.json", fr.private_dir(root) / f"key_{mode}.json"
    if q.exists() or key_path.exists():
        raise FileExistsError(f"{q} exists; queues are frozen once built")
    if (root / "responses" / mode).exists():
        raise FileExistsError(f"responses for {mode} exist; refusing to rebuild")
    (root / "overlays").mkdir(parents=True, exist_ok=True)
    (fr.private_dir(root)).mkdir(parents=True, exist_ok=True)
    taken = {p.stem for p in (root / "overlays").glob("*.png")}
    items, key = [], {}
    for e in entries:
        item = new_code(taken)
        if e["role"] == "sentinel":
            src = fr.private_dir(root) / "sentinels" / f"{e['item']}.png"
            key[item] = dict(role="sentinel", sentinel=e["item"], truth=e["truth"], source=e["source"])
        else:
            src = Path(e["png"])
            key[item] = {k: e[k] for k in ("role", "code", "sample", "cohort", "donor", "array",
                                           "diagnosis", "primary", "landmark_row", "centre_um")}
        copy_clean(src, root / "overlays" / f"{item}.png", 9 if e["role"] == "repeat" else 6)
        items.append(dict(item=item, png=f"overlays/{item}.png"))
    queue = dict(schema="s06.audit_queue.v1", mode=mode, window_um=30.0, pixel_um=0.2125, items=items)
    q.write_text(json.dumps(queue, indent=1), encoding="utf-8")
    key_path.write_text(json.dumps(dict(schema="s06.audit_key.v1", mode=mode, note=note, items=key),
                                   indent=1), encoding="utf-8")
    if seed is not None:
        (fr.private_dir(root) / f"seed_{mode}.txt").write_text(str(seed), encoding="utf-8")
    roles: dict[str, int] = {}
    for v in key.values():
        roles[v["role"]] = roles.get(v["role"], 0) + 1
    return dict(mode=mode, n_items=len(items), roles=roles, queue_sha256=sha(q),
                seed_sha256=None if seed is None else hashlib.sha256(str(seed).encode()).hexdigest())


def build_initial(root: Path = fr.AUDIT_ROOT, frame: list[dict] | None = None,
                  sentinels: list[dict] | None = None, seed: int | None = None) -> dict:
    real = frame is None
    frame = fr.load_frame() if real else frame
    sentinels = sentinel_pool(root) if sentinels is None else sentinels
    seed = secrets.randbits(63) if seed is None else seed
    rng = np.random.default_rng(seed)
    pool = {k: [s for s in sentinels if s["truth"]["kind"] == k] for k in ("displaced", "mismatched")}
    for k in pool:
        pool[k] = [pool[k][int(i)] for i in rng.permutation(len(pool[k]))]

    def take(mode):
        return [dict(pool[k].pop(), role="sentinel") for k in SENTINELS[mode]]

    reduced = select_reduced(frame, rng)
    order = reduced + take("reduced")
    order = [order[int(i)] for i in rng.permutation(len(order))]
    # Repeat sources come from early enough positions that the copy can follow >= MIN_REPEAT_GAP later.
    early = [x for x in order[:len(order) - MIN_REPEAT_GAP] if x["role"] == "random"]
    reps = [dict(early[int(i)], role="repeat") for i in rng.choice(len(early), REPEATS_REDUCED, replace=False)]
    order = place_repeats(order, reps, rng)
    full = [dict(r, role="census") for r in frame] + take("full")
    full = [full[int(i)] for i in rng.permutation(len(full))]
    receipt = dict(
        schema="s06.audit_build_receipt.v1",
        design="reduced: 2 random of 12 per sample (30 samples) + 4 blinded repeats + 4 sentinels; "
               "full: all 360 + 4 different sentinels",
        inputs={p.as_posix(): sha(p) for p in (fr.ORIGINAL_KEY, fr.TMA5_KEY)} if real else {},
        frame_png_manifest_sha256=hashlib.sha256("".join(
            f"{r['code']}:{sha(Path(r['png']))}\n" for r in sorted(frame, key=lambda r: r["code"])
        ).encode()).hexdigest(),
        queues=[write_queue(root, "reduced", order, seed, "stratified random audit"),
                write_queue(root, "full", full, seed, "census")],
    )
    path = receipt_for(root)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(receipt, indent=1) + "\n", encoding="utf-8")
    return receipt


def reviewed_codes(root: Path) -> set[str]:
    from phase2.s06.audit.score import live_submissions, load_key
    done = set()
    for kp in (fr.private_dir(root)).glob("key_*.json"):
        mode = kp.stem[4:]
        key = load_key(root, mode)
        for item in live_submissions(root, mode):
            if item in key and "code" in key[item]:
                done.add(key[item]["code"])
    return done


def build_followup(root: Path, mode: str, codes: list[str], role: str, note: str,
                   frame: list[dict] | None = None) -> dict:
    frame = fr.load_frame() if frame is None else frame
    by_code = {r["code"]: r for r in frame}
    unknown = [c for c in codes if c not in by_code]
    if unknown:
        raise KeyError(f"codes not in frame: {unknown[:3]}")
    rng = np.random.default_rng(secrets.randbits(63))
    rows = [dict(by_code[c], role=role) for c in codes]
    rows = [rows[int(i)] for i in rng.permutation(len(rows))]
    entry = write_queue(root, mode, rows, None, note)
    add_to_receipt(root, entry)
    return entry


def build_escalation(root: Path = fr.AUDIT_ROOT, frame: list[dict] | None = None) -> dict:
    """Next escalation round: all remaining overlays of samples needing full review (R1/R2), and
    two more random overlays of samples with only unresolved random answers (R3)."""
    from phase2.s06.audit.score import ESCALATION_MODES, score
    frame = fr.load_frame() if frame is None else frame
    result = score(root, frame=frame)
    if result["verdict"].startswith(("INCONCLUSIVE", "INCOMPLETE")):
        raise ValueError(result["verdict"])
    mode = next((m for m in ESCALATION_MODES if not (root / f"queue_{m}.json").exists()), None)
    if mode is None:
        raise ValueError("escalation rounds exhausted; move to full review")
    done = reviewed_codes(root)
    full = set(result["escalation"]["pending_full"])
    codes = [r["code"] for r in frame if r["sample"] in full and r["code"] not in done]
    rng = np.random.default_rng(secrets.randbits(63))
    for s in result["escalation"]["pending_plus2"]:
        left = sorted(r["code"] for r in frame if r["sample"] == s and r["code"] not in done)
        codes += [left[int(i)] for i in rng.choice(len(left), min(2, len(left)), replace=False)]
    if not codes:
        raise ValueError("nothing to escalate")
    return build_followup(root, mode, codes, "escalation", f"sample escalation ({mode})", frame)


def build_targeted(root: Path, codes: list[str], frame: list[dict] | None = None) -> dict:
    """Intentionally selected difficult or conflicting cases; analysed apart from the random audit."""
    done = reviewed_codes(root)
    fresh = [c for c in codes if c not in done]
    if not fresh:
        raise ValueError("every targeted code was already reviewed")
    return build_followup(root, "targeted", fresh, "targeted", "targeted cases; never pooled", frame)


def main(argv: list[str]) -> None:
    root = fr.AUDIT_ROOT
    if not argv:
        print(json.dumps(build_initial(root)["queues"], indent=1))
    elif argv[0] == "escalation":
        print(build_escalation(root))
    elif argv[0] == "targeted":
        print(build_targeted(root, json.loads(Path(argv[1]).read_text(encoding="utf-8"))))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])

