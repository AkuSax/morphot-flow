"""Inventory the released analytical files. Exclude the separate mobile project."""
import hashlib
import json
import platform
from pathlib import Path
import numpy,scipy,PIL

HERE=Path("phase2/s06")
LOCAL=Path("local/phase2/s06")


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    files={p.relative_to(HERE).as_posix():digest(p) for p in sorted(HERE.rglob("*"))
           if p.is_file() and p.suffix in {".md",".py",".ps1",".txt",".json",".jsonl",".sha256"}
           and "mobile" not in p.parts and "__pycache__" not in p.parts and p!=HERE/"release.json"}
    frozen=json.loads((HERE/"challenge/BUILD.json").read_text())
    for name,field in [("key_private.json","key_sha256"),("blinded/manifest.json","manifest_sha256")]:
        assert digest(LOCAL/"challenge"/name)==frozen[field]
    data=dict(baseline="6bef603",stage="post-review",python=platform.python_version(),
              libraries=dict(numpy=numpy.__version__,scipy=scipy.__version__,Pillow=PIL.__version__),
              key_sha256=frozen["key_sha256"],manifest_sha256=frozen["manifest_sha256"],files=files)
    (HERE/"release.json").write_text(json.dumps(data,indent=2)+"\n")
    print(len(files),"files recorded")


if __name__=="__main__":
    main()
