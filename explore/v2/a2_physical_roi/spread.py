"""Mean feature covariance of the public sections, which fixes the scale of the learned Gamma (shift.spread)."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "explore/vm"))
import home  # noqa: E402

s = 0
for i in home.IDS:
    z = np.load(home.HOME / f"sums/uni2h_56/{i}.npz")
    s = s + z["gram"] / int(z["n"])
np.save(HERE / ".cache/gamma/spread.npy", s / len(home.IDS))
print("trace", np.trace(s) / len(home.IDS))
