"""Exploratory checks after E6 (not preregistered).
(1) Stand-in captures that broke within the margin: break time and class of the capture run (row with t_birth == capture start).
(2) Remainder of the central claim: among pre-capture target runs with no mine up to 114+520 (Z_520), the share not captured, by A_birth.
"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from paper3.exit_rec import *


def load(pop):
    z = [np.load(f) for f in sorted(glob.glob(f"paper3/exit/{pop}_*.npz"), key=lambda f: int(f.split("_")[-1].split(".")[0]))]
    return np.concatenate([q["rows"] for q in z]).astype(np.int64), np.concatenate([q["out"] for q in z])


c = lambda X, k: X[:, 1 + k]
for pop in ("s5", "k6s", "sparse", "n5long", "k6long"):
    R, O = load(pop)
    br = np.nonzero(O[:, 7] > O[:, 1] + LCAP)[0]; print(f"== {pop}: {len(O)} orbits")
    if len(br):
        cr = R[np.isin(R[:, 0], br) & (c(R, C_TBIRTH) == O[R[:, 0], 1])]
        L = c(cr, C_FINAL); cls = c(cr, C_BCLS)
        print(f"{pop}: stand-in capture broke later in {len(br)} orbits; capture rows found {len(cr)} (rest: capture run not a target run); "
              f"break length pct 0/50/100 {np.percentile(L, [0, 50, 100]).tolist() if len(cr) else None}; "
              f"class (0 visited, 1 untouched black, 2 white) {dict(zip(*[a.tolist() for a in np.unique(cls, return_counts=True)]))}")
    pre = R[c(R, C_TBIRTH) <= O[R[:, 0], 1]]
    z = pre[c(pre, C_M0 + NK - 1) == 0]; A = c(z, C_ABIRTH)
    nc = (c(z, C_FINAL) != LCAP) | np.isin(z[:, 0], br)
    line = []
    for a, b in ((0, 1000), (1000, 2000), (2000, 4000), (4000, 8000), (8000, 16000), (16000, 10 ** 9)):
        m = (A >= a) & (A < b)
        if m.sum(): line.append(f"{a}-{b}: {int((nc & m).sum())}/{int(m.sum())}")
    print(f"   Z_520 not captured (or stand-in broke later) by A_birth: " + "; ".join(line))
