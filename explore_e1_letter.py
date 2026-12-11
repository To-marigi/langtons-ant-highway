"""Exploratory (s5, explore_geom_B.npz): E1 runs reaching 22, split by the letter at rel -13. Where do they end, and is
the failing read a re-read of a pre-word cell (previous visit rel -60..-9)? Which previous visit (rel) decides?"""
import numpy as np
from collections import Counter
PRE = 60; DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
E1 = int("RLRLLRRRRLLRRRRLLRLLRRRRLLRLLR".replace("R", "1").replace("L", "0"), 2)
z = np.load("explore_geom_B.npz"); R = z["runs"]; L = z["lets"]
ent = (R[:, 3].astype(np.int64) << 15) | R[:, 4]
sel = np.nonzero((R[:, 0] == 1) & (ent == E1))[0]
out = {0: [], 1: []}
for r in sel:
    lend = int(R[r, 1]); n = PRE + lend + 2 if lend < 114 else PRE + 115
    le = L[r, :n]; x = y = d = 0; last = {}; pv = np.full(n, -1)
    for i in range(n):
        p = (x, y); pv[i] = last.get(p, -1); last[p] = i
        d = (d + 1) & 3 if le[i] == 1 else (d + 3) & 3; x += DX[d]; y += DY[d]
    ifl = PRE + lend + 1
    prev = (pv[ifl] - PRE) if (lend < 114 and pv[ifl] >= 0) else None
    out[int(le[PRE - 13])].append((lend, prev, int(R[r, 2])))
for v in (1, 0):
    o = out[v]; le_ = np.array([a for a, _, _ in o])
    print(f"letter at -13 = {'R' if v else 'L'}: runs {len(o)}, reach 107 read {(le_ >= 106).mean():.3f}, success {(le_ == 114).mean():.4f}")
    bands = Counter(("22-29" if a < 30 else "30-99" if a < 100 else "100-105" if a < 106 else "106" if a == 106 else "107-113" if a < 114 else "114") for a in le_)
    print("   end length bands:", dict(sorted(bands.items())))
    f = [(a, p, D) for a, p, D in o if a < 106]
    print("   failures before step 107: failing read step (top)", Counter(a + 1 for a, _, _ in f).most_common(6))
    print("   ... previous visit of the failing cell, rel (top; None = fresh or outside window)", Counter(p for _, p, _ in f).most_common(8))
