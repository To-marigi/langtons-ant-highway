"""Exit-stage survival (exploratory): cause-specific hazards of 114-reaching target runs by length, from
paper3/explore_break_4242_*.npz, plus the entrance-4 late break and the 5x5 comparison (s5 records, read only).
  python paper3/explore_break_survival.py > paper3/explore_break_survival.log   (from the repository root)
"""
import glob, sys
import numpy as np
sys.path.insert(0, ".")
from explore_mines import main_words
MAIN = "."
R = np.concatenate([np.load(f)["rows"] for f in sorted(glob.glob("paper3/explore_break_4242_*.npz"))]).astype(np.int64)
r = R[R[:, 3] == 114]; cap = r[:, 9] == 2000
L = np.where(cap, 2000, r[:, 10] - r[:, 8]); cause = np.where(cap, -1, r[:, 11]); A = r[:, 2]
edges = [114, 218, 322, 426, 530, 738, 1050, 1466, 2000]


def table(m, label):
    print(label); print(" length       at_risk  haz_black  haz_debris  surv"); S = 1.0
    for a, b in zip(edges[:-1], edges[1:]):
        risk = m & (L >= a); n = risk.sum()
        if n == 0: break
        hb = (risk & (L < b) & (cause == 1)).sum() / n; hd = (risk & (L < b) & (cause == 0)).sum() / n; S *= 1 - hb - hd
        print(f" [{a:4d},{b:4d})  {n:7d}   {hb:.3f}      {hd:.3f}     {S:.3f}")


print(f"reached 114: {len(r)}, captured {cap.sum()} (length censored at 2000)")
table(np.ones(len(r), bool), "all")
for a, b in ((0, 8000), (8000, 32000), (32000, 10 ** 9)): table((A >= a) & (A < b), f"A_birth [{a},{b})")
db = cause == 0; d = np.maximum(np.abs(r[:, 15]), np.abs(r[:, 16]))
print("old-debris breaks: length pct 10/50/90", np.percentile(L[db], [10, 50, 90]).tolist(), "share < 218", round(float((L[db] < 218).mean()), 3),
      "< 322", round(float((L[db] < 322).mean()), 3), "| displacement pct", np.percentile(d[db], [10, 50, 90]).tolist())
print("initial-black breaks: length pct", np.percentile(L[cause == 1], [10, 50, 90]).tolist(), "displacement pct", np.percentile(d[cause == 1], [10, 50, 90]).tolist())
u, c = np.unique(L[db], return_counts=True); o = np.argsort(-c)[:6]
print("most common old-debris break lengths:", [(int(u[i]), int(c[i])) for i in o])
g, w = main_words()
print("per entrance (sparse 401): reached 114 / captured / old-debris break / old-debris break at length 165")
for e in range(15):
    m = r[:, 1] == e; word = "".join("R" if (g[e] >> (29 - i)) & 1 else "L" for i in range(30))
    print(f" {e:2d} {word} {m.sum():6d} {(m & cap).sum():5d} {(m & db).sum():5d} {(m & db & (L == 165)).sum():5d}")
m4 = (r[:, 1] == 4) & db & (L == 165)
print("entrance 4 at 165: displacement", np.percentile(d[m4], [10, 50, 90]).tolist(), "age since last read", np.percentile(r[m4, 13], [10, 50, 90]).tolist(),
      "age since first visit", np.percentile(r[m4, 12], [10, 50, 90]).tolist())
F = np.concatenate([np.load(f)["rows"] for f in glob.glob(f"{MAIN}/explore_frontier_raw_200000_*.npz")]).astype(np.int64)
f = F[F[:, 3] == 114]; bk = f[:, 16] == 1
print(f"5x5 s5 (explore_frontier): reached 114 {len(f)}, broke after 114 {bk.sum()}; entrance 4: {(bk & (f[:, 1] == 4)).sum()} of {(f[:, 1] == 4).sum()}")
