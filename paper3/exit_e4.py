"""E4: the entrance-4 decoy (exploratory). From paper3/exit/<pop>_*.npz.
  python paper3/exit_e4.py > paper3/exit_e4.log   (from the repository root)
For entrance 4 (LRLLLLRRRRLRRLRRRRLLLLRLRRRRLR): where its first extended mine sits, the state of that cell at the rel-22
read (visited / never visited; colour; visits; first visit relative to the run's start; position relative to the birth
position), and what the run did (reached 114, final length).
"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from paper3.exit_rec import *
from explore_mines import main_words


def main():
    g, w = main_words()
    print("entrance 4:", "".join("R" if (g[4] >> (29 - i)) & 1 else "L" for i in range(30)), "| required letter at s=77:", "R" if w[4][77 - 22] else "L")
    for pop in ("s5", "k6s", "sparse"):
        z = [np.load(f) for f in sorted(glob.glob(f"paper3/exit/{pop}_*.npz"))]
        R = np.concatenate([q["rows"] for q in z]).astype(np.int64); O = np.concatenate([q["out"] for q in z]); c = lambda X, k: X[:, 1 + k]
        pre = R[c(R, C_TBIRTH) <= O[R[:, 0], 1]]; e4 = pre[c(pre, C_J) == 4]
        clean = (c(e4, C_FMS) >= 77) | (c(e4, C_FMS) < 0)
        m77 = c(e4, C_FMS) == 77; e = e4[m77]
        print(f"== {pop}: entrance-4 target runs {len(e4)}; no mine before s=77: {clean.sum()}; first mine at s=77: {m77.sum()} "
              f"(P = {m77.sum() / max(clean.sum(), 1):.3f})")
        for cls, nm in ((0, "visited"), (2, "never visited (white)"), (1, "untouched initial black")):
            k = c(e, C_FMCLS) == cls
            if not k.any(): print(f"   {nm}: 0"); continue
            x = e[k]; f = c(x, C_FMFIRST); f = f[f > -999999]
            print(f"   {nm}: {k.sum()} | reached 114 {(c(x, C_LEN114) == 114).sum()}, final length 165: {(c(x, C_FINAL) == 165).sum()}, "
                  f"captured {(c(x, C_FINAL) == LCAP).sum()} | colour {np.unique(c(x, C_FMCOL)).tolist()} | visits "
                  f"{dict(zip(*[a.tolist() for a in np.unique(c(x, C_FMCNT), return_counts=True)]))}"
                  + (f" | first visit rel. to run start pct10/50/90 {np.percentile(f, [10, 50, 90]).tolist()}" if f.size else ""))
        pos = c(e, C_FMDX) * 100 + c(e, C_FMDY)
        print("   cell position relative to the birth position (dx*100+dy):", dict(zip(*[a.tolist() for a in np.unique(pos, return_counts=True)])))
        r114 = e4[c(e4, C_LEN114) == 114]
        print(f"   entrance-4 runs reaching 114: {len(r114)}; with a mine at s=77 (decoy): {(c(r114, C_FMS) == 77).sum()}; captured {(c(r114, C_FINAL) == LCAP).sum()}")
    # all decoys: runs that reached 114 with a mine on the main path (Z_0 fails), any entrance
    print("== runs reaching 114 with a mine in 23..114 (decoys), by entrance and first-mine step")
    for pop in ("s5", "k6s", "sparse"):
        z = [np.load(f) for f in sorted(glob.glob(f"paper3/exit/{pop}_*.npz"))]
        R = np.concatenate([q["rows"] for q in z]).astype(np.int64); O = np.concatenate([q["out"] for q in z]); c = lambda X, k: X[:, 1 + k]
        pre = R[c(R, C_TBIRTH) <= O[R[:, 0], 1]]; d = pre[(c(pre, C_LEN114) == 114) & (c(pre, C_M0) > 0)]
        key = c(d, C_J) * 1000 + c(d, C_FMS); u, n = np.unique(key, return_counts=True)
        print(f"   {pop}: {len(d)} decoys; (entrance, s): " + ", ".join(f"({a // 1000},{a % 1000}):{b}" for a, b in sorted(zip(u, n), key=lambda t: -t[1])[:6])
              + f"; captured {(c(d, C_FINAL) == LCAP).sum()}")


if __name__ == "__main__":
    main()
