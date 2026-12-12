"""paper3 F3§1 follow-up checks (post hoc, after the first draft). Run from the repository root: python paper3/p3_checks.py
(a) code check on all of the F§24 runs: heads of p3_color_m1 (orbits 0..49,999) vs explore_closure_*.npz
(b) C and v sanity vs F§26: success of C / not C, share of C by A_birth bin
(c) does the board black share keep its success association under finer controls? (entrance x A bin cells, C runs only,
    with the 21x21 visited share); and the success slope on log A with and without the black share in those settings
(d) bridge to measurement 2: colour phi of checklist pairs with BOTH cells visited, by path lag, same pass
    (|difference of last-visit times| <= 200) vs different, from explore_closure_*.npz (point estimates)
"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from explore_mines import main_words

log = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

fs = sorted(glob.glob("paper3/p3_color_m1_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
Z = [np.load(f) for f in fs]
H = np.concatenate([z["head"] for z in Z]); R = np.concatenate([z["r1"] for z in Z]).astype(float)
cf = sorted(glob.glob("explore_closure_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
Q = [np.load(f) for f in cf]
qo = np.concatenate([z["orb"] for z in Q]); qh = np.concatenate([z["head"] for z in Q]); qr = np.concatenate([z["reads"] for z in Q])
k = qh[:, 3] == 1
B_ = np.c_[qo[k], qh[k][:, 0], qh[k][:, 1], qh[k][:, 2]]
A_ = H[H[:, 0] < 50000][:, [0, 1, 2, 3]]
p(f"(a) runs in orbits 0..49,999: new {len(A_)}, F§24 {len(B_)}, identical {len(A_) == len(B_) and bool((A_ == B_).all())}")

j = H[:, 1]; A = H[:, 2].astype(float); succ = (H[:, 3] == 114).astype(float); C = H[:, 4] == 1; v21 = H[:, 5] / 441
x = np.log(A); win = (A >= 1000) & (A < 6000)
n = R[:, :64].sum(1); f = R[:, 64:79].reshape(-1, 5, 3)[:, :, 2].sum(1) / n
p(f"(b) window: success C {succ[win & C].mean():.4f} (F§26 0.341), not C {succ[win & ~C].mean():.4f} (F§26 0.0004); "
  "C share by A_birth bin: " + ", ".join(f"{lo}-{hi} {C[(A >= lo) & (A < hi)].mean():.3f}"
                                         for lo, hi in ((1000, 1500), (1500, 2000), (2000, 3000), (3000, 6000))) +
  " (F§26 0.889, 0.867, 0.845, 0.814; F§26 used another seed)")

orb = H[:, 0]; NO = int(orb.max()) + 1
rng = np.random.default_rng(1); NB = 200
WB = rng.multinomial(NO, np.ones(NO) / NO, size=NB).astype(float)


def fe_ols(y, Xs, grp, sel, w):
    """OLS of y on columns Xs with fixed effects of grp, rows sel, weights w (per row); returns coefficients"""
    ww = w * sel; G = int(grp.max()) + 1
    def dm(v):
        s = np.bincount(grp, ww * v, G); c = np.bincount(grp, ww, G); return v - (s / np.maximum(c, 1e-12))[grp]
    X = np.stack([dm(v) for v in Xs], 1); yd = dm(y)
    M = (X * ww[:, None]).T @ X; b = (X * ww[:, None]).T @ yd
    return np.linalg.solve(M, b)


edges = np.array([1000, 1250, 1500, 1750, 2000, 2500, 3000, 4000, 6000])
abin = np.clip(np.searchsorted(edges, A, side="right") - 1, 0, len(edges) - 2)
cellJA = j * 16 + abin
settings = [
    ("FE entrance, window (as in the draft)", j, win, [f]),
    ("FE entrance x A bin (8 bins), window", cellJA, win, [f]),
    ("C runs only, FE entrance, window", j, win & C, [f]),
    ("C runs only, FE entrance x A bin, window", cellJA, win & C, [f]),
    ("FE entrance, window, with 21x21 share", j, win, [f, v21]),
    ("C runs only, FE entrance, window, with 21x21 share", j, win & C, [f, v21]),
]
p("\n(c) success on the board black share (coefficient per unit share) [95% orbit bootstrap]")
for nm, grp, sel, Xs in settings:
    fn = lambda w: fe_ols(succ, Xs, grp, sel, w[orb])[0]
    e = fn(np.ones(NO)); bs = np.array([fn(WB[b]) for b in range(NB)])
    p(f"  {nm}: {e:+.3f} [{np.quantile(bs, .025):+.3f},{np.quantile(bs, .975):+.3f}]  (runs {int(sel.sum())})")
p("    success on log A_birth: alone / with black share")
for nm, sel, extra in (("FE entrance, window", win, []), ("C runs only, FE entrance, window", win & C, []),
                       ("FE entrance, window, with 21x21 share", win, [v21])):
    fa = lambda w: fe_ols(succ, [x] + extra, j, sel, w[orb])[0]
    fb = lambda w: fe_ols(succ, [x, f] + extra, j, sel, w[orb])[0]
    ea, eb = fa(np.ones(NO)), fb(np.ones(NO))
    ba = np.array([fa(WB[b]) for b in range(NB)]); bb = np.array([fb(WB[b]) for b in range(NB)])
    p(f"  {nm}: {ea:+.4f} [{np.quantile(ba, .025):+.4f},{np.quantile(ba, .975):+.4f}] / "
      f"{eb:+.4f} [{np.quantile(bb, .025):+.4f},{np.quantile(bb, .975):+.4f}]")

# (d) bridge: checklist colour phi with both cells visited
qh, qr = qh[k], qr[k]; qj = qh[:, 0]
gcodes, gwords = main_words(); req = gwords[:, 1:]
ext = qr >= 0; mis = ext & ((qr & 1) == 1); vis = ext & (((qr >> 1) & 1) == 1); age = np.where(ext, qr >> 2, -1)
black = np.where(req[qj] == 1, mis, ~mis) & ext
p("\n(d) checklist colour phi, both cells external AND visited, mean over (entrance, s) with >= 200 pairs; "
  "same pass = |age difference| <= 200 (= difference of last-visit times)")
for d in range(1, 6):
    out = {}
    for cl in ("same", "diff", "all"):
        tot = 0.0; cnt = 0
        for e in range(int(qj.max()) + 1):
            m = qj == e
            a, b = black[m][:, :-d].astype(float), black[m][:, d:].astype(float)
            both = vis[m][:, :-d] & vis[m][:, d:]
            dt = np.abs(age[m][:, :-d] - age[m][:, d:])
            sel = both & (dt <= 200) if cl == "same" else (both & (dt > 200) if cl == "diff" else both)
            nn = sel.sum(0); ok = nn >= 200
            ma = (a * sel).sum(0) / np.maximum(nn, 1); mb = (b * sel).sum(0) / np.maximum(nn, 1)
            cov = (a * b * sel).sum(0) / np.maximum(nn, 1) - ma * mb
            sd = np.sqrt(ma * (1 - ma) * mb * (1 - mb)); g = ok & (sd > 1e-9)
            tot += (cov[g] / sd[g]).sum(); cnt += g.sum()
        out[cl] = (tot / max(cnt, 1), cnt)
    p(f"  lag {d}: " + "; ".join(f"{cl} {v[0]:+.3f} ({v[1]} cells)" for cl, v in out.items()))
open("paper3/p3_checks.log", "w", encoding="utf-8").write("\n".join(log) + "\n")
