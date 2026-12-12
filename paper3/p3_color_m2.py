"""paper3 measurement 2 analysis (exploratory, DESIGN_color.md). Run from the repository root:
  python paper3/p3_color_m2.py            reads paper3/p3_color_m2_*.npz
Pooled colour correlation of debris pairs (cell, cell + Delta), Delta in the frame where the highway direction is (+1,+1),
split by same pass (last visits within W = 200 steps) or not.
  resid : sum ra rb / sqrt(sum ra^2 sum rb^2), r = black - pooled black share of the cell's last-visit age band (primary)
  raw   : Pearson correlation of black indicators
Overlap (run boards): per-board mean residual product for selected (Delta, class): FE slope on log A_birth, C - notC,
correlation with the 21x21 visited share, success slope. Orbit bootstrap, 200 replicates.
"""
import glob
import numpy as np

fs = sorted(glob.glob("paper3/p3_color_m2_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
Z = [np.load(f) for f in fs]
H = np.concatenate([z["head"] for z in Z]); R = np.concatenate([z["r2"] for z in Z]).astype(float)
CH = np.concatenate([z["ch"] for z in Z]); C2 = np.concatenate([z["c2"] for z in Z]).astype(float)
DL = ["(1,0)", "(0,1)", "(1,1)", "(1,-1)", "(2,0)", "(0,2)", "(2,2)", "(2,-2)"]
log = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

p(f"chunks {len(fs)}, orbits {len(CH)}, run boards {len(H)}, overflow {sum(int(z['overflow']) for z in Z)}, "
  f"violations {int(H[:, 10].sum() + CH[:, 3].sum())}, edge {int(CH[:, 7].sum())}")
flip = (CH[:, 5] * CH[:, 6]) < 0                       # capture boards: lab frame -> highway frame
C2a = C2.copy(); C2a[flip, 2], C2a[flip, 3] = C2[flip, 3], C2[flip, 2]; C2a[flip, 6], C2a[flip, 7] = C2[flip, 7], C2[flip, 6]
NO = len(CH); orbH = H[:, 0]
rng = np.random.default_rng(1); B = 200
WB = rng.multinomial(NO, np.ones(NO) / NO, size=B).astype(float)


def corr(S):
    n, sa, sb, sab, rr, ra2, rb2 = [S[..., i] for i in range(7)]
    ma, mb = sa / n, sb / n
    raw = (sab / n - ma * mb) / np.sqrt(ma * (1 - ma) * mb * (1 - mb))
    return rr / np.sqrt(ra2 * rb2), raw


def pooled(X, orb, w):
    return np.tensordot(w[orb], X, axes=(0, 0))


for nm, X, orb in (("run", R, orbH), ("capture", C2a, CH[:, 0])):
    S = pooled(X, orb, np.ones(NO)); res, raw = corr(S)
    bs = np.array([np.stack(corr(pooled(X, orb, WB[b]))) for b in range(B)])
    lo, hi = np.quantile(bs, .025, axis=0), np.quantile(bs, .975, axis=0)
    p(f"\n== {nm} boards ({len(X)}); pairs per board (mean): " + ", ".join(
        f"{DL[q]} {S[q, :, 0].sum() / len(X):.0f} (same {S[q, 0, 0] / S[q, :, 0].sum():.2f})" for q in range(8)))
    p(f"{'Delta':>7s}  {'resid same':>24s}  {'resid diff':>24s}  {'raw same':>24s}  {'raw diff':>24s}")
    for q in range(8):
        p(f"{DL[q]:>7s}  " + "  ".join(f"{M[q, c]:+.4f} [{L[q, c]:+.4f},{U[q, c]:+.4f}]"
                                       for M, L, U in ((res, lo[0], hi[0]), (raw, lo[1], hi[1])) for c in (0, 1)))

# overlap, run boards
j = H[:, 1]; A = H[:, 2].astype(float); succ = (H[:, 3] == 114).astype(float); C = H[:, 4].astype(float); v21 = H[:, 5] / 441
x = np.log(np.maximum(A, 1)); win = (A >= 1000) & (A < 6000); NJ = int(j.max()) + 1


def fe_slope(y, xx, sel, w):
    ww = w[orbH] * sel
    def dm(v):
        s = np.bincount(j, ww * v, NJ); c = np.bincount(j, ww, NJ); return v - (s / np.maximum(c, 1e-12))[j]
    xd, yd = dm(xx), dm(y)
    return np.sum(ww * xd * yd) / np.sum(ww * xd * xd)


def fe_slope2(y, x1, x2, sel, w):
    """coefficient of x1 in y ~ x1 + x2 + entrance fixed effects"""
    ww = w[orbH] * sel
    def dm(v):
        s = np.bincount(j, ww * v, NJ); c = np.bincount(j, ww, NJ); return v - (s / np.maximum(c, 1e-12))[j]
    a, b, yd = dm(x1), dm(x2), dm(y)
    M = np.array([[np.sum(ww * a * a), np.sum(ww * a * b)], [np.sum(ww * a * b), np.sum(ww * b * b)]])
    v = np.array([np.sum(ww * a * yd), np.sum(ww * b * yd)])
    return np.linalg.solve(M, v)[0]


def wcorr(a, b, sel, w):
    ww = w[orbH] * sel; ma = np.sum(ww * a) / ww.sum(); mb = np.sum(ww * b) / ww.sum()
    return np.sum(ww * (a - ma) * (b - mb)) / np.sqrt(np.sum(ww * (a - ma) ** 2) * np.sum(ww * (b - mb) ** 2))


p(f"\n== overlap (run boards; per-board mean residual product; window {int(win.sum())} runs)")
lab = ["slope on log A (FE, window)", "C - notC (FE, window)", "corr with 21x21 share", "success slope on it (FE)", "success slope given log A (FE)"]
for q, c in ((0, 0), (2, 0), (6, 0), (7, 0), (6, 1)):
    y = R[:, q, c, 4] / np.maximum(R[:, q, c, 0], 1)
    sel = win & (R[:, q, c, 0] > 0)
    y = y / y[sel].std()                     # in units of its standard deviation across boards
    def st(w):
        return np.array([fe_slope(y, x, sel, w), fe_slope(y, C, sel, w), wcorr(y, v21, sel, w), fe_slope(succ, y, sel, w),
                         fe_slope2(succ, y, x, sel, w)])
    e = st(np.ones(NO)); bs = np.array([st(WB[b]) for b in range(B)])
    lo, hi = np.quantile(bs, .025, axis=0), np.quantile(bs, .975, axis=0)
    p(f"{DL[q]} {'same' if c == 0 else 'diff'} (sd units): " + "; ".join(
        f"{l} {e[i]:+.4f} [{lo[i]:+.4f},{hi[i]:+.4f}]" for i, l in enumerate(lab)))
open("paper3/p3_color_m2_analysis.log", "w", encoding="utf-8").write("\n".join(log) + "\n")
