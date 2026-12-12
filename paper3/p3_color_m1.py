"""paper3 measurement 1 analysis (exploratory, DESIGN_color.md). Run from the repository root:
  python paper3/p3_color_m1.py            reads paper3/p3_color_m1_*.npz, writes paper3/p3_color_pb.json (stage-2 input)
Black share of the debris (visited cells outside the 5x5 box) = share of odd visit counts; zero-truncated Poisson
control: solve lam / (1 - e^-lam) = mu, predict (1 - e^{-2 lam}) / (2 (1 - e^{-lam})).
Overlap with existing quantities (run boards): entrance fixed-effect slopes on log A_birth (window [1000, 6000) and all),
difference C vs not C, correlation with the 21x21 visited share, and with success. Orbit bootstrap, 200 replicates.
"""
import glob, json
import numpy as np
from scipy.optimize import brentq

fs = sorted(glob.glob("paper3/p3_color_m1_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
Z = [np.load(f) for f in fs]
H = np.concatenate([z["head"] for z in Z]); R = np.concatenate([z["r1"] for z in Z]).astype(np.int64)
CH = np.concatenate([z["ch"] for z in Z]); C1 = np.concatenate([z["c1"] for z in Z]).astype(np.int64)
log = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

p(f"chunks {len(fs)}, orbits {len(CH)}, run boards {len(H)}, overflow {sum(int(z['overflow']) for z in Z)}, "
  f"edge {int(CH[:, 7].sum())}")
p(f"validity: colour == initial XOR parity violations: run boards {int(H[:, 10].sum())}, capture boards {int(CH[:, 3].sum())}")
disp = np.abs(CH[:, 5:7]); p(f"capture highway displacement over 104 steps = (+-2,+-2): {int(((disp == 2).all(1)).sum())} / {len(CH)}")
p(f"unvisited black box cells: run boards mean {H[:, 11].mean():.2f}, capture boards mean {CH[:, 4].mean():.2f}")
K = np.arange(1, 65)


def unpack(X):
    nk = X[:, :64]; fb = X[:, 64:79].reshape(-1, 5, 3); lb = X[:, 79:89].reshape(-1, 5, 2)
    n = nk.sum(1); odd = nk[:, 0::2].sum(1); black = fb[:, :, 2].sum(1); sk = fb[:, :, 1].sum(1)
    return nk, fb, lb, n, odd, black, sk


def ztp(mu):
    mu = np.atleast_1d(mu).astype(float); out = np.full(mu.shape, np.nan)
    for i, m in enumerate(mu):
        if m <= 1 + 1e-9: out[i] = 1.0; continue
        lam = brentq(lambda l: l / (1 - np.exp(-l)) - m, 1e-9, m + 50)
        out[i] = (1 - np.exp(-2 * lam)) / (2 * (1 - np.exp(-lam)))
    return out


orbH = H[:, 0]; NO = len(CH)
rng = np.random.default_rng(1); B = 200
WB = rng.multinomial(NO, np.ones(NO) / NO, size=B).astype(float)          # orbit weights, shared by all statistics


def ci(fn, wr_of):
    est = fn(np.ones(NO)); bs = np.array([fn(WB[b]) for b in range(B)])
    return est, np.quantile(bs, .025, axis=0), np.quantile(bs, .975, axis=0)


pb = {}
for nm, X, orb in (("run", R, orbH), ("capture", C1, CH[:, 0])):
    nk, fb, lb, n, odd, black, sk = unpack(X)
    p(f"\n== {nm} boards: {len(X)}")
    cap = nk[:, 63]; okb = (odd == black) | ((black - odd >= 0) & (black - odd <= cap))
    p(f"identity black == odd visit count (outside the box): exact in {int((odd == black).sum())} / {len(X)} boards; "
      f"the rest differ only within the k >= 64 bin: {int(okb.sum())} / {len(X)} consistent "
      f"(per-cell check above: 0 violations)")
    mu = sk / n
    p(f"debris cells per board: median {np.median(n):.0f}; mean visits per cell mu: median {np.median(mu):.2f}, "
      f"10-90% {np.quantile(mu, .1):.2f}-{np.quantile(mu, .9):.2f}")
    pred = ztp(mu); f = black / n
    def stat(w):
        ww = w[orb]
        return np.array([np.sum(ww * black) / np.sum(ww * n), np.sum(ww * f) / ww.sum(), np.sum(ww * pred) / ww.sum(),
                         np.sum(ww * (f - pred)) / ww.sum()])
    e, lo, hi = ci(stat, None)
    p("pooled black share {:.4f} [{:.4f},{:.4f}]; mean per-board share {:.4f} [{:.4f},{:.4f}]; "
      "ZTP prediction from the board's mu {:.4f}; observed - predicted {:+.4f} [{:+.4f},{:+.4f}]".format(
          e[0], lo[0], hi[0], e[1], lo[1], hi[1], e[2], e[3], lo[3], hi[3]))
    tot = nk.sum(0); p("n_k share k=1..10: " + " ".join(f"{t / tot.sum():.3f}" for t in tot[:10]) +
                       f"; k>=64 {tot[63] / tot.sum():.4f}")
    # pooled visit-count distribution vs zero-truncated Poisson with the pooled mean
    mup = (K[:63] * tot[:63]).sum() / tot[:63].sum()
    p(f"pooled odd share by k: k=1 is all odd; P(k odd) pooled {tot[0::2].sum() / tot.sum():.4f}")
    p("by first-visit age band [0,100) [100,300) [300,1000) [1000,3000) [3000,inf):")
    for b in range(5):
        nb = fb[:, b, 0]; m = nb > 0
        def sb(w, b=b):
            ww = w[orb]
            N = np.sum(ww * fb[:, b, 0]); return np.array([np.sum(ww * fb[:, b, 2]) / N, np.sum(ww * fb[:, b, 1]) / N])
        e, lo, hi = ci(sb, None)
        # ZTP per board with the band's mean, weighted by the band's cells
        mub = np.where(m, fb[:, b, 1] / np.maximum(nb, 1), np.nan); pr = ztp(np.nan_to_num(mub, nan=1.0))
        prb = np.sum(nb * pr) / nb.sum()
        p(f"  band {b}: cells {int(nb.sum()):>11d} ({nb.sum() / n.sum():.3f}); black {e[0]:.4f} [{lo[0]:.4f},{hi[0]:.4f}]; "
          f"mean visits {e[1]:.2f}; ZTP {prb:.4f}; obs - ZTP {e[0] - prb:+.4f}")
    pbv = []
    p("by last-visit age band (stage-2 marginals):")
    for b in range(5):
        N = lb[:, b, 0].sum(); pbv.append(float(lb[:, b, 1].sum() / N))
        p(f"  band {b}: cells {int(N):>11d}; black {pbv[-1]:.4f}")
    pb[nm] = pbv
    if nm == "run":
        Rn, Rf, Rmu, Rpred = n, f, mu, pred
json.dump(pb, open("paper3/p3_color_pb.json", "w"), indent=1)

# overlap with existing quantities, run boards
j = H[:, 1]; A = H[:, 2].astype(float); succ = (H[:, 3] == 114).astype(float); C = H[:, 4].astype(float); v21 = H[:, 5] / 441
x = np.log(np.maximum(A, 1)); win = (A >= 1000) & (A < 6000)
NJ = int(j.max()) + 1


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


p(f"\n== overlap (run boards; window A_birth in [1000,6000): {int(win.sum())} runs)")
allr = np.ones(len(H), bool)
for nm, y in (("black share", Rf), ("mean visits mu", Rmu), ("black - ZTP", Rf - Rpred)):
    def st(w, y=y):
        ww = w[orbH]
        return np.array([fe_slope(y, x, win, w), fe_slope(y, x, allr, w), fe_slope(y, C, win, w),
                         wcorr(y, v21, win, w), fe_slope(succ, y, win, w),
                         fe_slope2(succ, y, x, win, w)])
    e, lo, hi = ci(st, None)
    lab = ["slope on log A (FE, window)", "slope on log A (FE, all)", "C - notC (FE, window)", "corr with 21x21 share (window)",
           "success slope on it (FE, window)",
           "success slope on it given log A (FE, window)"]
    p(f"{nm}: " + "; ".join(f"{l} {e[i]:+.4f} [{lo[i]:+.4f},{hi[i]:+.4f}]" for i, l in enumerate(lab)))
open("paper3/p3_color_m1_analysis.log", "w", encoding="utf-8").write("\n".join(log) + "\n")

# post hoc (added after seeing the overlap table): does the board's black share absorb the success drift with log A?
def st2(w):
    return np.array([fe_slope(succ, x, win, w), fe_slope2(succ, x, Rf, win, w), fe_slope2(succ, x, Rf - Rpred, win, w),
                     fe_slope2(succ, x, Rmu, win, w)])
e = st2(np.ones(NO)); bs = np.array([st2(WB[b]) for b in range(B)])
lo, hi = np.quantile(bs, .025, axis=0), np.quantile(bs, .975, axis=0)
p("\n== post hoc: success slope on log A_birth (FE, window), alone and with a board quantity as a second regressor")
for i, l in enumerate(["alone", "with black share", "with black - ZTP", "with mean visits mu"]):
    p(f"  {l}: {e[i]:+.4f} [{lo[i]:+.4f},{hi[i]:+.4f}]")
p(f"  sd of the black share within entrance (window): {np.std(Rf[win] - (np.bincount(j[win], Rf[win], NJ) / np.maximum(np.bincount(j[win], minlength=NJ), 1))[j[win]]):.4f}")
open("paper3/p3_color_m1_analysis.log", "w", encoding="utf-8").write("\n".join(log) + "\n")
