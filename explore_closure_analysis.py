"""Closure test (exploratory, s5 first 50,000 orbits; records of explore_closure_rec.py).
For G runs at length 21 (letter at rel 22 on the main path), success <=> no mine on the main-path checklist (F§23 addendum).
Compare the observed P(no mine) per entrance with predictions that treat the checklist cells as independent:
  M0  marginal per checklist position (j, s):            pred_r = prod_{s ext} (1 - p[j,s])
  M1  per position and the run's own cell class c       pred_r = prod (1 - p[j,s,c]),  c = fresh / age bins
      (keeps which cells of this run are visited and how old; only the colours given the class are independent)
  Lag closure L: cells with age <= L (and fresh cells) exact for this run, older ones independent per (j, s):
      pred_r = 1[no mine among young cells] * prod_{old} (1 - p[j,s,>L])
ratio = observed / predicted. ratio > 1: mines cluster (positively associated) more than independence allows.
Orbit bootstrap (multinomial orbit weights, marginals re-estimated in each replicate), 200 replicates.
"""
import glob, sys
import numpy as np

pre = sys.argv[1] if len(sys.argv) > 1 else "explore_closure"
fs = sorted(glob.glob(f"{pre}_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
Z = [np.load(f) for f in fs]
orb = np.concatenate([z["orb"] for z in Z]); H = np.concatenate([z["head"] for z in Z]); RD = np.concatenate([z["reads"] for z in Z])
print(f"chunks {len(fs)}, runs {len(H)}, overflow {sum(int(z['overflow']) for z in Z)}")
k = H[:, 3] == 1
print(f"letter at rel 22 off the main path: {int((~k).sum())} excluded")
orb, H, RD = orb[k], H[k], RD[k]
j = H[:, 0]; A = H[:, 1]; succ = H[:, 2] == 114
ext = RD >= 0; mis = ext & ((RD & 1) == 1); vis = ext & (((RD >> 1) & 1) == 1); age = np.where(ext, RD >> 2, -1)
nomine = ~mis.any(1)
print(f"runs {len(H)}; success {succ.mean():.4f}; exactness: P(succ|no mine) {succ[nomine].mean():.5f}, "
      f"P(succ|mine) {succ[~nomine].mean():.6f}")
NJ = int(j.max()) + 1; NS = RD.shape[1]
AB = [0, 1, 61, 301, 1001, 10**12]   # class: 0 fresh, 1: 9-60, 2: 61-300, 3: 301-1000, 4: >1000
cls = np.where(ext, np.where(vis, np.digitize(age, AB) - 1, 0), -1)
NC = 5


def marg(w, sel):
    """p[j, s] of a mine among external reads in sel, weighted by run weight w"""
    num = np.zeros((NJ, NS)); den = np.zeros((NJ, NS))
    W = w[:, None] * sel
    np.add.at(num, j, W * mis); np.add.at(den, j, W)
    return num / np.maximum(den, 1e-12)


def margc(w):
    num = np.zeros((NJ, NS, NC)); den = np.zeros((NJ, NS, NC))
    W = w[:, None] * ext
    jj = np.broadcast_to(j[:, None], RD.shape); ss = np.broadcast_to(np.arange(NS)[None, :], RD.shape)
    m = ext
    np.add.at(num, (jj[m], ss[m], cls[m]), (W * mis)[m]); np.add.at(den, (jj[m], ss[m], cls[m]), W[m])
    return num / np.maximum(den, 1e-12)


LAGS = [60, 300, 1000, 3000]
SS = np.arange(NS)[None, :]


def predictions(w):
    out = {}
    p0 = marg(w, ext)
    out["M0"] = np.prod(np.where(ext, 1 - p0[j][:, :] , 1.0), 1)
    pc = margc(w)
    pcr = pc[j[:, None], SS, np.maximum(cls, 0)]
    out["M1"] = np.prod(np.where(ext, 1 - pcr, 1.0), 1)
    for L in LAGS:
        old = ext & vis & (age > L)
        young = ext & ~old
        pL = marg(w, old)
        out[f"lag{L}"] = (~(mis & young).any(1)) * np.prod(np.where(old, 1 - pL[j], 1.0), 1)
    return out


def summary(w):
    P = predictions(w); res = {}
    for e in range(NJ):
        m = j == e; ww = w[m]
        o = np.sum(ww * nomine[m]) / ww.sum()
        res[e] = [o] + [np.sum(ww * P[key][m]) / ww.sum() for key in P]
    o = np.sum(w * nomine) / w.sum()
    res["pooled"] = [o] + [np.sum(w * P[key]) / w.sum() for key in P]
    return list(P.keys()), res


keys, est = summary(np.ones(len(H)))
uo, oi = np.unique(orb, return_inverse=True)
rng = np.random.default_rng(1); B = 200; bs = []
for _ in range(B):
    cnt = rng.multinomial(len(uo), np.ones(len(uo)) / len(uo))
    bs.append(summary(cnt[oi].astype(float))[1])
print("\nobserved P(no mine) and observed/predicted ratio, [95 % orbit bootstrap of the ratio]")
print("entrance  runs   n_ext  observed  " + "  ".join(f"{k:>18s}" for k in keys))
for e in list(range(NJ)) + ["pooled"]:
    m = (j == e) if e != "pooled" else np.ones(len(H), bool)
    ne = np.unique(ext[m].sum(1))
    row = f"{str(e):>8s} {int(m.sum()):6d}  {str(ne.tolist()) if len(ne) < 3 else '...':>6s}  {est[e][0]:.4f}  "
    for i in range(1, len(keys) + 1):
        r = est[e][0] / est[e][i]; rb = np.array([b[e][0] / b[e][i] for b in bs])
        row += f"  {r:6.2f} [{np.quantile(rb, .025):.2f},{np.quantile(rb, .975):.2f}]"
    print(row)

# where the closure error lives: pairwise association of mines between checklist positions, per entrance
print("\npairwise mine association per entrance (runs >= 3000): log odds ratio of mine at s and s' (both external),")
print("top pairs by contribution n_pair * (P11 - P1 P2); s are main-path steps")
for e in range(NJ):
    m = j == e
    if m.sum() < 3000: continue
    X = mis[m].astype(float); E = ext[m]
    cols = np.where(E.mean(0) > 0.99)[0]
    X = X[:, cols]; n = len(X)
    p = X.mean(0); P11 = X.T @ X / n
    cov = P11 - np.outer(p, p); np.fill_diagonal(cov, 0)
    iu = np.triu_indices(len(cols), 1)
    order = np.argsort(-np.abs(cov[iu]))[:4]
    tot_pos = cov[iu][cov[iu] > 0].sum(); tot_neg = cov[iu][cov[iu] < 0].sum()
    parts = []
    for o_ in order:
        a, b = iu[0][o_], iu[1][o_]
        n11 = P11[a, b] * n; n10 = (p[a] - P11[a, b]) * n; n01 = (p[b] - P11[a, b]) * n; n00 = n - n11 - n10 - n01
        lor = np.log((n11 + .5) * (n00 + .5) / ((n10 + .5) * (n01 + .5)))
        parts.append(f"({cols[a] + 23},{cols[b] + 23}) p={p[a]:.2f}/{p[b]:.2f} LOR {lor:+.1f}")
    print(f"  entrance {e:2d}: sum cov + {tot_pos:.3f} / {tot_neg:.3f};  " + "; ".join(parts))

# mine rate vs age class (pooled) and by explored cells
print("\nmine rate per external read by cell class (pooled):", end=" ")
for c, nm in enumerate(("fresh", "9-60", "61-300", "301-1000", ">1000")):
    s = cls == c
    print(f"{nm} {mis[s].mean():.3f} (n {int(s.sum())})", end="; ")
print()
