"""paper3 measurement 3 (exploratory, DESIGN_color.md): two-point closures of P(no mine) on the main-path checklist.
Data: the F§24 records explore_closure_*.npz (s5 sample, seed 11, first 50,000 orbits), no new simulation.
Run from the repository root:  python paper3/p3_closure2.py
m_s = mine at main-path step s (23..114); internal reads count as m_s = 0. For entrance j and step s, the mine and the
cell colour are one-to-one (mine = letter read != required letter), so closures are computed on mines.
  M0       prod_{s ext} (1 - p_s)                                       (F§24, reproduced as the code check)
  Markov   P(m_{s1}=0) prod_i P(m_{s_{i+1}}=0 | m_{s_i}=0), s_1 < s_2 < ... the run's external reads in path order;
           conditionals per (j, s, s') over runs where both s and s' are external          (primary)
  KirkK    prod_s (1 - p_s) * prod_{s<s', s'-s<=K, both ext} P00(s,s') / ((1-p_s)(1-p_s'))   K = 1, 2, 3, 5
ratio = observed P(no mine) / mean predicted, per entrance and pooled (pooled as in F§24: all runs).
Also: phi correlation of mines and of colours (black = 1) at path lags 1..5, both external, mean over (j, s).
Orbit bootstrap: multinomial orbit weights, every marginal and pair table re-estimated, 200 replicates.
"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from explore_mines import main_words

fs = sorted(glob.glob("explore_closure_*.npz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
Z = [np.load(f) for f in fs]
orb = np.concatenate([z["orb"] for z in Z]); H = np.concatenate([z["head"] for z in Z]); RD = np.concatenate([z["reads"] for z in Z])
k = H[:, 3] == 1
orb, H, RD = orb[k], H[k], RD[k]
j = H[:, 0]; succ = H[:, 2] == 114
ext = RD >= 0; mis = ext & ((RD & 1) == 1)
nomine = ~mis.any(1)
NJ = int(j.max()) + 1; NS = RD.shape[1]
gcodes, gwords = main_words()
req = gwords[:, 1:]                       # required letter at steps 23..114 (1 = R = cell must be white)
print(f"chunks {len(fs)}, runs {len(H)}, orbits {len(np.unique(orb))}; exact: P(succ|no mine) {succ[nomine].mean():.5f}, "
      f"P(succ|mine) {succ[~nomine].mean():.6f}")
KS = [1, 2, 3, 5]
E = ext.astype(float); Z0 = (ext & ~mis).astype(float)        # external and no mine
idx = [np.where(j == e)[0] for e in range(NJ)]
# consecutive external pairs of each run (path order)
nxt = np.full(RD.shape, -1)
for s in range(NS - 2, -1, -1):
    nxt[:, s] = np.where(ext[:, s + 1], s + 1, nxt[:, s + 1])
first = np.where(ext.any(1), ext.argmax(1), -1)


def predictions(w):
    P = {key: np.ones(len(H)) for key in ["M0", "Markov"] + [f"Kirk{K}" for K in KS]}
    for e in range(NJ):
        r = idx[e]; ww = w[r][:, None]
        Ee, Ze = E[r], Z0[r]
        n1 = (ww * Ee).sum(0); z1 = (ww * Ze).sum(0)
        q = z1 / np.maximum(n1, 1e-12)                               # P(no mine | ext) at s
        n2 = (ww * Ee).T @ Ee; z2 = (ww * Ze).T @ Ze; b2 = (ww * Ze).T @ Ee
        q00 = z2 / np.maximum(n2, 1e-12)                             # P(both no mine | both ext)
        c = z2 / np.maximum(b2, 1e-12)                               # P(m_s'=0 | m_s=0, both ext)
        ex = ext[r]
        lq = np.where(ex, np.log(np.maximum(q, 1e-300))[None, :], 0.0)
        P["M0"][r] = np.exp(lq.sum(1))
        # Markov along the run's external reads
        f = first[r]; lm = np.zeros(len(r))
        has = f >= 0
        lm[has] = np.log(np.maximum(q[f[has]], 1e-300))
        nx = nxt[r]
        for s in range(NS):
            m = ex[:, s] & (nx[:, s] >= 0)
            if m.any():
                lm[m] += np.log(np.maximum(c[s, nx[m, s]], 1e-300))
        P["Markov"][r] = np.exp(lm)
        lr = np.log(np.maximum(q00, 1e-300)) - np.log(np.maximum(q, 1e-300))[:, None] - np.log(np.maximum(q, 1e-300))[None, :]
        for K in KS:
            lk = lq.sum(1).copy()
            for d in range(1, K + 1):
                both = ex[:, :-d] & ex[:, d:]
                lk += np.where(both, np.diagonal(lr, d)[None, :], 0.0).sum(1)
            P[f"Kirk{K}"][r] = np.exp(lk)
    return P


def summary(w):
    P = predictions(w); res = {}
    for e in list(range(NJ)) + ["pooled"]:
        m = (j == e) if e != "pooled" else np.ones(len(H), bool)
        ww = w[m]
        res[e] = [np.sum(ww * nomine[m]) / ww.sum()] + [np.sum(ww * P[key][m]) / ww.sum() for key in P]
    return list(P.keys()), res


def lagcorr(w):
    """mean over (j, s) of phi(mine_s, mine_{s+d}) and phi(black_s, black_{s+d}), both external, runs weighted by w"""
    out = np.zeros((2, 5)); cnt = np.zeros(5)
    for e in range(NJ):
        r = idx[e]; ww = w[r]
        X = mis[r].astype(float); ex = ext[r]
        black = np.where(req[e][None, :] == 1, X, 1.0 - X)        # R required: mine <=> black; L required: mine <=> white
        for d in range(1, 6):
            both = ex[:, :-d] & ex[:, d:]
            W = ww[:, None] * both; n = W.sum(0)
            ok = n > 200
            for t, V in enumerate((X, black)):
                a, b = V[:, :-d], V[:, d:]
                ma = (W * a).sum(0) / np.maximum(n, 1e-12); mb = (W * b).sum(0) / np.maximum(n, 1e-12)
                cov = (W * a * b).sum(0) / np.maximum(n, 1e-12) - ma * mb
                sd = np.sqrt(ma * (1 - ma) * mb * (1 - mb))
                g = ok & (sd > 1e-9)
                out[t, d - 1] += (cov[g] / sd[g]).sum()
                if t == 0: cnt[d - 1] += g.sum()
    return out / cnt[None, :]


ones = np.ones(len(H))
keys, est = summary(ones); lc = lagcorr(ones)
uo, oi = np.unique(orb, return_inverse=True)
rng = np.random.default_rng(1); B = 200; bs = []; bl = []
for _ in range(B):
    w = rng.multinomial(len(uo), np.ones(len(uo)) / len(uo))[oi].astype(float)
    bs.append(summary(w)[1]); bl.append(lagcorr(w))
bl = np.array(bl)
print("\nobserved P(no mine) and observed/predicted ratio [95% orbit bootstrap]")
print("entrance   runs  observed  " + "  ".join(f"{k:>20s}" for k in keys))
for e in list(range(NJ)) + ["pooled"]:
    m = (j == e) if e != "pooled" else np.ones(len(H), bool)
    row = f"{str(e):>8s} {int(m.sum()):6d}  {est[e][0]:.4f}  "
    for i in range(1, len(keys) + 1):
        rr = est[e][0] / est[e][i]; rb = np.array([b[e][0] / b[e][i] for b in bs])
        row += f"  {rr:7.2f} [{np.quantile(rb, .025):.2f},{np.quantile(rb, .975):.2f}]"
    print(row)
print("\nmean phi over (entrance, step), both external, by path lag d [95% bootstrap]")
for t, nm in enumerate(("mine", "black")):
    print(f"  {nm:5s} " + "  ".join(f"d={d + 1}: {lc[t, d]:+.3f} [{np.quantile(bl[:, t, d], .025):+.3f},{np.quantile(bl[:, t, d], .975):+.3f}]"
                                    for d in range(5)))
