"""Frontier recount, exploratory analysis of the s5 records (explore_frontier_raw_200000_*.npz). Not a verdict.
Quantities follow PREREG_frontier_draft.md: candidate classes C, F1 (success of C runs vs log A_birth, entrance FE),
F2 (share of merged intervals holding >= 1 C run vs log A_start), raw q(A_start), N_G, p_{G,1} vs p_{G,2+}.
"""
import glob
import numpy as np
from numba import njit

LOG = open("explore_frontier_analysis.log", "w", encoding="utf-8")
def log(s=""):
    print(s); LOG.write(s + "\n"); LOG.flush()

files = sorted(glob.glob("explore_frontier_raw_200000_*.npz"), key=lambda f: int(f.split("_")[-1].split(".")[0]))
P = [np.load(f) for f in files]
rows = np.concatenate([p["rows"] for p in P]).astype(np.int64)
cfg = np.concatenate([p["cfg"] for p in P]); Torb = np.concatenate([p["T"] for p in P])
ivt = np.concatenate([p["ivt"] for p in P]).astype(np.int64); iva = np.concatenate([p["iva"] for p in P]).astype(np.int64)
niv = np.concatenate([p["niv"] for p in P]); orb = np.concatenate([p["orb"] for p in P])
log(f"orbits {cfg.size}, target runs {len(rows)}, overflow {sum(int(p['overflow']) for p in P)}, edge {sum(int(p['edge']) for p in P)}, "
    f"iv_overflow {sum(int(p['iv_overflow']) for p in P)}, bbox identity failures {int((orb[:, 1] != orb[:, 2]).sum())}")
fam_all = np.load("family_n5.npy")

# ---- per-run arrays
oidx = np.searchsorted(cfg, rows[:, 0]) if np.all(np.diff(cfg) > 0) else None
pos = {c: i for i, c in enumerate(cfg)}
oi = np.array([pos[c] for c in rows[:, 0]])
R = rows[:, 1:]
ent = R[:, 0]; A = R[:, 1].astype(float); succ = (R[:, 2] == 114).astype(float)
ivb = R[:, 16]; dbb = R[:, 18]; kbox = R[:, 19]; kex = R[:, 20]; khole = R[:, 21]; tend = R[:, 22]; tbirth = R[:, 23]
nold = R[:, 24]; inw = (R[:, 5] > 0)
fam = fam_all[rows[:, 0]]
win = (A >= 1000) & (A < 6000)
log(f"target runs with A_birth in [1000,6000): {win.sum()}, success {succ[win].mean():.4f}")


def fe_diff(y, c, g, m):
    """within-group difference mean(y|c) - mean(y|~c), weighted by group size (groups with both)"""
    num = den = 0.0
    for e in np.unique(g[m]):
        s = m & (g == e); a = s & c; b = s & ~c
        if a.sum() and b.sum():
            w = s.sum(); num += w * (y[a].mean() - y[b].mean()); den += w
    return num / den if den else np.nan


def fe_slope(y, x, g, m, w=None):
    w = np.ones(len(y)) if w is None else w
    ww = w[m]; xx = x[m]; yy = y[m]; gg = np.unique(g[m], return_inverse=True)[1]; n = gg.max() + 1
    sw = np.maximum(np.bincount(gg, ww, n), 1e-300)
    dx = xx - (np.bincount(gg, ww * xx, n) / sw)[gg]; dy = yy - (np.bincount(gg, ww * yy, n) / sw)[gg]
    return float((ww * dx * dy).sum() / (ww * dx * dx).sum())


def boot(fn, famv, nb=200, seed=1):
    fu, fi = np.unique(famv, return_inverse=True); rng = np.random.default_rng(seed); out = []
    for _ in range(nb):
        cnt = np.bincount(rng.integers(0, fu.size, fu.size), minlength=fu.size)
        out.append(fn(cnt[fi].astype(float)))
    return np.percentile(out, [2.5, 97.5])


# ---- 1. separation by candidate classes (A in [1000, 6000))
log("\n== 1. separation of success by candidate fresh-ahead classes (A_birth in [1000,6000)) ==")
log(" distributions: " + ", ".join(f"{nm} pct(10,50,90)={np.percentile(v[win], [10, 50, 90]).tolist()}" for nm, v in
                                   (("dBB", dbb), ("kbox", kbox), ("kexit", kex), ("khole", khole), ("n_old", nold))))
cands = {}
for r in (1, 2, 3, 5): cands[f"kbox<={r}"] = kbox <= r
for r in (11, 12, 14): cands[f"kexit<={r}"] = kex <= r
for r in (1, 2, 4): cands[f"khole<={r}"] = khole <= r
for r in (0, 1, 3): cands[f"dBB<={r}"] = dbb <= r
cands["outward(cos<=0)"] = ~inw
for nm, c in cands.items():
    log(f"  {nm:16s}: share {c[win].mean():.3f}  succ in C {succ[win & c].mean():.4f}  not C {succ[win & ~c].mean():.4f}  "
        f"within-entrance diff {fe_diff(succ, c, ent, win):+.4f}")
log(" success by exact kbox (A in window): " + ", ".join(f"{k}:{succ[win & (kbox == k)].mean():.3f}({(win & (kbox == k)).sum()})" for k in range(1, 9)))
log(" success by exact khole: " + ", ".join(f"{k}:{succ[win & (khole == k)].mean():.3f}({(win & (khole == k)).sum()})" for k in range(1, 9)))

# ---- 2. F1 per candidate (slope of success on log A_birth within entrance, C runs, A in window)
log("\n== 2. F1: success slope on log A_birth (entrance FE, LPM), A in [1000,6000); family bootstrap 200 ==")
x = np.log(np.maximum(A, 1))
for nm in ("kbox<=1", "kbox<=2", "kexit<=11", "khole<=1", "dBB<=0", "outward(cos<=0)"):
    c = cands[nm]; m = win & c
    est = fe_slope(succ, x, ent, m); ci = boot(lambda w: fe_slope(succ, x, ent, m, w), fam)
    log(f"  {nm:16s}: n {m.sum()}  slope {est:+.4f}  [{ci[0]:+.4f}, {ci[1]:+.4f}]")
m = win; est = fe_slope(succ, x, ent, m); ci = boot(lambda w: fe_slope(succ, x, ent, m, w), fam)
log(f"  all target runs : n {m.sum()}  slope {est:+.4f}  [{ci[0]:+.4f}, {ci[1]:+.4f}]")


# ---- 3. intervals, merging, F2, raw q
@njit(cache=True)
def merge(niv, ivt, iva, ostart, ocount, ivb_s, tb_s, te_s, capb, Tarr, orb_area):
    # returns per original interval: group id (orbit-local first interval index of its group), plus per-group arrays
    M = niv.size; tot = 0
    for i in range(M): tot += min(niv[i], ivt.shape[1])
    g_orb = np.empty(tot, np.int64); g_k = np.empty(tot, np.int64); g_grp = np.empty(tot, np.int64)
    p = 0
    for i in range(M):
        n = min(niv[i], ivt.shape[1]); grp = np.arange(n)
        r0 = ostart[i]; r1 = r0 + ocount[i]
        for r in range(r0, r1):
            tb = tb_s[r]; te = te_s[r]
            if te < 0: te = 1 << 60
            for k in range(ivb_s[r] + 1, n):
                if ivt[i, k] > tb and ivt[i, k] <= te: grp[k] = grp[ivb_s[r]]
                elif ivt[i, k] > te: break
        for k in range(n):
            g_orb[p] = i; g_k[p] = k; g_grp[p] = grp[k]; p += 1
    return g_orb, g_k, g_grp


order = np.argsort(oi, kind="stable")
oi_s = oi[order]; ostart = np.searchsorted(oi_s, np.arange(cfg.size)); ocount = np.bincount(oi_s, minlength=cfg.size)
capb = orb[:, 0] + 1          # birth time of the capturing run
g_orb, g_k, g_grp = merge(niv, ivt, iva, ostart, ocount, ivb[order], tbirth[order], tend[order], capb, Torb, orb[:, 3])
log(f"\n== 3. intervals: {len(g_k)} raw intervals, {int((g_k == g_grp).sum())} merged groups ==")
# group table: start = first interval of group
gs = g_k == g_grp
G_orb = g_orb[gs]; G_k = g_k[gs]
G_t = ivt[G_orb, G_k]; G_A = iva[G_orb, G_k]
# end of a merged group = start of the next group in the same orbit (or orbit end)
nxt_t = np.empty_like(G_t); nxt_A = np.empty_like(G_A)
same_next = np.r_[G_orb[1:] == G_orb[:-1], False]
nxt_t[:-1] = G_t[1:]; nxt_A[:-1] = G_A[1:]
nxt_t[~same_next] = (Torb + 700)[G_orb[~same_next]]; nxt_A[~same_next] = orb[G_orb[~same_next], 3]
at_risk = G_t <= capb[G_orb]
cap_in = at_risk & (capb[G_orb] >= G_t) & (capb[G_orb] < nxt_t)
# map runs to groups
gid_key = {}
grp_index = -np.ones(len(g_k), np.int64); grp_index[gs] = np.arange(gs.sum())
# position of (orbit, k) in flat arrays
off = np.r_[0, np.cumsum(np.minimum(niv, ivt.shape[1]))[:-1]]
run_flat = off[oi] + ivb
run_grp = grp_index[off[g_orb[run_flat]] + g_grp[run_flat]]
gw = at_risk & (G_A >= 1000) & (G_A < 6000)
log(f" at-risk merged groups with A_start in [1000,6000): {gw.sum()}  (orbits {np.unique(G_orb[gw]).size})")
dA = (nxt_A - G_A)
log(" merged-group length in new cells (A_start window): pct(10,50,90,99) = " + str(np.percentile(dA[gw], [10, 50, 90, 99]).tolist()))
nG = np.bincount(run_grp, minlength=len(G_t))
bins = [1000, 1500, 2000, 3000, 6000]
Gx = np.log(np.maximum(G_A, 1)).astype(float); Gfam = fam_all[cfg[G_orb]]
log(" raw q(A_start) and N_G by A_start bin:")
for a, b in zip(bins[:-1], bins[1:]):
    s = at_risk & (G_A >= a) & (G_A < b)
    log(f"   [{a},{b}): groups {s.sum()}  q {cap_in[s].mean():.4f}  mean N_G {nG[s].mean():.3f}  P(N_G=0) {(nG[s] == 0).mean():.3f}  "
        f"median dA {np.median(dA[s]):.0f}")
log("\n== F2: share of merged groups holding >= 1 C run, slope on log A_start (LPM, no FE), family bootstrap 200 ==")
for nm in ("kbox<=1", "kbox<=2", "kexit<=11", "khole<=1", "dBB<=0", "outward(cos<=0)"):
    c = cands[nm]
    has = np.bincount(run_grp[c], minlength=len(G_t)) > 0
    y = has.astype(float)
    f = lambda w: fe_slope(y, Gx, np.zeros(len(y), np.int64), gw, w)
    est = f(np.ones(len(y))); ci = boot(f, Gfam)
    shares = [y[at_risk & (G_A >= a) & (G_A < b)].mean() for a, b in zip(bins[:-1], bins[1:])]
    log(f"  {nm:16s}: share by bin {np.round(shares, 4).tolist()}  slope {est:+.4f} [{ci[0]:+.4f}, {ci[1]:+.4f}]")
# unmerged sensitivity for kbox<=1
c = cands["kbox<=1"]
raw_has = np.zeros(len(g_k), bool); raw_has[run_flat[c]] = True
raw_A = iva[g_orb, g_k]; raw_t = ivt[g_orb, g_k]; raw_risk = raw_t <= capb[g_orb]
rw = raw_risk & (raw_A >= 1000) & (raw_A < 6000)
log(f"  (unmerged intervals, kbox<=1) share by bin: " + str([round(raw_has[raw_risk & (raw_A >= a) & (raw_A < b)].mean(), 4) for a, b in zip(bins[:-1], bins[1:])]))

# ---- 4. within-interval correlation
log("\n== 4. p_{G,1} vs p_{G,2+} (A_birth in window) ==")
first = np.zeros(len(rows), bool)
o2 = np.lexsort((tbirth, run_grp)); rg_s = run_grp[o2]
first[o2[np.r_[True, rg_s[1:] != rg_s[:-1]]]] = True
log(f"  raw: p1 {succ[win & first].mean():.4f} (n {(win & first).sum()})  p2+ {succ[win & ~first].mean():.4f} (n {(win & ~first).sum()})")
strata = ent * 100 + np.digitize(A, bins) * 10 + np.minimum(kbox, 9)
log(f"  matched on entrance x A bin x kbox: p1 - p2+ = {fe_diff(succ, first, strata, win):+.4f}")
# R1 / R2 predictions vs observed q, per A_start bin
log("  predicted q per A_start bin: obs | independent (p_G) | correlated (p1, p2+)")
for a, b in zip(bins[:-1], bins[1:]):
    s = at_risk & (G_A >= a) & (G_A < b)
    rs = win & (A >= a) & (A < b)
    pG = succ[rs].mean(); p1 = succ[rs & first].mean(); p2 = succ[rs & ~first].mean()
    n = nG[s]
    qi = np.mean(1 - (1 - pG) ** n); qc = np.mean(np.where(n > 0, 1 - (1 - p1) * (1 - p2) ** np.maximum(n - 1, 0), 0.0))
    log(f"   [{a},{b}): {cap_in[s].mean():.4f} | {qi:.4f} | {qc:.4f}")
log("  note: capture can happen through non-target runs; q counts any capture, predictions use target runs only")
