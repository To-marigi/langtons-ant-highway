"""Follow-up checks (exploratory, s5) after review:
(a) 1-3: within-orbit slope of #mines / nRo / P(>=1 mine) on G runs with gap = A_cap - A_birth >= 1000 (A_cap = A of the
    orbit's run that reached 114), as in F§14.  (b) 3-3/3-4: entrance-FE log-A slope of success separately for cos<=0 and
    cos>0, and P(cos>0) by A bin.  Orbit bootstrap (300)."""
import numpy as np
rng = np.random.default_rng(5)
def fe(y, x, g, oi, w):
    ww = w[oi]; G = g.max() + 1; sw = np.maximum(np.bincount(g, ww, G), 1e-12)
    dx = x - (np.bincount(g, ww * x, G) / sw)[g]; dy = y - (np.bincount(g, ww * y, G) / sw)[g]
    return (ww * dx * dy).sum() / (ww * dx * dx).sum()
def rep(lab, y, x, g, oi, NO):
    e = fe(y, x, g, oi, np.ones(NO)); WB = [rng.multinomial(NO, np.ones(NO) / NO).astype(float) for _ in range(300)]
    bs = np.array([fe(y, x, g, oi, w) for w in WB])
    print(f"  {lab:55s} n {len(y):7d}: {e:+.4f} [{np.quantile(bs,.025):+.4f},{np.quantile(bs,.975):+.4f}]")
# (a)
z = np.load("explore_mines_200000.npz"); RR = z["runs"]; N = RR.shape[0]
orb = np.repeat(np.arange(N), RR.shape[1]); R = RR.reshape(-1, 24); k = R[:, 0] >= 0; R = R[k]; orb = orb[k]
acap = np.full(N, -1); s = R[:, 2] == 114; acap[orb[s]] = R[s, 1]
k = (R[:, 23] == 1) & (acap[orb] >= 0) & (R[:, 2] != 114); R = R[k]; orb = orb[k]
gap = acap[orb] - R[:, 1]; m = (gap >= 1000) & (R[:, 1] >= 1000) & (R[:, 1] < 6000)
R = R[m]; orb = orb[m]; uo, oi = np.unique(orb, return_inverse=True); x = np.log(R[:, 1].astype(float))
cell = np.unique(oi * 64 + R[:, 0], return_inverse=True)[1]
print("(a) failed G runs, gap >= 1000, A in [1000,6000)")
for lab, y in (("#mines", R[:, 5]), ("P(>=2 mines)", R[:, 5] >= 2), ("# white-needed old-debris cells ahead (nRo)", R[:, 18])):
    y = y.astype(float)
    rep(lab + " | within orbit", y, x, oi, oi, uo.size); rep(lab + " | within orbit x entrance", y, x, cell, oi, uo.size)
    rep(lab + " | entrance FE (pooled)", y, x, R[:, 0], oi, uo.size)
# (b)
z = np.load("explore_hyp_geom_200000.npz"); RR = z["runs"]; N = RR.shape[0]
orb = np.repeat(np.arange(N), RR.shape[1]); R = RR.reshape(-1, 12); k = (R[:, 0] >= 0) & (R[:, 1] >= 1000) & (R[:, 1] < 6000)
R = R[k]; orb = orb[k]; succ = (R[:, 2] == 114).astype(float); cos = R[:, 5]; x = np.log(R[:, 1].astype(float))
print("(b) entrance-FE log-A slope of success, split by the inward cosine")
for lab, mm in (("cos <= 0 (outward)", cos <= 0), ("cos > 0 (inward)", cos > 0), ("all", np.ones(len(R), bool))):
    uo, oi = np.unique(orb[mm], return_inverse=True)
    rep(lab, succ[mm], x[mm], R[mm, 0], oi, uo.size)
b = np.digitize(R[:, 1], [1000, 1500, 2000, 3000, 6000]) - 1
print("  P(cos>0) by bin:", [round(float((cos[b == q] > 0).mean()), 4) for q in range(4)])
print("  success | cos<=0 by bin:", [round(float(succ[(b == q) & (cos <= 0)].mean()), 4) for q in range(4)])
print("  success | cos>0 by bin:", [round(float(succ[(b == q) & (cos > 0)].mean()), 4) for q in range(4)])
for lo, hi in ((-1001, -500), (-500, 0), (0, 500), (500, 1001)):
    mm = (cos >= lo) & (cos < hi); uo, oi = np.unique(orb[mm], return_inverse=True)
    rep(f"cos in [{lo/1000:.1f},{hi/1000:.1f}) share {mm.mean():.3f} succ {succ[mm].mean():.3f}", succ[mm], x[mm], R[mm, 0], oi, uo.size)
# 2-2 exact count
n13 = nall = 0
for i in range(100):
    z = np.load(f"echo_confirm_raw_run_{i}.npz"); Rr = z["runs"]; run = z["f_run"]; sr = z["f_s_r"]; end = Rr[run, 4]
    bf = (Rr[run, 2] == 1) & (end >= 100) & (end <= 112); lay = (sr >= 22) & (sr <= end + 1)
    m = bf & lay & (z["f_tau"] == 0); nall += m.sum(); n13 += (m & (z["f_delta"] == 13)).sum()
print(f"2-2: B-fail R-layer rescues {nall}, of which Delta=13: {n13} ({n13/nall:.3f})")
