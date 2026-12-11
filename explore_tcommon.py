"""v2 Part 2, exploratory on the 5x5 census (VERIFY_v2_spec.md). Post-hoc: some residues were seen before the rules were fixed."""
import json
import numpy as np
from tcommon_lib import residues, gaps

LOG = open("explore_tcommon.log", "w", encoding="utf-8")
def log(s=""):
    print(s); LOG.write(s + "\n"); LOG.flush()

T = np.load("release/large/trans_n5.npy").astype(np.int64)
S = np.load("release/large/status_n5.npy"); Q = (S >> 4) & 3
F = np.load("family_n5.npy")
N = T.size

log("== 1. basic ==")
qs = np.percentile(T, [25, 50, 75])
log(f"n={N} min={T.min()} max={T.max()} mean={T.mean():.3f} median={qs[1]:.0f} Q1={qs[0]:.0f} Q3={qs[2]:.0f} T[blank]={T[0]}")
h, e = np.histogram(np.log10(T), bins=np.arange(1.5, 5.6, 0.25))
log("log10 T histogram (0.25): " + ", ".join(f"[{a:.2f}):{b}" for a, b in zip(e[:-1], h)))

log("\n== 2(i). structural layer: T mod 4 (= onset cell parity class) x drift quadrant ==")
for q in range(4):
    sel = Q == q; c4 = np.bincount(T[sel] % 4, minlength=4); c8 = np.bincount(T[sel] % 8, minlength=8)
    split = [c8[r] / (c8[r] + c8[r + 4]) for r in range(4)]
    log(f" quadrant {q}: n={sel.sum()} mod4 share={np.round(c4 / sel.sum(), 4).tolist()}  mod8 split P(r | r or r+4)={np.round(split, 4).tolist()}")

log("\n== 2(ii). judgement layer, rules of the spec applied to 5x5 (post hoc) ==")
residues(T, log)
log("\n-- family-thinned (one per orbit family) --")
_, idx = np.unique(F, return_index=True)
residues(T[idx], lambda s: log(s) if "judgement" in s else None)

log("\n== 3. gaps (5x5) ==")
gaps(T, log)

log("\n== 5a. number-theoretic form ==")
M = int(T.max()) + 10
sieve = np.ones(M, bool); sieve[:2] = False
for p in range(2, int(M ** 0.5) + 1):
    if sieve[p]: sieve[p * p::p] = False
obs = sieve[T].mean(); exp = np.where(T % 2 == 1, 2 / np.log(T), 0).mean()
log(f" prime fraction: observed {obs:.5f}, expected from density (odd T: 2/ln T) {exp:.5f}, ratio {obs / exp:.4f}")
for dlt in (-4, -2, 2, 4):
    Tc = T + dlt; ok = Tc >= 2
    oc = sieve[Tc[ok]].mean(); ec = np.where(Tc[ok] % 2 == 1, 2 / np.log(Tc[ok]), 0).mean()
    log(f"   control T{dlt:+d}: ratio {oc / ec:.4f}")
dcount = np.zeros(M, np.int32)
for d in range(1, M): dcount[d::d] += 1
log(f" divisor count mean d(T) = {dcount[T].mean():.4f}; controls " + ", ".join(f"T{d:+d}: {dcount[T + d].mean():.4f}" for d in (-4, -2, 2, 4) if (T + d).min() > 0))
g = np.gcd(T, 104); ug, cg = np.unique(g, return_counts=True)
log(" gcd(T,104) distribution: " + ", ".join(f"{a}:{b / N:.4f}" for a, b in zip(ug, cg)))
log(" r = T mod 104 vs q = T // 104 (by quartile of T): mod-4 share and X(13)")
from tcommon_lib import X
edges = np.percentile(T, [0, 25, 50, 75, 100])
for i in range(4):
    sel = (T >= edges[i]) & (T <= edges[i + 1]) if i == 3 else (T >= edges[i]) & (T < edges[i + 1])
    c4 = np.bincount(T[sel] % 4, minlength=4) / sel.sum()
    log(f"   T in [{edges[i]:.0f},{edges[i + 1]:.0f}]: n={sel.sum()} mod4={np.round(c4, 4).tolist()} X(13)={X(T[sel], 13)[0]:.1f} X(11)={X(T[sel], 11)[0]:.1f} X(17)={X(T[sel], 17)[0]:.1f}")

log("\n== 5b. tail law ==")
Ts = np.sort(T); surv = 1 - np.arange(N) / N
for lo, hi in ((2e4, 1e5), (3e4, 2e5)):
    sel = (Ts >= lo) & (Ts <= hi)
    x = Ts[sel]; y = np.log(surv[sel])
    b1, a1 = np.polyfit(x, y, 1); r1 = 1 - ((y - (a1 + b1 * x)) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    lx = np.log(x); b2, a2 = np.polyfit(lx, y, 1); r2 = 1 - ((y - (a2 + b2 * lx)) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    log(f" T in [{lo:.0f},{hi:.0f}] (n={sel.sum()}): exponential ln S = a + bT: b={b1:.3e} (scale {-1 / b1:.0f}) R2={r1:.5f};  power ln S = a + c ln T: c={b2:.3f} R2={r2:.5f}")
for t in (1e4, 3e4, 1e5, 2e5):
    log(f"   S({t:.0f}) = {(T > t).mean():.3e}")

log("\n== 5c. A at capture vs T (s5 sample, attempts_200000.npz, info[:,2] = explored area at T) ==")
z = np.load("attempts_200000.npz"); Ta = z["T"]; A = z["info"][:, 2]
ok = (A > 0) & (Ta > 0)
lx, ly = np.log(Ta[ok]), np.log(A[ok]); b, a = np.polyfit(lx, ly, 1); res = ly - (a + b * lx)
log(f" n={ok.sum()} ln A_T = {a:.3f} + {b:.4f} ln T; residual SD {res.std():.3f}; R2 {1 - res.var() / ly.var():.4f}  (A_T = {np.exp(a):.3f} T^{b:.3f})")
for lo, hi in ((0, 2000), (2000, 8000), (8000, 10 ** 7)):
    s = (Ta[ok] >= lo) & (Ta[ok] < hi)
    if s.sum() > 100:
        bb, aa = np.polyfit(lx[s], ly[s], 1); log(f"   T in [{lo},{hi}): slope {bb:.4f}, residual SD {(ly[s] - aa - bb * lx[s]).std():.3f}, n={s.sum()}")
log("   (the 0.734 of FINDINGS_2 s1 is the exponent of the mean area of surviving orbits, not this relation)")

log("\n== 5d. configuration features vs log T (Spearman, 5x5) ==")
from scipy.stats import spearmanr
cfg = np.arange(N, dtype=np.int64)
xs = np.array([(i % 5) - 2 for i in range(25)]); ys = np.array([(i // 5) - 2 for i in range(25)])
k = np.zeros(N, np.float32); sx = np.zeros(N, np.float32); sy = np.zeros(N, np.float32)
sxx = np.zeros(N, np.float32); syy = np.zeros(N, np.float32)
mnx = np.full(N, 9, np.int8); mxx = np.full(N, -9, np.int8); mny = np.full(N, 9, np.int8); mxy = np.full(N, -9, np.int8)
mir = np.zeros(N, np.int64); flip = np.zeros(N, np.int64)
for i in range(25):
    b_ = ((cfg >> i) & 1).astype(bool)
    k += b_; sx += b_ * xs[i]; sy += b_ * ys[i]; sxx += b_ * xs[i] ** 2; syy += b_ * ys[i] ** 2
    mnx = np.where(b_ & (xs[i] < mnx), xs[i], mnx); mxx = np.where(b_ & (xs[i] > mxx), xs[i], mxx)
    mny = np.where(b_ & (ys[i] < mny), ys[i], mny); mxy = np.where(b_ & (ys[i] > mxy), ys[i], mxy)
    j_m = (ys[i] + 2) * 5 + (-xs[i] + 2); j_f = (-ys[i] + 2) * 5 + (xs[i] + 2)
    mir |= b_.astype(np.int64) << j_m; flip |= b_.astype(np.int64) << j_f
kk = np.maximum(k, 1)
cx, cy = sx / kk, sy / kk
spread = np.sqrt(np.maximum(sxx / kk - cx ** 2 + syy / kk - cy ** 2, 0))
bbox = np.where(k > 0, (mxx - mnx + 1).astype(np.int32) * (mxy - mny + 1), 0)
feats = dict(k=k, centroid_dist=np.hypot(cx, cy), spread=spread, bbox_area=bbox, centroid_y=cy, centroid_x=cx)
lt = np.log(T)
sub = np.random.default_rng(1).choice(N, 2_000_000, replace=False)
for nm, f in feats.items():
    log(f"   {nm:14s} rho = {spearmanr(f[sub], lt[sub])[0]:+.4f}")
sym_lr = mir == cfg; sym_ud = flip == cfg
log(f"   left-right mirror-symmetric configs: n={sym_lr.sum()} mean log T {lt[sym_lr].mean():.4f} vs all {lt.mean():.4f}")
log(f"   up-down mirror-symmetric configs:    n={sym_ud.sum()} mean log T {lt[sym_ud].mean():.4f}")
log("   mean T by k: " + ", ".join(f"{int(v)}:{T[k == v].mean():.0f}" for v in range(26)))
top = np.argsort(T)[-10:][::-1]
log("   10 longest 5x5 configs (T, k, centroid, bbox): " + "; ".join(f"{T[c]},{int(k[c])},({cx[c]:+.2f},{cy[c]:+.2f}),{bbox[c]}" for c in top))
log("   11x11 per-k longest configurations (cells as (x,y), ant at origin):")
for kk_ in range(1, 7):
    s = json.load(open(f"release/sparse_m11_k{kk_}.json"))
    pts = [((c % 11) - 5, (c // 11) - 5) for c in s["argmax_cells"]]
    arr = np.array(pts); cen = arr.mean(0)
    log(f"     k={kk_} T={s['max_transient']} cells={pts} centroid=({cen[0]:+.2f},{cen[1]:+.2f}) bbox={np.ptp(arr[:, 0]) + 1}x{np.ptp(arr[:, 1]) + 1}")
del sx, sy, sxx, syy, mir, flip

log("\n== 5e. Hamming-1 neighbours (5x5, full) ==")
log("   bit (x,y): P(T equal), corr(log T, log T'), median |dlog T|, P(same family), P(dT%4==0 | same family, dT!=0), P(dT%4==0 | other family)")
for i in range(25):
    nb = cfg ^ (1 << i); dT = T[nb] - T
    eq = (dT == 0).mean(); r = np.corrcoef(lt, lt[nb])[0, 1]; md = np.median(np.abs(lt[nb] - lt))
    sf = F[nb] == F; m4s = ((dT % 4 == 0) & sf & (dT != 0)).sum() / max((sf & (dT != 0)).sum(), 1)
    m4o = ((dT % 4 == 0) & ~sf).sum() / max((~sf).sum(), 1)
    log(f"   {i:2d} ({xs[i]:+d},{ys[i]:+d}): {eq:.4f}  {r:.4f}  {md:.3f}  {sf.mean():.4f}  {m4s:.4f}  {m4o:.4f}")
p4 = np.bincount(T % 4, minlength=4) / N
log(f"   baseline P(dT%4==0) if residues independent: {(p4 ** 2).sum():.4f}")

log("\n== 5f. k-sequence (11x11 census maxima; means from log2 histogram midpoints, approximate) ==")
mx = []; mn = []
for kk_ in range(0, 7):
    s = json.load(open(f"release/sparse_m11_k{kk_}.json")); mx.append(s["max_transient"])
    hh = s["log2_hist"]; tot = sum(hh.values()); mn.append(sum(v * 2 ** (int(b) + 0.5) for b, v in hh.items()) / tot)
log("   max: " + str(mx) + "  ratios " + str(np.round(np.array(mx[1:]) / np.array(mx[:-1]), 3).tolist()) + "  diffs " + str(np.diff(mx).tolist()))
log("   approx mean: " + str(np.round(mn).tolist()) + "  ratios " + str(np.round(np.array(mn[1:]) / np.array(mn[:-1]), 3).tolist()))
log("   (7 points only: any fitting formula is weak evidence)")
