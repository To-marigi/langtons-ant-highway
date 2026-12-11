"""Analysis of explore_mines_50000.npz (s5, first 50,000 orbits; G runs reaching length 21, recorded by explore_mines.py).
Runs whose letter at rel 22 already differs from the main path (2.5 %) are excluded: they left the main path at 22.
'Recent' = previous read at rel -60..-9 relative to the run start; 'old debris' = previous read before rel -60.
'Clean path' (defined after seeing the data) = no old-debris cell ahead on the main path that must be white.
"""
import numpy as np
from collections import Counter
z = np.load("explore_mines_50000.npz"); RR = z["runs"]; N = RR.shape[0]
orb = np.repeat(np.arange(N), RR.shape[1]); R = RR.reshape(-1, 24); keep = R[:, 0] >= 0; R = R[keep]; orb = orb[keep]
print(f"G runs reaching 21: {len(R)}; letter at rel 22 off the main path: {int((R[:, 23] == 0).sum())} (excluded)")
k22 = R[:, 23] == 1; R = R[k22]; orb = orb[k22]
(j, A, lend, next_, nvis, nmis, nmv, nmf, first, extb, visb, nR, nRv, mR, nL, nLv, mLf, mLv, nRo, nLo, fq, fv, frel, _) = R.T
succ = lend == 114; m = nmis > 0
print(f"runs {len(R)}; success {succ.mean():.4f}")
print(f"exactness: P(114 | no mine) = {succ[~m].mean():.4f} (n {int((~m).sum())}); P(114 | >= 1 mine) = {succ[m].mean():.6f}; "
      f"failing step = first mine {np.mean(first[m] == lend[m] + 1):.4f}; fails before the first mine {np.mean(lend[m] + 1 < first[m]):.4f}; "
      f"otherwise leaves the main path at the first mine with a legal letter and dies later")
print(f"external reads ahead (steps 23-114) per run: {next_.mean():.1f} = must be white {nR.mean():.1f} + must be black {nL.mean():.1f}")
print(f"   must be white: visited {nRv.mean():.2f} (old debris {nRo.mean():.2f}); must be black: visited {nLv.mean():.2f} (old debris {nLo.mean():.2f})")
# killing mine
fr = np.where(fv[m] == 1, frel[m], 10**9)
cls = np.select([fv[m] == 0, fr >= -8, fr >= -60], ["fresh", "word", "recent"], "old")
print("\nkilling (first) mine, by required colour x previous read:")
for q, nm in ((1, "must be white (is black)"), (0, "must be black (is white)")):
    mm = fq[m] == q
    print(f"   {nm}: {mm.mean():.3f};", {c: round(float(np.mean(cls[mm] == c)), 3) for c in ("old", "recent", "word", "fresh")})
print("   all:", {c: round(float(np.mean(cls == c)), 3) for c in ("old", "recent", "word", "fresh")})
a = -fr[(fv[m] == 1)]
print("   age (steps before the run start) of visited killing cells: quantiles 10/25/50/75/90 %:", np.quantile(a, [.1, .25, .5, .75, .9]).astype(int).tolist())
# per entrance
print("\nper entrance (runs >= 3000): runs, success, P(clean), success|clean, success|not clean; killing mine of clean failures (white-needed old / black-needed recent / other)")
clean = nRo == 0
for k, n in Counter(j.tolist()).most_common():
    if n < 3000: continue
    mm = j == k; cf = mm & clean & ~succ & m; fm = (cf[m])
    wo = np.mean((fq[m] == 1)[fm] & (cls[fm] == "old")) if fm.any() else 0
    br = np.mean((fq[m] == 0)[fm] & (cls[fm] == "recent")) if fm.any() else 0
    print(f"   entrance {k:2d}: {n:6d}  {succ[mm].mean():.3f}  {clean[mm].mean():.3f}  {succ[mm & clean].mean():.3f}  {succ[mm & ~clean].mean():.4f}"
          f"   {wo:.2f} / {br:.2f} / {1 - wo - br:.2f}")
print(f"pooled: P(clean) {clean.mean():.3f}; success|clean {succ[clean].mean():.3f}; success|not clean {succ[~clean].mean():.4f}")
# dependence on explored cells, with an orbit bootstrap of the slope across bins
bins = [0, 1000, 1500, 2000, 3000, 6000]; b = np.digitize(A, bins) - 1
print(f"\nby explored cells at the run start, bins {bins} (runs: {[int((b == k).sum()) for k in range(5)]}):")
for nm, v in (("success", succ), ("P(clean)", clean), ("success | clean", None), ("old-debris white-needed cells ahead", nRo)):
    if v is None:
        print(f"   {nm}: {[round(float(succ[clean & (b == k)].mean()), 3) for k in range(5)]}")
    else:
        print(f"   {nm}: {[round(float(v[b == k].mean()), 3) for k in range(5)]}")
# within-entrance-adjusted: logistic-free check: P(clean) difference between bin 1-1500 and 3000-6000 within entrance, bootstrap by orbit
rng = np.random.default_rng(1)
def stat(idx):
    out = []
    for nm, v, cond in (("P(clean)", clean, np.ones_like(clean)), ("success|clean", succ, clean), ("success", succ, np.ones_like(clean))):
        d = []; w = []
        for k in set(j.tolist()):
            lo = idx & (j == k) & (b == 1) & cond; hi = idx & (j == k) & (b >= 3) & cond
            if lo.sum() >= 30 and hi.sum() >= 30: d.append(v[hi].mean() - v[lo].mean()); w.append(min(lo.sum(), hi.sum()))
        out.append(np.average(d, weights=w))
    return out
uo = np.unique(orb); pos = {o: i for i, o in enumerate(uo)}; oi = np.array([pos[o] for o in orb])
est = stat(np.ones(len(R), bool)); bs = []
cnt = np.bincount(oi, minlength=len(uo))
for _ in range(200):
    wts = rng.multinomial(len(uo), np.ones(len(uo)) / len(uo))     # orbit weights
    rep = np.repeat(np.arange(len(R)), wts[oi])
    sel = np.zeros(len(R), bool); sel[np.unique(rep)] = True        # approximate: presence bootstrap
    bs.append(stat(sel))
bs = np.array(bs)
print("within-entrance difference, explored 2000-6000 minus 1000-1500 (orbit bootstrap, 200 reps, presence approximation):")
for i, nm in enumerate(("P(clean)", "success|clean", "success")):
    print(f"   {nm}: {est[i]:+.4f} [{np.quantile(bs[:, i], .025):+.4f}, {np.quantile(bs[:, i], .975):+.4f}]")
