"""Exploratory (not preregistered), s5 sample (seed 11), all 200,000 orbits: explore_mines_200000.npz (recorded by the
unchanged explore_mines.py).  Hypotheses 3-3, 3-6, 3-7 (and the 'mines' size variable for 1-1 / 1-3 / 1-4).
Runs: G entrance, reached length 21, letter at rel 22 on the main path (as in F§23 addendum).
Slopes vs log A_birth (explored cells at the run start) over [1000, 6000), linear probability, with
  pooled, entrance fixed effects (within entrance), and within (orbit, entrance) cells; orbit bootstrap (multinomial, 500).
"""
import numpy as np
from collections import Counter
from explore_mines import main_words

z = np.load("explore_mines_200000.npz"); RR = z["runs"]; N = RR.shape[0]
orb = np.repeat(np.arange(N), RR.shape[1]); R = RR.reshape(-1, 24); keep = R[:, 0] >= 0; R = R[keep]; orb = orb[keep]
print(f"G runs reaching 21: {len(R)}; off main path at 22: {int((R[:, 23] == 0).sum())} (excluded)")
k22 = R[:, 23] == 1; R = R[k22]; orb = orb[k22]
(j, A, lend, next_, nvis, nmis, nmv, nmf, first, extb, visb, nR, nRv, mR, nL, nLv, mLf, mLv, nRo, nLo, fq, fv, frel, _) = R.T
succ = (lend == 114).astype(float); early = ((lend >= 22) & (lend < 100)).astype(float)
gcodes, gwords = main_words()
ent = ["".join("R" if (c >> (29 - i)) & 1 else "L" for i in range(30)) for c in gcodes]
EXC = "RLLRLLRRRRLLRLLRRRRLLRRRRLLRLR"
jx = ent.index(EXC)
print(f"runs {len(R)}; success from 21: {succ.mean():.4f}; exception entrance index {jx}: {(j == jx).sum()} runs, success {succ[j == jx].mean():.4f}")

# ---- main-path geometry (rule only): bounding box of steps 23..114 relative to the rel-22 cell
DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
print("\nmain path steps 23..114 (rule only): bounding box size and net displacement, per entrance")
for k in range(len(ent)):
    x = y = 0; d = 0; xs = [0]; ys = [0]
    x += DX[d]; y += DY[d]; xs.append(x); ys.append(y)
    for q in gwords[k][1:]:
        d = (d + 1) & 3 if q == 1 else (d + 3) & 3
        x += DX[d]; y += DY[d]; xs.append(x); ys.append(y)
    print(f"   {k:2d} {ent[k]}  box {max(xs)-min(xs)+1:2d} x {max(ys)-min(ys)+1:2d}, net ({xs[-1]:+d},{ys[-1]:+d})")

lo, hi = 1000, 6000
S = (A >= lo) & (A < hi)
x = np.log(A.astype(float))
uo, oi = np.unique(orb, return_inverse=True); NO = uo.size
rng = np.random.default_rng(2)
WB = [rng.multinomial(NO, np.ones(NO) / NO).astype(float) for _ in range(500)]


def slope(y, m, grp, w):
    """weighted within-group slope of y on x over mask m; grp: integer group labels (or None = pooled)"""
    ww = w[oi[m]]; xx = x[m]; yy = y[m]
    if grp is None:
        g = np.zeros(m.sum(), int)
    else:
        g = grp[m]
    G = g.max() + 1
    sw = np.bincount(g, ww, G); sx = np.bincount(g, ww * xx, G); sy = np.bincount(g, ww * yy, G)
    ok = sw > 0
    mx = np.where(ok, sx / np.where(ok, sw, 1), 0); my = np.where(ok, sy / np.where(ok, sw, 1), 0)
    dx = xx - mx[g]; dy = yy - my[g]
    return (ww * dx * dy).sum() / (ww * dx * dx).sum()


cell = np.unique(orb * 64 + j, return_inverse=True)[1]
def report(y, m, name):
    out = []
    for gname, grp in (("pooled", None), ("entrance FE", j), ("within orbit x entrance", cell)):
        e = slope(y, m, grp, np.ones(NO)); bs = np.array([slope(y, m, grp, w) for w in WB])
        out.append(f"{gname} {e:+.4f} [{np.quantile(bs, .025):+.4f},{np.quantile(bs, .975):+.4f}]")
    print(f"   {name:38s} n {m.sum():7d}: " + "; ".join(out))


print(f"\n== slopes vs log A over [{lo},{hi}) ==")
for nm, y in (("success from 21", succ), ("early failure 22-99", early), ("has >=1 mine", (nmis > 0).astype(float)),
              ("# white-needed old-debris cells ahead", nRo.astype(float))):
    report(y, S, nm + " (all G)")
    report(y, S & (j != jx), nm + " (without exception)")
    report(y, S & (j == jx), nm + " (exception only)")

# ---- 3-6: coarse F§23 bins on 50k vs 200k
print("\n== 3-6: early failure (22-99) by the F§23 bins ==")
bins = [1000, 1500, 2000, 3000, 6000]; b = np.digitize(A, bins) - 1
for nm, mm in (("first 50,000 orbits", orb < 50000), ("all 200,000 orbits", np.ones(len(R), bool))):
    row = []
    for k in range(4):
        q = mm & (b == k)
        e = early[q].mean()
        bs = []
        for w in WB[:200]:
            ww = w[oi[q]]; bs.append((ww * early[q]).sum() / ww.sum())
        row.append(f"{e:.3f} [{np.quantile(bs,.025):.3f},{np.quantile(bs,.975):.3f}] (n {q.sum()})")
    print(f"   {nm}: " + "; ".join(row))

# ---- 3-3: killing-mine type vs A (within entrance), and fraction of failures by type
m1 = nmis > 0
wo = (fq == 1)   # killing mine needs white (cell is black)
print("\n== 3-3: killing mine type (runs with >= 1 mine) ==")
print(f"   share 'must be white but black' (outward-into-old-black picture): {wo[m1].mean():.3f}; 'must be black but white' (missing scaffold): {1-wo[m1].mean():.3f}")
report(wo.astype(float), S & m1, "P(kill = white-needed) | mine")
report(((nmis > 0) & (fq == 1)).astype(float), S, "P(killed by white-needed mine)")
report(((nmis > 0) & (fq == 0)).astype(float), S, "P(killed by black-needed mine)")
report(nL.astype(float), S, "# black-needed external reads")
report(nLv.astype(float), S, "# black-needed visited")
report(nR.astype(float), S, "# white-needed external reads")
report(nRv.astype(float), S, "# white-needed visited")

# ---- 1-3 / 1-4: within-orbit sequence of mines; number of failed G attempts per orbit
print("\n== mines along the orbit (1-3) and failed G attempts per orbit (1-4) ==")
cnt = np.bincount(oi, minlength=NO); nf = np.bincount(oi, 1 - succ, minlength=NO)
print(f"   G attempts (main path at 22) per orbit: mean {cnt.mean():.2f}, max {cnt.max()}; failed: mean {nf.mean():.2f}, "
      f"quantiles 50/90/99/99.9 % {np.quantile(nf,[.5,.9,.99,.999]).tolist()}, max {int(nf.max())}")
ts = np.bincount(nf.astype(int)); print("   distribution of failed attempts (0..15):", ts[:16].tolist())
# within-orbit rank correlation of #mines with attempt index (orbits with >= 5 attempts)
rank = np.zeros(len(R)); order = np.lexsort((A, oi)); prev = -1; r = 0
for i in order:
    if oi[i] != prev: r = 0; prev = oi[i]
    rank[i] = r; r += 1
mm = cnt[oi] >= 5
report_x = x.copy()
x = rank.astype(float)  # reuse slope() with x = attempt index
e = slope(nmis.astype(float), mm, oi, np.ones(NO)); bs = np.array([slope(nmis.astype(float), mm, oi, w) for w in WB[:200]])
print(f"   within-orbit slope of #mines per attempt index (orbits with >= 5 attempts, n {mm.sum()}): {e:+.4f} [{np.quantile(bs,.025):+.4f},{np.quantile(bs,.975):+.4f}]")
x = report_x
print(f"   mean #mines: all {nmis.mean():.2f}; failed runs {nmis[succ == 0].mean():.2f}")
