"""Exploratory (s5 sample, first 50,000 orbits; explore_gfail_G.npz): G runs that reach length 22 and fail before
length 100. Where in the exact tree (entrance_tree.json) do they die, and how old is the failing cell?
  main path : the run followed the entrance's junction-free highway continuation up to the failing step
  node      : (entrance, failing step s) on the main path; the main path's read there is internal or external
  age       : failing step time - previous read time of the failing cell (fresh = never read)
"""
import json, numpy as np
from collections import Counter, defaultdict
from ke_cert import standard_word
PRE = 60; DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
W = "".join("R" if c == 1 else "L" for c in standard_word()); WW = W * 4
T = json.load(open("entrance_tree.json", encoding="utf-8"))
def m_of(e): return next(m for m in range(31) if e[m:] in WW)
main = {}; ext_steps = {}
for k, v in T.items():
    if not k.startswith("G"): continue
    e = k.split()[1]; m = m_of(e)
    ws = [p for p in v["success"] if (e[m:] + p["word_22_114"]) in WW]
    assert len(ws) == 1, k
    main[e] = ws[0]["word_22_114"]; ext_steps[e] = {s for s, _ in ws[0]["external"]}
z = np.load("explore_gfail_G.npz"); R = z["runs"]; L = z["lets"]
sel = np.nonzero((R[:, 0] == 0))[0]
ent = np.array([np.binary_repr((int(R[r, 3]) << 15) | int(R[r, 4]), 30).replace("1", "R").replace("0", "L") for r in sel])
lend = R[sel, 1]; D = R[sel, 2]; area = R[sel, 5]
early = (lend >= 21) & (lend < 99)          # fails at step 22..99 (length 21..98)
print(f"G runs reaching 22: {len(sel)}; fail at steps 22-99: {int(early.sum())} ({early.mean():.3f}); reach 114: {(lend == 114).mean():.3f}")
rows = []
for i in np.nonzero(early)[0]:
    r = sel[i]; e = ent[i]; s = int(lend[i]) + 1
    w = "".join("R" if c else "L" for c in L[r, PRE + 22:PRE + s])
    on = main[e].startswith(w)
    fresh = D[i] == -999999
    age = None if fresh else s + int(D[i])
    rows.append((e, s, on, fresh, age, int(area[i])))
on = np.array([x[2] for x in rows]); fr = np.array([x[3] for x in rows])
print(f"early failures on the main path up to the failing step: {on.mean():.4f}")
ext_ok = np.mean([x[1] in ext_steps[x[0]] for x in rows if x[2]])
print(f"   ... of which the failing step is an external read of the main path: {ext_ok:.4f}")
print("\nconcentration per entrance (main-path failures): distinct killing steps / external reads of the main path before 100; top steps")
for e in sorted(main, key=lambda e: -sum(1 for x in rows if x[0] == e)):
    f = [x[1] for x in rows if x[0] == e and x[2]]
    if len(f) < 50: continue
    c = Counter(f); nx = sum(1 for s in ext_steps[e] if s < 100)
    top = c.most_common(3); tot = len(f)
    print(f"  {e}: failures {tot}, distinct steps {len(c)} / {nx}; top {[(s, round(n / tot, 3)) for s, n in top]}; top-3 share {sum(n for _, n in top) / tot:.3f}")
ages = np.array([x[4] if x[4] is not None else -1 for x in rows]); s_ = np.array([x[1] for x in rows])
prev_rel = np.where(fr, 10**9, s_ - ages)        # rel time of the previous read
cat = np.select([fr, prev_rel >= -8, prev_rel >= -60], ["fresh", "in word (rel >= -8)", "recent track (rel -60..-9)"], "older debris (rel < -60)")
print("\nfailing cell, by its previous read:", {k: round(v / len(cat), 4) for k, v in Counter(cat.tolist()).items()})
a = ages[~fr]
print("age (steps) of non-fresh failing cells: quantiles 10/25/50/75/90 %:", np.quantile(a, [0.1, 0.25, 0.5, 0.75, 0.9]).astype(int).tolist(),
      " share > 1000:", round(float((a > 1000).mean()), 3))
# dependence on explored cells at the run start
A = np.array([x[5] for x in rows]); Aall = area; bins = [1000, 1500, 2000, 3000, 6000]
b = np.digitize(Aall, bins) - 1; bf = np.digitize(A, bins) - 1
print("\nby explored cells at the run start (bins 1000-1500, 1500-2000, 2000-3000, 3000-6000):")
print("   P(early failure | reach 22):", [round(float(early[b == j].mean()), 3) for j in range(4)], " n:", [int((b == j).sum()) for j in range(4)])
for k in ("fresh", "recent track (rel -60..-9)", "older debris (rel < -60)", "in word (rel >= -8)"):
    print(f"   share of early failures with failing cell '{k}':", [round(float((cat[bf == j] == k).mean()), 3) for j in range(4)])
print("   median age of non-fresh failing cells:", [int(np.median(ages[(bf == j) & ~fr])) for j in range(4)])

# node hazards: for the two largest entrances, P(fail at step s | the run reached step s on the main path) by A bin
print("\nnode hazard P(fail at s | reached s), by explored cells at the run start (same 4 bins)")
for e in ("LLRLLRRRRLLRLLRRRRLLRRRRLLRLRR", "RLLRLLRRRRLLRLLRRRRLLRRRRLLRLR"):
    m = ent == e
    for s0 in sorted(Counter(x[1] for x in rows if x[0] == e and x[2]), key=lambda s: -sum(1 for x in rows if x[0] == e and x[2] and x[1] == s))[:3]:
        hz = []
        for j in range(4):
            mb = m & (b == j)
            reached = mb & (lend + 1 >= s0)                      # alive at the read of step s0
            died = reached & (lend + 1 == s0)
            hz.append(round(float(died.sum() / max(reached.sum(), 1)), 3))
        print(f"  {e} step {s0}: {hz}")
