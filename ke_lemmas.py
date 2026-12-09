"""Independent checks of Ke (v0.1.1) Lemma 1, Lemma 2 and the Sec. 3.2 two-loop quotient of H.
Words are typed from Appendix B; the class table from Appendix C. Conventions as in ke_cert.py:
start (0,0) heading N, R=+1, L=-1, time i reads pos_i (pre-update), then turns and moves.
"""
import sys, time
import numpy as np
from ke_cert import standard_word, code, words, graph, sccs

W_ = ("RRLLLLRLRRRRLRRRRLLLLRLRRRRLRLLRRLLLLRRLLRRRRLLRRLRL"
      "LRLLRLRLLRRRRLLRLLRRRRLLRRRRLLRLRRRRLRLLLLRRRRLRRLRR")
U_ = "RRLRLLLLRRRRLRRLRRRRLLLLRLRR"
T_ = "RRRRLLRLLRRRRLLRRRRLLRLL"
A_ = "LLRRRRLRRLRRRRLLLLRLRRRRLRLL"
B_ = ("RRLLLLRRLLRRRRLLRRLRLLRLLRLRLLRRRRLLRLRRRRLRLLLLRRRR"
      "LRRLRRRRLLLLRLRRRRLRLLLLRRRRLRRLRRRRLLLLRLRRRRLRLL")
DX = [0, 1, 0, -1]; DY = [1, 0, -1, 0]
ok_all = True


def check(cond, msg):
    global ok_all
    print(("OK   " if cond else "FAIL ") + msg)
    ok_all &= bool(cond)


def walk(word, x=0, y=0, q=0):
    """positions read at each time, and final pose"""
    pos = []
    for c in word:
        pos.append((x, y))
        q = (q + (1 if c == 'R' else -1)) & 3
        x += DX[q]; y += DY[q]
    return pos, (x, y, q)


def conflicts(word):
    """list of (earlier, later, cell, letter) consecutive same-cell visits with equal letters"""
    pos, _ = walk(word); last = {}; out = []
    for i, p in enumerate(pos):
        if p in last and word[last[p]] == word[i]:
            out.append((last[p], i, p, word[i]))
        last[p] = i
    return out


def prev_visit(word, t):
    pos, _ = walk(word)
    for j in range(t - 1, -1, -1):
        if pos[j] == pos[t]: return j
    return None


# ---------------------------------------------------------------- words
print("== words ==")
Wstd = "".join('R' if v == 1 else 'L' for v in standard_word())
check(len(W_) == 104 and W_ in Wstd + Wstd, "W (appendix) is a cyclic phase of the simulated standard word")
check(len(B_) == 102 and B_[0] == 'R', "B has length 102, B0 = R")
check(A_ == 'L' + B_[75:102], "A = L B75..B101 (length 28)")
check(len(U_) == 28 and A_ in U_ + U_, "A is a cyclic phase of U")
_, (ax, ay, aq) = walk(A_); _, (bx, by, bq) = walk(B_)
check((ax, ay, aq) == (0, -4, 0), f"A: displacement {(ax, ay)}, heading change {aq} (paper (0,-4), h=0)")
check((bx, by, bq) == (1, 11, 2), f"B: displacement {(bx, by)}, heading change {bq} (paper (1,11), h=2)")
check(not conflicts(A_ * 3) and not conflicts(B_), "A^3 and B are themselves feasible")

# ---------------------------------------------------------------- Lemma 1
print("== Lemma 1: B A^n B A^m B infeasible ==")
posA, _ = walk(A_); posB, _ = walk(B_)
check(all(-3 <= p[0] <= 0 for p in posA), "A has -3 <= x <= 0")
col0 = [(i, p[1], A_[i]) for i, p in enumerate(posA) if p[0] == 0]
check(col0 == [(0, 0, 'L'), (7, -1, 'R'), (8, -2, 'R'), (15, -3, 'L'), (16, -2, 'L'), (27, -5, 'L')],
      f"A column x=0 list {col0}")
vis = lambda c: [(i, B_[i]) for i, p in enumerate(posB) if p == c]
check(vis((0, 2)) == [(32, 'R')], f"B visits (0,2): {vis((0, 2))}")
check(max(p[1] for p in posB if p[0] == 0) <= 2, "B visits at x=0 have y <= 2")
check(vis((1, 9)) == [(82, 'R'), (90, 'L')], f"B visits (1,9): {vis((1, 9))}")
check(vis((1, 4)) == [(45, 'L'), (53, 'R')], f"B visits (1,4): {vis((1, 4))}")
check(vis((1, 8)) == [(73, 'L'), (81, 'R')], f"B visits (1,8): {vis((1, 8))}")
check(max(p[1] for p in posB if p[0] == 1) == 12, "B max height on x=1 is 12")

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 80
bad_feasible = []; bad_table = []; t0 = time.time()
for n in range(NMAX + 1):
    for m in range(NMAX + 1):
        w = B_ + A_ * n + B_ + A_ * m + B_
        # block boundary poses
        pos, _ = walk(w)
        if not conflicts(w): bad_feasible.append((n, m))
        if n == 0: q, e, l = (0, 2), 32, 184
        elif m >= n: q, e, l = (0, 2), 32, 184 + 56 * n
        else:
            r = n - m; q, e, l = (1, 4 * r), 25 + 28 * r, 205 + 28 * (n + m)
        good = (l < len(w) and pos[e] == q and pos[l] == q and w[e] == 'R' and w[l] == 'R'
                and prev_visit(w, l) == e)
        if not good: bad_table.append((n, m))
check(not bad_feasible, f"every B A^n B A^m B infeasible for 0<=n,m<={NMAX} ({(NMAX+1)**2} words, {time.time()-t0:.0f}s)")
check(not bad_table, f"the paper's conflict (cell, earlier, later) is a consecutive R/R pair for all 0<=n,m<={NMAX}"
      + (f"; failures {bad_table[:5]}" if bad_table else ""))
# block poses for a few n,m
okp = True
for n in range(6):
    for m in range(6):
        w = B_ + A_ * n + B_ + A_ * m + B_
        x = y = q = 0; poses = {}
        for i, c in enumerate(w):
            poses[i] = (x, y, q)
            q = (q + (1 if c == 'R' else -1)) & 3; x += DX[q]; y += DY[q]
        want = {0: (0, 0, 0), 102: (1, 11, 2), 102 + 28 * n: (1, 11 + 4 * n, 2),
                204 + 28 * n: (0, 4 * n, 0), 204 + 28 * (n + m): (0, 4 * (n - m), 0)}
        okp &= all(poses[t] == v for t, v in want.items())
check(okp, "block boundary poses (0,0)N; (1,11)S; (1,11+4n)S; (0,4n)N; (0,4(n-m))N for n,m<6")

# ---------------------------------------------------------------- quotient of H
print("== Sec 3.2: label-preserving homomorphism H -> two-loop graph ==")
L10 = {code([1 if c == 'R' else -1 for c in (Wstd[-104:] * 2)[i:i + 10]]) for i in range(104)}
legal = np.zeros(1024, np.bool_)
for c in L10: legal[c] = True
w150, _ = words(150, legal)
verts, succ = graph(w150)
H = None
for c in sccs(verts, succ):
    cs = set(c)
    if len(c) == 366: H = cs
check(H is not None, "found the 366-vertex component H")
Hedges = [(u, v) for u in H for v in succ[u] if v in H]
check(len(Hedges) == 370, f"H has {len(Hedges)} internal edges (paper 370)")


def step(s, lab):
    if B_[s] == lab: return (s + 1) % 102
    if s == 0 and lab == 'L': return 75
    return None


homs = []
root = min(H)
for s0 in range(102):
    phi = {root: s0}; st = [root]; okh = True
    while st and okh:
        u = st.pop()
        for v in succ[u]:
            if v not in H: continue
            t = step(phi[u], v[-1])
            if t is None or (v in phi and phi[v] != t): okh = False; break
            if v not in phi: phi[v] = t; st.append(v)
    if okh and len(phi) == len(H): homs.append(phi)
check(len(homs) >= 1, f"label-preserving homomorphisms found: {len(homs)} (labels = appended letter)")
if homs:
    phi = homs[0]
    img = {(phi[u], phi[v]) for u, v in Hedges}
    full = {(i, (i + 1) % 102) for i in range(102)} | {(0, 75)}
    check(img == full, f"image covers all 103 edges of the two-loop graph ({len(img)})")

# ---------------------------------------------------------------- Lemma 2
print("== Lemma 2: L - 12 b_j(L) <= 5 for all L (24-mode T) ==")
TABLE = {0: ([5, 7], [8, 23], 5), 1: ([3, 4, 6], [7, 22], 3), 2: ([2, 3, 5], [6, 21], 2),
         3: ([1, 2, 4], [5, 20], 1), 4: ([0, 1, 3], [4, 19], 0), 5: ([0, 2], [3, 18], 0),
         6: ([1], [2, 17], 1), 7: ([0, 7], [1, 16], 0), 8: ([6], [0, 15], 0), 9: ([5], [14, 23], 5),
         10: ([3, 4], [13, 22], 3), 11: ([2, 3, 11], [12, 21], 2), 12: ([1, 2, 10, 19], [11, 20], 1),
         13: ([0, 1, 7, 9, 18], [10, 19], 0), 14: ([0, 6, 8, 17], [9, 18], 0), 15: ([5, 7, 16], [8, 17], 5),
         16: ([3, 4, 6, 15], [7, 16], 3), 17: ([2, 3, 5, 14], [6, 15], 2), 18: ([1, 2, 4, 13], [5, 14], 1),
         19: ([0, 1, 3, 12], [4, 13], 0), 20: ([0, 2, 11], [3, 12], 0), 21: ([1, 10], [2, 11], 1),
         22: ([0, 7, 9], [1, 10], 0), 23: ([6, 8], [0, 9], 0)}
P = 24
_, (tx, ty, tq) = walk(T_)
check(tq == 0 and (tx, ty) != (0, 0), f"T restores heading, drift {(tx, ty)}")
check(not conflicts(T_ * 4), "T^4 passes per-cell alternation")
HOR = 24 * 60
gmax = -10**9; tab_ok = True; per_ok = True
for j in range(P):
    w = (T_[j:] + T_[:j]) * (HOR // P + 2)
    pos, (dx, dy, _) = walk(w[:P])  # drift of this phase
    pos, _ = walk(w)
    seen = set(); firstL = []
    for t, p in enumerate(pos):
        if p not in seen:
            seen.add(p)
            if w[t] == 'L': firstL.append(t)
    # all-length argument: c_{s+24} = c_s + d, V(s+24) = V(24) u (V(s)+d); so for s >= s0 where
    # c_s+d is never in V(24), "first read at s+24" <=> "first read at s".
    V24 = set(pos[:P])
    s0 = 1 + max([s for s in range(len(pos)) if (pos[s][0] + dx, pos[s][1] + dy) in V24], default=-1)
    per_ok &= s0 < HOR // 2
    F, rays, tmax = TABLE[j]
    pred = sorted(set(F) | {r + P * k for r in rays for k in range(HOR // P + 2)})
    got = [t for t in firstL if t < HOR]
    tab_ok &= (got == [t for t in pred if t < HOR])
    # max over L of L - 12 b(L), L up to HOR (periodic beyond s0 + 24 by the argument above)
    b = 0; best = 0; fi = 0
    for L in range(HOR + 1):
        while fi < len(firstL) and firstL[fi] < L: fi += 1; b = fi
        best = max(best, L - 12 * b)
    if best != tmax: tab_ok = False; print("   phase", j, "max", best, "table", tmax)
    gmax = max(gmax, best)
check(per_ok, "every phase reaches the 24-periodic regime of first reads within the horizon (all-length argument)")
check(tab_ok, f"first-L read times and per-phase maxima equal the Appendix C table for all 24 phases (horizon {HOR})")
check(gmax == 5, f"max over phases and L of L - 12 b_j(L) = {gmax} (paper 5)")

print("ALL OK" if ok_all else "SOME CHECKS FAILED")
