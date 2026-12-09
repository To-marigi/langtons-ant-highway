"""Checks for period_search.py.
1. Criterion on positives: the standard highway word (taken from a literal simulation of the
   all-white orbit), all 104 phases, its square; the R/L mirror must be rejected.
2. A literal, slow criterion (every S_{I,n}, classes by explicit membership test) agrees with the
   fast one on all heading-reset nonzero-drift words of length <= 16, and on the positives.
3. Brute force over all words of length <= 18: counts of heading-reset nonzero-drift words
   (paper: 172,092) and diagonal ones (paper: 60,854); number accepted (paper: 0).
4. The DFS leaf count equals the brute-force count of words passing the same filters, per length.
"""
import itertools, sys
import numpy as np
from period_search import criterion, path, run_period

DXl = [0, 1, 0, -1]; DYl = [1, 0, -1, 0]


def standard_word():
    from collections import defaultdict
    black = set(); x = y = 0; q = 0; turns = []
    for t in range(20000 + 104):
        c = (x, y) in black
        tr = -1 if c else 1
        if t >= 20000:
            turns.append(tr)
            if t == 20000:
                q0 = q
        q = (q + tr) & 3
        black ^= {(x, y)}
        x += DXl[q]; y += DYl[q]
    return turns, q0


def fast(w, q0=0):
    w = np.array(w, np.int64); n = w.size
    xs, ys, q = path(w, n, q0)
    if q != q0 or (xs[n] == 0 and ys[n] == 0):
        return None
    return bool(criterion(w, xs, ys, n, xs[n], ys[n], np.zeros(n, np.int64)))


def literal(w, q0=0):
    n = len(w); x = y = 0; q = q0; P = []
    for i in range(n):
        P.append((x, y)); q = (q + w[i]) & 3; x += DXl[q]; y += DYl[q]
    if q != q0 or (x, y) == (0, 0):
        return None
    d = (x, y)

    def mult(v):  # integer k with v = k d, else None
        if d[0] != 0:
            if v[0] % d[0]: return None
            k = v[0] // d[0]
        else:
            if v[1] % d[1]: return None
            k = v[1] // d[1]
        return k if (k * d[0], k * d[1]) == v else None
    classes = []  # list of (rep, [(i, a_i)])
    for i, p in enumerate(P):
        for rep, mem in classes:
            k = mult((p[0] - rep[0], p[1] - rep[1]))
            if k is not None:
                mem.append((i, k)); break
        else:
            classes.append((p, [(i, 0)]))
    for rep, mem in classes:
        amin = min(a for _, a in mem); amax = max(a for _, a in mem)
        for nn in range(amin, amax + 1):
            seq = [w[i] for i, a in sorted(((i, a) for i, a in mem if a <= nn), key=lambda e: (nn - e[1], e[0]))]
            if any(seq[j] == seq[j + 1] for j in range(len(seq) - 1)):
                return False
            if nn == amax and seq[0] != 1:
                return False
    return True


def passes_filters(w):
    h = 0; last = {}; x = y = 0; q = 0
    for t in w:
        h += t
        if h < 0: return False
        if last.get((x, y)) == t: return False
        last[(x, y)] = t
        q = (q + t) & 3; x += DXl[q]; y += DYl[q]
    return h % 4 == 0 and h >= 0 and (x, y) != (0, 0)


if __name__ == "__main__":
    sw, q0 = standard_word()
    print("standard word: len", len(sw), "g =", sum(sw))
    ok = [fast(sw[i:] + sw[:i], 0) for i in range(104)]
    # phase shift changes the start heading; criterion is rotation invariant so q0=0 is fine
    print("  fast accepts all 104 phases:", all(ok))
    print("  literal accepts all 104 phases:", all(literal(sw[i:] + sw[:i]) for i in range(104)))
    print("  square accepted (fast/literal):", fast(sw + sw), literal(sw + sw))
    mir = [-t for t in sw]
    print("  mirror rejected (fast/literal):", fast(mir) is False, literal(mir) is False)

    LMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 18
    tot = diag = acc = 0; disagree = 0
    filt = {}
    for L in range(1, LMAX + 1):
        fl = 0
        for bits in itertools.product((1, -1), repeat=L):
            w = list(bits)
            f = fast(w)
            if f is None:
                continue
            tot += 1
            xs, ys, _ = path(np.array(w, np.int64), L, 0)
            if abs(xs[L]) == abs(ys[L]): diag += 1
            if f: acc += 1
            if L <= 16 and literal(w) != f: disagree += 1
            if passes_filters(w): fl += 1
        filt[L] = fl
    print(f"brute L<={LMAX}: heading-reset nonzero-drift {tot} (paper 172,092 at 18), "
          f"diagonal {diag} (paper 60,854), accepted {acc}, fast/literal disagreements (L<=16) {disagree}")
    bad = 0
    for L in range(2, LMAX + 1, 2):
        r = run_period(L, 0)
        if r['leaves'] != filt[L]: bad += 1
        print(f"  L={L:2d} brute-filtered {filt[L]:7d}  DFS leaves {r['leaves']:7d}  accepted {r['accepted']}")
    print("DFS vs brute mismatches:", bad)
