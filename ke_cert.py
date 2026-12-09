"""Independent reproduction of the finite kernels of Hao Ke, "Local Factor Rigidity and
Mass-Defect Bounds for Langton's Ant" (v0.1.1), written from the text only (no source package).

Conventions (paper Sec. 2, 3.1, 4.1): start (0,0) heading N; R = +1 turn (white), L = -1.
A finite word is physically feasible iff successive reads of each cell alternate.
Ten-legal: every length-10 window is a cyclic factor of the standard 104-word W.

Claims checked:
  |L10| = 84
  depth 150: 6,605 feasible ten-legal words; graph (149-prefix -> 149-suffix) has 6,501 vertices,
     exactly three cyclic SCCs: 104/104, 24/24, 366 vertices/370 internal edges;
     925 vertices reach W-component; 54 strict ancestors of T, acyclic; max weight 70
     (c(v) = 1 + 12*delta(v0)); 137 (after T, before W); 167 (avoiding T)
  depth 300: 29,334 vertices / 29,559 edges; max D(v) = 3|v| - 26 g(v) over lengths 0..299 = 322;
     a potential with D(u)+h(u) <= 284 exists (we compute the least one: longest-path potential).
  the 90-letter witness: feasible, all 81 factors legal, D = 322, minimal seed 28 black, 26 after.
"""
import sys, time
import numpy as np
from numba import njit
sys.setrecursionlimit(10000)

DXl = [0, 1, 0, -1]; DYl = [1, 0, -1, 0]


def standard_word():
    black = set(); x = y = 0; q = 0; out = []
    for t in range(20104):
        c = (x, y) in black; tr = -1 if c else 1
        if t >= 20000: out.append(tr)
        q = (q + tr) & 3; black ^= {(x, y)}; x += DXl[q]; y += DYl[q]
    return out


def code(win):  # R=1 bit
    c = 0
    for t in win: c = (c << 1) | (1 if t == 1 else 0)
    return c


@njit(cache=True)
def enumerate_words(depth, legal, out, maxd_by_len):
    """DFS over feasible ten-legal words up to `depth`; writes all words of exactly `depth`
    into out (rows of +-1); records max D(v)=3|v|-26g over every accepted word per length."""
    S = 2 * depth + 5; off = depth + 2
    grid = np.zeros((S, S), np.int8)
    w = np.zeros(depth, np.int64); xs = np.zeros(depth + 1, np.int64); ys = np.zeros(depth + 1, np.int64)
    G = np.zeros(depth + 1, np.int64); cd = np.zeros(depth + 1, np.int64)
    saved = np.zeros(depth, np.int8); choice = np.zeros(depth + 1, np.int64)
    DX = (0, 1, 0, -1); DY = (1, 0, -1, 0)
    m = 0; r = 0
    maxd_by_len[0] = 0
    while True:
        if r == depth:
            for i in range(depth): out[m, i] = w[i]
            m += 1
            r -= 1; grid[off + ys[r], off + xs[r]] = saved[r]; continue
        c = choice[r]
        if c >= 2:
            if r == 0: break
            r -= 1; grid[off + ys[r], off + xs[r]] = saved[r]; continue
        choice[r] = c + 1
        t = 1 if c == 0 else -1
        nc = ((cd[r] << 1) | (1 if t == 1 else 0)) & 1023
        if r + 1 >= 10 and not legal[nc]: continue
        last = grid[off + ys[r], off + xs[r]]
        if last == t: continue
        saved[r] = last; grid[off + ys[r], off + xs[r]] = t
        w[r] = t; cd[r + 1] = nc; G[r + 1] = G[r] + t
        q = G[r + 1] & 3
        xs[r + 1] = xs[r] + DX[q]; ys[r + 1] = ys[r] + DY[q]
        d = 3 * (r + 1) - 26 * G[r + 1]
        if d > maxd_by_len[r + 1]: maxd_by_len[r + 1] = d
        r += 1; choice[r] = 0
    return m


def words(depth, legal):
    out = np.zeros((40000, depth), np.int8)
    md = np.full(depth + 1, -10**9, np.int64)
    m = enumerate_words(depth, legal, out, md)
    assert m < out.shape[0]
    return ["".join('R' if v == 1 else 'L' for v in row) for row in out[:m]], md


def graph(ws):
    succ = {}; verts = set()
    for s in ws:
        u, v = s[:-1], s[1:]
        verts.add(u); verts.add(v)
        succ.setdefault(u, []).append(v)
    for v in verts: succ.setdefault(v, [])
    return verts, succ


def sccs(verts, succ):
    # iterative Tarjan
    index = {}; low = {}; st = []; on = set(); comps = []; i = 0
    for root in verts:
        if root in index: continue
        stack = [(root, iter(succ[root]))]
        index[root] = low[root] = i; i += 1; st.append(root); on.add(root)
        while stack:
            v, it = stack[-1]
            nxt = next(it, None)
            if nxt is not None:
                if nxt not in index:
                    index[nxt] = low[nxt] = i; i += 1; st.append(nxt); on.add(nxt)
                    stack.append((nxt, iter(succ[nxt])))
                elif nxt in on:
                    low[v] = min(low[v], index[nxt])
            else:
                stack.pop()
                if stack: low[stack[-1][0]] = min(low[stack[-1][0]], low[v])
                if low[v] == index[v]:
                    comp = []
                    while True:
                        x = st.pop(); on.discard(x); comp.append(x)
                        if x == v: break
                    comps.append(comp)
    return comps


def reach_to(target, verts, succ):
    pred = {v: [] for v in verts}
    for u in verts:
        for v in succ[u]: pred[v].append(u)
    seen = set(target); q = list(target)
    while q:
        v = q.pop()
        for u in pred[v]:
            if u not in seen: seen.add(u); q.append(u)
    return seen


def longest(sources_weight, succ, allowed, sink_test, weight):
    """max over paths v0 -> ... -> vk (all in `allowed`) with an edge from vk into sink:
    sum of weight(v_i). Memoised DFS over an acyclic `allowed` set."""
    memo = {}
    def f(v):
        if v in memo: return memo[v]
        best = None
        for u in succ[v]:
            if sink_test(u): cand = 0
            elif u in allowed:
                fu = f(u); cand = None if fu is None else fu
            else: cand = None
            if cand is not None and (best is None or cand > best): best = cand
        memo[v] = None if best is None else best + weight(v)
        return memo[v]
    vals = [f(v) for v in allowed]
    return max(x for x in vals if x is not None)


if __name__ == "__main__":
    W = standard_word()
    L10 = {code((W + W)[i:i + 10]) for i in range(104)}
    print("|L10| =", len(L10), "(paper 84)")
    legal = np.zeros(1024, np.bool_)
    for c in L10: legal[c] = True

    t0 = time.time()
    w150, md150 = words(150, legal)
    verts, succ = graph(w150)
    print(f"depth 150: words {len(w150)} (paper 6,605), vertices {len(verts)} (paper 6,501)  [{time.time()-t0:.1f}s]")
    comps = sccs(verts, succ)
    cyc = []
    for c in comps:
        cs = set(c)
        internal = sum(1 for u in c for v in succ[u] if v in cs)
        if len(c) > 1 or internal > 0: cyc.append((len(c), internal, cs))
    cyc.sort(key=lambda e: e[0])
    print("cyclic SCCs (vertices, internal edges):", [(a, b) for a, b, _ in cyc], "(paper 24/24, 104/104, 366/370)")
    Tc = next(cs for a, b, cs in cyc if a == 24); Wc = next(cs for a, b, cs in cyc if a == 104)
    Hc = next(cs for a, b, cs in cyc if a not in (24, 104))
    rw = reach_to(Wc, verts, succ)
    print("vertices reaching W (incl. W):", len(rw), "(paper 925); contains H:", bool(rw & Hc), "; contains T:", Tc <= rw)
    rt = reach_to(Tc, verts, succ) - Tc
    print("strict ancestors of T:", len(rt), "(paper 54)")
    dlt = lambda v: 1 if v[0] == 'R' else -1
    print("max weight c(v)=1+12*delta(v0) over ancestor paths into T:",
          longest(None, succ, rt, lambda u: u in Tc, lambda v: 1 + 12 * dlt(v)), "(paper 70)")
    mid = rw - Wc - Tc
    # after leaving T: path T-vertex -> m1 -> ... -> mk -> W-vertex, all m in mid
    memo = {}
    def lp(v):  # longest number of edges from v to first W vertex through mid
        if v in memo: return memo[v]
        best = None
        for u in succ[v]:
            if u in Wc: c = 1
            elif u in mid:
                fu = lp(u); c = None if fu is None else fu + 1
            else: c = None
            if c is not None and (best is None or c > best): best = c
        memo[v] = best; return best
    after_T = max(x for x in (lp(v) for v in Tc) if x is not None)
    avoid_T = max(x for x in (lp(v) for v in mid) if x is not None)
    print(f"longest edges T-vertex -> first W vertex: {after_T} (paper 137); "
          f"from any non-T/W vertex: {avoid_T} (paper 167)")

    t0 = time.time()
    w300, md300 = words(300, legal)
    v3, s3 = graph(w300)
    ne = len(w300)
    print(f"depth 300: words/edges {ne} (paper 29,559), vertices {len(v3)} (paper 29,334)  [{time.time()-t0:.1f}s]")
    print("max D over all feasible ten-legal words of length 0..299:", int(md300[:300].max()),
          "(paper 322); at length:", int(np.argmax(md300[:300])))
    # least potential: h(u) = max over paths from u of sum w(c), w(R)=-23, w(L)=29 (Bellman-Ford style)
    comps3 = sccs(v3, s3)
    order = []  # reverse topological of the condensation via Tarjan order (Tarjan emits sinks first)
    h = {}
    wt = lambda s: -23 if s == 'R' else 29
    ok = True
    for comp in comps3:  # Tarjan emits SCCs in reverse topological order
        cs = set(comp)
        # init from outside successors
        for u in comp:
            h[u] = max([0] + [wt(v[-1]) + h[v] for v in s3[u] if v not in cs])
        for _ in range(len(comp) + 1):
            changed = False
            for u in comp:
                for v in s3[u]:
                    if v in cs and wt(v[-1]) + h[v] > h[u]:
                        h[u] = wt(v[-1]) + h[v]; changed = True
            if not changed: break
        else:
            ok = False
    Dv = lambda s: 3 * len(s) - 26 * (s.count('R') - s.count('L'))
    print("least potential exists (no positive cycle):", ok, "; max h:", max(h.values()), "(paper's h max 251, not unique)")
    print("max_u D(u)+h(u) over vertices:", max(Dv(u) + h[u] for u in v3), "(paper bound 284)")

    wit = "LLLLRLRRRRLRLLRRLLLLRRLLRRRRLLRRLRLLRLLRLRLLRRRRLLRLRRRRLRLLRRLLLLRRLLRRRRLLRRLRLLRLLRLRLL"
    wv = [1 if ch == 'R' else -1 for ch in wit]
    x = y = 0; q = 0; first = {}; last = {}; feas = True
    for t in wv:
        if (x, y) in last and last[(x, y)] == t: feas = False
        first.setdefault((x, y), t); last[(x, y)] = t
        q = (q + t) & 3; x += DXl[q]; y += DYl[q]
    seed = sum(1 for v in first.values() if v == -1)
    black_after = seed + sum(wv)
    legal_all = all(code(wv[i:i + 10]) in L10 for i in range(len(wv) - 9))
    print(f"witness: len {len(wv)}, R {wit.count('R')}, feasible {feas}, all factors legal {legal_all}, "
          f"seed {seed}, after {black_after}, D = {3*len(wv) - 26*(black_after - seed)}  (paper 90/44/28/26/322)")
