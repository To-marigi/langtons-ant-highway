"""Orbit families of the 5x5 census (time-shifted coincidence of orbits).

The dynamics is reversible, so distinct configurations never share a state at the same time.
They can share an orbit with a time shift: configuration A, after t steps, may look exactly like
configuration B at time 0, up to translation and rotation (no reflection: a mirror swaps R and L).
Two configurations share an orbit iff they share any state; with reversibility that is equivalent
to "B's initial state appears in A's forward orbit" (or vice versa).

For every configuration A in the chosen set we run A forward to its transient end and, at each
time t >= 1 where all black cells lie in the 5x5 window around the ant, record the configuration
B obtained by rotating the heading to "up" and translating the ant to the centre. Edges A -> B at
shift t; families = connected components (union-find).
Consistency control: for each hit, trans[B] must equal trans[A] - t (transient = s - 103).

Conventions as in ant_cpu.py: headings 0=up,1=right,2=down,3=left; DX=[0,1,0,-1], DY=[-1,0,1,0];
white: turn right (d+1); bit i -> cell (i%5-2, i//5-2).
Usage: python orbit_family.py TMIN [maxhits_per_config]
"""
import sys, json, time
import numpy as np
from numba import njit, prange

N = 5; H = 2; G = 2048; O = G // 2


@njit(cache=True)
def canon(g, x, y, d):
    # rotate so heading d -> 0 using R(x,y) = (-y, x) applied (4-d)%4 times; R maps e(k) -> e(k+1)
    c = 0
    r = (4 - d) & 3
    for dy in range(-H, H + 1):
        for dx in range(-H, H + 1):
            if g[O + y + dy, O + x + dx]:
                rx = dx; ry = dy
                for _ in range(r):
                    t = rx; rx = -ry; ry = t
                c |= 1 << ((ry + H) * N + (rx + H))
    return c


@njit(cache=True)
def follow(cfg, tmax, out, maxhits):
    g = np.zeros((G, G), np.uint8)
    nb = 0
    for i in range(N * N):
        if (cfg >> i) & 1:
            g[O + i // N - H, O + i % N - H] = 1; nb += 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; nh = 0
    for t in range(1, tmax + 1):
        c = g[O + y, O + x]
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[O + y, O + x] = 1 - c
        nb += 1 if c == 0 else -1
        x += DX[d]; y += DY[d]
        if abs(x) > O - 8 or abs(y) > O - 8:
            return -nh - 1  # edge (should not happen)
        if nb <= N * N:
            k = 0
            for dy in range(-H, H + 1):
                for dx in range(-H, H + 1):
                    k += g[O + y + dy, O + x + dx]
            if k == nb and nh < maxhits:
                out[nh, 0] = t; out[nh, 1] = canon(g, x, y, d); nh += 1
    return nh


@njit(parallel=True, cache=True)
def run_all(cfgs, tmaxs, out, nhit, maxhits):
    for j in prange(cfgs.shape[0]):
        nhit[j] = follow(cfgs[j], tmaxs[j], out[j], maxhits)


def find(p, a):
    while p[a] != a:
        p[a] = p[p[a]]; a = p[a]
    return a


if __name__ == "__main__":
    tmin = int(sys.argv[1]); maxhits = int(sys.argv[2]) if len(sys.argv) > 2 else 256
    T = np.load("trans_n5.npy").astype(np.int64)
    sel = np.nonzero(T >= tmin)[0].astype(np.int64)
    print(f"configs with T >= {tmin}: {len(sel)}", flush=True)
    out = np.zeros((len(sel), maxhits, 2), np.int64); nhit = np.zeros(len(sel), np.int64)
    t0 = time.time()
    run_all(sel, T[sel] + 104, out, nhit, maxhits)
    print(f"followed in {time.time()-t0:.0f}s; edge aborts {int((nhit < 0).sum())}, "
          f"hit cap reached {int((nhit >= maxhits).sum())}", flush=True)
    # edges, consistency
    edges = []; bad = 0
    for j, a in enumerate(sel):
        for h in range(max(0, nhit[j])):
            t, b = int(out[j, h, 0]), int(out[j, h, 1])
            edges.append((int(a), b, t))
            if T[b] != T[a] - t: bad += 1
    print(f"hits {len(edges)}; transient-consistency violations (T[B] != T[A]-t): {bad}")
    # union-find over all touched configs
    nodes = sorted({a for a, _, _ in edges} | {b for _, b, _ in edges} | set(int(a) for a in sel))
    idx = {v: i for i, v in enumerate(nodes)}; p = list(range(len(nodes)))
    for a, b, _ in edges:
        ra, rb = find(p, idx[a]), find(p, idx[b])
        if ra != rb: p[ra] = rb
    fam = {}
    for v in nodes: fam.setdefault(find(p, idx[v]), []).append(v)
    selset = set(int(a) for a in sel)
    fams = []
    for members in fam.values():
        m_sel = [v for v in members if v in selset]
        if not m_sel: continue
        fams.append(dict(size_sel=len(m_sel), size_all=len(members), Tmax=int(max(T[v] for v in members)),
                         head=int(max(members, key=lambda v: T[v])),
                         Ts=sorted((int(T[v]) for v in m_sel), reverse=True)[:8]))
    fams.sort(key=lambda f: -f["Tmax"])
    sizes = np.array([f["size_sel"] for f in fams])
    print(f"families among the {len(sel)} selected configs: {len(fams)}; "
          f"singletons {int((sizes == 1).sum())}; largest {int(sizes.max())}; "
          f"mean size {sizes.mean():.2f}")
    for f in fams[:15]:
        print("  ", f)
    json.dump(dict(tmin=tmin, n_sel=len(sel), n_hits=len(edges), consistency_bad=bad,
                   n_families=len(fams), families=fams), open(f"orbit_family_T{tmin}.json", "w"), indent=0)
