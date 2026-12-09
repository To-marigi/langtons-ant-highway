"""CPU reference simulator for Langton's ant (LR) with a sound highway certificate.

Conventions (shared with the GPU kernel):
  headings 0=up,1=right,2=down,3=left ; DX=[0,1,0,-1], DY=[-1,0,1,0]
  white(0): turn right, black(1): turn left; flip the cell; step forward.
  Ant starts at (0,0) facing up. Config bit i -> cell (i%n - n//2, i//n - n//2).

Certificate at time t (s = time of the last read mismatch, read[u] = colour read at step u):
  (1) read[u] == read[u-104] for all u in (s, t]     (and t - s >= 104)
  (2) heading(t) == heading(t-104), pos(t)-pos(t-104) = (+-2,+-2)
  (3) Chebyshev distance from pos(t) to box B > 2W+2, where B = bbox(initial n x n box
      U all cells visited up to step s).
"""
import sys
import numpy as np
from numba import njit

P = 104
W = 12  # replaced after measuring (see measure_w)


@njit(cache=True)
def run(cfg, n, maxsteps, G, W):
    # returns (status, t_cert, x, y, d, transient_s); status 1=certified, 2=edge, 3=cap
    g = np.zeros((G, G), np.uint8)
    o = G // 2
    h = n // 2
    for i in range(n * n):
        if (cfg >> i) & 1:
            g[o + i // n - h, o + i % n - h] = 1
    DX = (0, 1, 0, -1)
    DY = (-1, 0, 1, 0)
    rd = np.zeros(P, np.uint8)
    hx = np.zeros(P, np.int64)
    hy = np.zeros(P, np.int64)
    hd = np.zeros(P, np.int64)
    x = 0; y = 0; d = 0
    minx = -h; maxx = n - 1 - h; miny = -h; maxy = n - 1 - h
    bminx = minx; bmaxx = maxx; bminy = miny; bmaxy = maxy
    s = 0
    for t in range(1, maxsteps + 1):
        # record state before step t (pos/heading at time t-1)
        k = t % P
        px = hx[k]; py = hy[k]; pd = hd[k]   # state at time t-1-104... (see below)
        c = g[o + y, o + x]
        if (t > P and c != rd[k]) or t == P:
            s = t
            bminx = minx; bmaxx = maxx; bminy = miny; bmaxy = maxy
        rd[k] = c
        if c == 0:
            d = (d + 1) & 3
        else:
            d = (d + 3) & 3
        g[o + y, o + x] = 1 - c
        x += DX[d]; y += DY[d]
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
        if abs(x) >= o - 1 or abs(y) >= o - 1:
            return 2, t, x, y, d, s
        # hx[k] holds the state at time t-104 (written 104 steps ago, after that step)
        if t > 2 * P and t - s >= P:
            ddx = x - px; ddy = y - py
            if d == pd and abs(ddx) == 2 and abs(ddy) == 2:
                cx = 0
                if x < bminx: cx = bminx - x
                elif x > bmaxx: cx = x - bmaxx
                cy = 0
                if y < bminy: cy = bminy - y
                elif y > bmaxy: cy = y - bmaxy
                sp = max(max(hx.max(), x) - min(hx.min(), x), max(hy.max(), y) - min(hy.min(), y))
                if max(cx, cy) > 2 * sp + 2:
                    return 1, t, x, y, d, s
        hx[k] = x; hy[k] = y; hd[k] = d
    return 3, maxsteps, x, y, d, s


@njit(cache=True)
def trace_positions(cfg, n, steps, G):
    g = np.zeros((G, G), np.uint8)
    o = G // 2
    h = n // 2
    for i in range(n * n):
        if (cfg >> i) & 1:
            g[o + i // n - h, o + i % n - h] = 1
    DX = (0, 1, 0, -1)
    DY = (-1, 0, 1, 0)
    xs = np.zeros(steps + 1, np.int64); ys = np.zeros(steps + 1, np.int64)
    x = 0; y = 0; d = 0
    for t in range(1, steps + 1):
        c = g[o + y, o + x]
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        x += DX[d]; y += DY[d]
        xs[t] = x; ys[t] = y
    return xs, ys


def measure_w():
    xs, ys = trace_positions(0, 1, 30000, 2048)
    # positions visited during one period starting at time t: xs[t..t+104]
    spread = 0
    for t in range(20000, 20000 + 5 * P):
        sx = xs[t:t + P + 1]; sy = ys[t:t + P + 1]
        spread = max(spread, sx.max() - sx.min(), sy.max() - sy.min())
    return int(spread)


if __name__ == "__main__":
    w = measure_w()
    print("measured W (max Chebyshev spread in one period) =", w)
    st = run(0, 1, 10**6, 2048, w)
    print("all-white:", st)


@njit(cache=True)
def run_cells(xs, ys, h, maxsteps, G, W):
    """Like run(), but black cells given as coordinate arrays; initial box is [-h,h]^2."""
    g = np.zeros((G, G), np.uint8)
    o = G // 2
    for i in range(xs.size):
        g[o + ys[i], o + xs[i]] = 1
    DX = (0, 1, 0, -1)
    DY = (-1, 0, 1, 0)
    rd = np.zeros(P, np.uint8)
    hx = np.zeros(P, np.int64); hy = np.zeros(P, np.int64); hd = np.zeros(P, np.int64)
    x = 0; y = 0; d = 0
    minx = -h; maxx = h; miny = -h; maxy = h
    bminx = minx; bmaxx = maxx; bminy = miny; bmaxy = maxy
    s = 0
    for t in range(1, maxsteps + 1):
        k = t % P
        px = hx[k]; py = hy[k]; pd = hd[k]
        c = g[o + y, o + x]
        if (t > P and c != rd[k]) or t == P:
            s = t
            bminx = minx; bmaxx = maxx; bminy = miny; bmaxy = maxy
        rd[k] = c
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        x += DX[d]; y += DY[d]
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
        if abs(x) >= o - 1 or abs(y) >= o - 1:
            return 2, t, x, y, d, s
        if t > 2 * P and t - s >= P:
            ddx = x - px; ddy = y - py
            if d == pd and abs(ddx) == 2 and abs(ddy) == 2:
                cx = 0
                if x < bminx: cx = bminx - x
                elif x > bmaxx: cx = x - bmaxx
                cy = 0
                if y < bminy: cy = bminy - y
                elif y > bmaxy: cy = y - bmaxy
                sp = max(max(hx.max(), x) - min(hx.min(), x), max(hy.max(), y) - min(hy.min(), y))
                if max(cx, cy) > 2 * sp + 2:
                    return 1, t, x, y, d, s
        hx[k] = x; hy[k] = y; hd[k] = d
    return 3, maxsteps, x, y, d, s
