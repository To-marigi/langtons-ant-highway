"""CPU reference for ant_exit.py: ant_cpu.run with the square placed as in PREREG_box6_exit0.md
(ant just above column `col` of the top row). Certificate and step count are unchanged."""
import numpy as np
from numba import njit

P = 104


@njit(cache=True)
def run_exit(cfg, n, col, maxsteps, G):
    # the ant starts at (0, 0) facing up; cell (cx, cy) of the square (cy north) is at (cx - col, n - cy)
    # returns (status, t_cert, x, y, d, transient_s); status 1=certified, 2=edge, 3=cap
    g = np.zeros((G, G), np.uint8)
    o = G // 2
    for i in range(n * n):
        if (cfg >> i) & 1:
            g[o + n - i // n, o + i % n - col] = 1
    DX = (0, 1, 0, -1)
    DY = (-1, 0, 1, 0)
    rd = np.zeros(P, np.uint8)
    hx = np.zeros(P, np.int64)
    hy = np.zeros(P, np.int64)
    hd = np.zeros(P, np.int64)
    x = 0; y = 0; d = 0
    minx = -col; maxx = n - 1 - col; miny = 0; maxy = n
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
