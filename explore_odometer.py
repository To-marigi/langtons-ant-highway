"""v2 Part 4: odometer checks (a), (b1), (b2) on reconstructed orbits (VERIFY_v2_spec.md).
Orbits: first 2,000 configurations of the s5 sample (default_rng(11) over the 5x5 census), simulated t = 0 .. T+208.
Conventions: v(x) = departures from x; the colour flips at departure; arrivals a(x) exclude the start at t = 0.
"""
import numpy as np
from numba import njit

LOG = open("explore_odometer.log", "w", encoding="utf-8")
def log(s=""):
    print(s); LOG.write(s + "\n"); LOG.flush()

G = 1024; O = 512
DX = np.array([0, 1, 0, -1]); DY = np.array([-1, 0, 1, 0])


@njit(cache=True)
def simulate(cfg, tend, init, grid, dep, arr, px, py, pd, key, wkey):
    # init/grid/dep/arr are G x G and assumed clean on entry (caller resets)
    for i in range(25):
        if (cfg >> i) & 1:
            init[O + i // 5 - 2, O + i % 5 - 2] = 1
            grid[O + i // 5 - 2, O + i % 5 - 2] = 1
    x = 0; y = 0; d = 0
    for t in range(tend):
        # loop key before the move at time t: position, heading, 5x5 window
        w = 0
        if wkey:
            for dy in range(-2, 3):
                for dx in range(-2, 3):
                    w = (w << 1) | grid[O + y + dy, O + x + dx]
            key[t] = w | (np.int64(d) << 25) | (np.int64(x + 4096) << 27) | (np.int64(y + 4096) << 40)
        c = grid[O + y, O + x]
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        grid[O + y, O + x] = 1 - c
        dep[O + y, O + x] += 1
        px[t] = x; py[t] = y; pd[t] = d
        if d == 0: y -= 1
        elif d == 1: x += 1
        elif d == 2: y += 1
        else: x -= 1
        arr[O + y, O + x] += 1
        if abs(x) > O - 4 or abs(y) > O - 4:
            return -1, x, y
    return 0, x, y


@njit(cache=True)
def reduced_walk(cell_of_step, step_dir, start_ptr, nent, removed, init_col, cell_x, cell_y, cell_index_grid, tend):
    """Follow the reduced stacks from the origin. Returns (steps, endpoint cell, all_consumed, first_inconsistent_step)."""
    ncell = nent.shape[0]
    ptr = np.zeros(ncell, np.int64)      # position inside the original stack (skipping removed)
    used = np.zeros(ncell, np.int64)     # departures made in the reduced walk
    x = 0; y = 0; h = 0; steps = 0; first_bad = -1
    while True:
        ci = cell_index_grid[O + y, O + x]
        if ci < 0: break
        # advance pointer past removed entries
        while ptr[ci] < nent[ci] and removed[start_ptr[ci] + ptr[ci]]:
            ptr[ci] += 1
        if ptr[ci] >= nent[ci]: break
        dirn = step_dir[start_ptr[ci] + ptr[ci]]
        col = init_col[ci] ^ (used[ci] & 1)
        req = (h + 1) & 3 if col == 0 else (h + 3) & 3
        if dirn != req and first_bad < 0: first_bad = steps
        h = dirn; ptr[ci] += 1; used[ci] += 1; steps += 1
        if dirn == 0: y -= 1
        elif dirn == 1: x += 1
        elif dirn == 2: y += 1
        else: x -= 1
        if steps > 2 * tend: break
    allc = True
    for ci in range(ncell):
        p = ptr[ci]
        while p < nent[ci] and removed[start_ptr[ci] + p]: p += 1
        if p < nent[ci]: allc = False
    return steps, x, y, allc, first_bad


def main():
    T = np.load("release/large/trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:2000]
    rng = np.random.default_rng(20261210)
    init = np.zeros((G, G), np.uint8); grid = np.zeros((G, G), np.uint8)
    dep = np.zeros((G, G), np.int64); arr = np.zeros((G, G), np.int64)
    a_bad = 0; a_col_bad = 0; edge = 0
    b1_found = 0; b1_board_equal_full = 0; b1_revert_equal = 0; b1_checked = 0; b1_gaps = []
    b2 = {2: dict(n=0, cor5=0, consistent=0, delay=[], same_dir=0), 4: dict(n=0, cor5=0, consistent=0, delay=[], same_dir=0)}
    for oi, c in enumerate(cf):
        tend = int(T[c]) + 208
        px = np.zeros(tend, np.int64); py = np.zeros(tend, np.int64); pd = np.zeros(tend, np.int64); key = np.zeros(tend, np.int64)
        init[:] = 0; grid[:] = 0; dep[:] = 0; arr[:] = 0
        st, xe, ye = simulate(c, tend, init, grid, dep, arr, px, py, pd, key, True)
        if st < 0: edge += 1; continue
        # ---- (a)
        net = dep - arr
        exp = np.zeros_like(net); exp[O, O] += 1; exp[O + ye, O + xe] -= 1
        a_bad += int((net != exp).any())
        a_col_bad += int(((init ^ (dep & 1).astype(np.uint8)) != grid).any())
        # ---- (b1): first loop with t1 < t2 <= T, t2 - t1 <= 5000
        kT = key[:int(T[c]) + 1]
        order = np.argsort(kT, kind="stable"); ks = kT[order]
        same = np.where(ks[1:] == ks[:-1])[0]
        best = None
        for j in same:
            t1, t2 = order[j], order[j + 1]
            if 0 < t2 - t1 <= 5000 and (best is None or t2 < best[1]): best = (t1, t2)
        if best is not None:
            b1_found += 1; t1, t2 = best; b1_gaps.append(t2 - t1)
            if b1_checked < 300:
                b1_checked += 1
                g1 = np.zeros((G, G), np.uint8); g2 = np.zeros((G, G), np.uint8)
                i1 = np.zeros((G, G), np.uint8); d1 = np.zeros((G, G), np.int64); r1 = np.zeros((G, G), np.int64)
                z = np.zeros(1, np.int64)
                simulate(c, int(t1), i1, g1, d1, r1, np.zeros(t1 + 1, np.int64), np.zeros(t1 + 1, np.int64), np.zeros(t1 + 1, np.int64), z, False)
                i2 = np.zeros((G, G), np.uint8); d2 = np.zeros((G, G), np.int64); r2 = np.zeros((G, G), np.int64)
                simulate(c, int(t2), i2, g2, d2, r2, np.zeros(t2 + 1, np.int64), np.zeros(t2 + 1, np.int64), np.zeros(t2 + 1, np.int64), z, False)
                b1_board_equal_full += int((g1 == g2).all())
                odd = ((d2 - d1) & 1).astype(bool)          # cells departed an odd number of times during the loop
                rev = g2.copy(); rev[odd] = g1[odd]
                b1_revert_equal += int((rev == g1).all())
        # ---- (b2): stacks
        if oi < 2000:
            cells = px * 4096 + py
            uc, inv = np.unique(cells, return_inverse=True)
            ncell = len(uc)
            order = np.argsort(inv, kind="stable")       # steps grouped by cell, in time order
            step_dir = pd[order]
            nent = np.bincount(inv, minlength=ncell); start_ptr = np.concatenate([[0], np.cumsum(nent)[:-1]])
            pos_in_stack = np.empty(tend, np.int64); pos_in_stack[order] = np.arange(tend) - np.repeat(start_ptr, nent)
            cx = px[order][start_ptr]; cy = py[order][start_ptr]   # coordinates of each stack's cell
            cig = -np.ones((G, G), np.int64); cig[O + cy, O + cx] = np.arange(ncell)
            init_col = init[O + cy, O + cx].astype(np.int64)
            notlast = pos_in_stack < (nent[inv] - 1)
            # index: per cell and direction, the steps departing that way and not last
            for L in (2, 4):
                got = 0; tries = 0
                while got < 20 and tries < 400:
                    tries += 1
                    s0 = int(rng.integers(tend))
                    if not notlast[s0]: continue
                    x0, y0, e = px[s0], py[s0], pd[s0]
                    if L == 2:
                        path = [(x0, y0, e), (x0 + DX[e], y0 + DY[e], (e + 2) & 3)]
                    else:
                        turn = 1 if rng.random() < 0.5 else 3
                        e1 = (e + turn) & 3; e2 = (e + 2) & 3; e3 = (e1 + 2) & 3
                        x1, y1 = x0 + DX[e], y0 + DY[e]; x2, y2 = x1 + DX[e1], y1 + DY[e1]; x3, y3 = x2 + DX[e2], y2 + DY[e2]
                        path = [(x0, y0, e), (x1, y1, e1), (x2, y2, e2), (x3, y3, e3)]
                    chosen = [s0]; ok = True
                    for (xx, yy, ee) in path[1:]:
                        if not (0 <= O + yy < G and 0 <= O + xx < G) or cig[O + yy, O + xx] < 0: ok = False; break
                        cand = np.where((px == xx) & (py == yy) & (pd == ee) & notlast)[0]
                        if len(cand) == 0: ok = False; break
                        chosen.append(int(rng.choice(cand)))
                    if not ok: continue
                    got += 1
                    removed = np.zeros(tend, np.bool_)
                    for s in chosen: removed[start_ptr[inv[s]] + pos_in_stack[s]] = True
                    steps, xr, yr, allc, fb = reduced_walk(inv, step_dir, start_ptr, nent, removed, init_col, cx, cy, cig, tend)
                    R = b2[L]; R["n"] += 1
                    R["cor5"] += int(allc and xr == xe and yr == ye and steps == tend - L)
                    tau1 = min(chosen)
                    if fb < 0: R["consistent"] += 1
                    else: R["delay"].append(fb - tau1)
        if (oi + 1) % 250 == 0:
            log(f"  ... {oi + 1} orbits")
    n = len(cf) - edge
    log(f"orbits: {len(cf)} (grid-edge exits {edge}), reconstructed data (no stored trajectories)")
    log(f"\n(a) flow conservation v - a = [start] - [current]: violations {a_bad} / {n};  colour = init XOR (v mod 2): violations {a_col_bad} / {n}")
    log(f"\n(b1) orbits with a loop (same position, heading, 5x5 window; t1<t2<=T; t2-t1<=5000): {b1_found} / {n}")
    if b1_gaps:
        g = np.array(b1_gaps); log(f"     loop length t2-t1: min {g.min()} median {np.median(g):.0f} max {g.max()}; multiple of 4: {(g % 4 == 0).mean():.4f}")
    log(f"     checked {b1_checked}: full board equal at t1 and t2: {b1_board_equal_full}; naive removal (revert odd-departure cells to t1) gives exactly the t1 board: {b1_revert_equal}")
    for L in (2, 4):
        R = b2[L]; d = np.array(R["delay"]) if R["delay"] else np.array([-1])
        log(f"\n(b2) cycle length {L}: n = {R['n']}")
        log(f"     stack model, Cor. 5 (all entries used, same endpoint, length tend-{L}): {R['cor5']} / {R['n']}")
        log(f"     ant-consistent to the end: {R['consistent']} / {R['n']}")
        log(f"     first inconsistency - time of first removed entry: min {d.min()} median {np.median(d):.0f} max {d.max()}; share == 0: {(d == 0).mean():.4f}; share <= 10: {(d <= 10).mean():.4f}")


if __name__ == "__main__":
    main()
