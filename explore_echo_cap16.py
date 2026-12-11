"""Exploratory (not preregistered), s5 sample: pass before Stage 2 of PREREG_echo.md.

Pass 0 per orbit lists the runs (t0 = lastv + 1 <= T + 50) that reach length 100, with entrance class (G 0, B 1,
other -1), A_birth and end length (failure length l, or 114).
Pass 1 re-runs the orbit and, at the start of each target run (entrance G or B, reached 100; before the read at t0):
  * baseline: simulates the orbit forward from t0 (undo log) up to H steps or until a run reaching 114 starts:
    t_cap - t0 (tau_base), end length of the run at t0 (must equal pass 0);
  * for Delta = 0..K: the cell read at lastv - Delta, if not re-read by lastv (lastt == lastv - Delta), is flipped and
    the orbit is simulated the same way: tau, end length of the perturbed run, first re-read step s_r of the flipped
    cell (s = t - lastv, -1 if none), and for tau == 0 whether the run stays legal to 400; the cell position relative to
    the ant at t0, rotated so that the heading before the read at t0 is forward (right, forward).
Usage: python explore_echo.py N [offset]   (first N orbits of the s5 sample; chunks of CH orbits, resumable)
"""
import sys, os, time
import numpy as np
from numba import njit, prange
from fate_confirm import tables, member

K = 60; H = 1_000_000; CAPR = 32; CAPT = 16; NCH = 256; GS = 1024; CH = 10_000
NV = 10  # per flip: delta, right, fwd, s_r, end, tau, l400, steps, edge, valid


@njit(cache=True)
def echo_sim(g, o, x, y, d, cd, lastv, t0, legal, fx, fy, lv0, ux, uy, H):
    """orbit from t0 on the current board until a run reaching 114 starts; undoes its writes.
    returns tau (-1 censored, -2 edge), end length of the run at t0, s_r, l400 flag (if tau == 0), steps"""
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    n = 0; t = t0; tau = -1; end0 = -1; sr = -1; l400 = -1; follow = False
    while n < H:
        c = g[o + y, o + x]
        if sr < 0 and x == fx and y == fy: sr = t - lv0
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; ux[n] = x; uy[n] = y; n += 1
        l = t - lastv - 1
        if not legal[cd]:
            if end0 < 0: end0 = l
            if follow: l400 = 0; break
            lastv = t
        else:
            if follow and l == 399: l400 = 1; break
            if l == 113 and not follow:
                tau = lastv + 1 - t0
                if end0 < 0: end0 = 114
                if tau == 0: follow = True
                else: break
        x += DX[d]; y += DY[d]; t += 1
        if abs(x) > o - 4 or abs(y) > o - 4: tau = -2; break
    for i in range(n - 1, -1, -1):
        g[o + uy[i], o + ux[i]] = 1 - g[o + uy[i], o + ux[i]]
    return tau, end0, sr, l400, n


@njit(cache=True)
def one(cfg, T, legal, good, bad, G, g, lastt, runs, nr, edge, tg, ntg, rec, px, py, ux, uy):
    o = G // 2
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    for ps in range(2):
        g[:, :] = 0; lastt[:, :] = -1
        for i in range(25):
            if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
        x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; area = 0; a_birth = 0; cl = -1; k = 0
        for t in range(T + 300):
            if t == lastv + 1: a_birth = area
            if ps == 1:
                while k < min(ntg[0], CAPT) and runs[tg[k], 0] < t: k += 1
                if k < min(ntg[0], CAPT) and runs[tg[k], 0] == t:
                    q = tg[k]
                    tau, e0, sr, l4, st = echo_sim(g, o, x, y, d, cd, lastv, t, legal, -10**9, -10**9, lastv, ux, uy, H)
                    runs[q, 5] = tau; runs[q, 6] = e0; runs[q, 7] = l4
                    for D in range(K + 1):
                        tt = lastv - D
                        r = rec[k, D]
                        r[0] = D; r[9] = 0
                        if tt < 0: continue
                        cx = px[tt & 127]; cy = py[tt & 127]
                        if lastt[o + cy, o + cx] != tt: continue
                        r[9] = 1
                        ddx = cx - x; ddy = cy - y
                        r[1] = ddx * DX[(d + 1) & 3] + ddy * DY[(d + 1) & 3]
                        r[2] = ddx * DX[d] + ddy * DY[d]
                        g[o + cy, o + cx] = 1 - g[o + cy, o + cx]
                        tau, e0, sr, l4, st = echo_sim(g, o, x, y, d, cd, lastv, t, legal, cx, cy, lastv, ux, uy, H)
                        g[o + cy, o + cx] = 1 - g[o + cy, o + cx]
                        r[3] = sr; r[4] = e0; r[5] = tau; r[6] = l4; r[7] = st; r[8] = 1 if tau == -2 else 0
            lt = lastt[o + y, o + x]; c = g[o + y, o + x]
            if lt < 0: area += 1
            px[t & 127] = x; py[t & 127] = y
            tr = 1 if c == 0 else 0
            cd = ((cd << 1) | tr) & 1023
            h = (h << np.uint64(1)) | np.uint64(tr)
            d = (d + 1) & 3 if c == 0 else (d + 3) & 3
            g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
            if t >= 9:
                ill = not legal[cd]
                l = t - lastv - 1
                if ps == 0:
                    if not ill and l == 21:
                        code = np.int64((h >> np.uint64(1)) & mask)
                        cl = 0 if member(code, good) else (1 if member(code, bad) else -1)
                    if not ill and l == 99 and lastv + 1 <= T + 50:
                        if nr[0] < CAPR:
                            s = nr[0]; runs[s, 0] = lastv + 1; runs[s, 1] = cl; runs[s, 2] = a_birth; runs[s, 3] = -1
                        nr[0] += 1
                    if not ill and l == 113 and nr[0] >= 1 and nr[0] <= CAPR and runs[nr[0] - 1, 0] == lastv + 1 \
                            and runs[nr[0] - 1, 3] < 0:
                        runs[nr[0] - 1, 3] = 114
                    if ill and nr[0] >= 1 and nr[0] <= CAPR and runs[nr[0] - 1, 0] == lastv + 1 and runs[nr[0] - 1, 3] < 0:
                        runs[nr[0] - 1, 3] = l
                if ill: lastv = t
            x += DX[d]; y += DY[d]
            if abs(x) > o - 4 or abs(y) > o - 4: edge[0] = 1; return
        if ps == 0:
            ntg[0] = 0
            for s in range(min(nr[0], CAPR)):
                if runs[s, 1] >= 0:
                    if ntg[0] < CAPT: tg[ntg[0]] = s
                    ntg[0] += 1
    return


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, good, bad, G, runs, nr, edge, tg, ntg, rec):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int32)
        px = np.zeros(128, np.int64); py = np.zeros(128, np.int64)
        ux = np.zeros(H, np.int32); uy = np.zeros(H, np.int32)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, good, bad, G, g, lastt, runs[i], nr[i], edge[i], tg[i], ntg[i], rec[i], px, py,
                ux, uy)


def simulate(cf, Ts):
    legal, good, bad, known = tables(); M = cf.size
    # runs: t0, cls, A_birth, l_end (pass 0), -, tau_base, l_end (replay), l400 (replay)
    runs = np.full((M, CAPR, 8), -9, np.int32); nr = np.zeros((M, 1), np.int64); edge = np.zeros((M, 1), np.int64)
    tg = np.zeros((M, CAPT), np.int64); ntg = np.zeros((M, 1), np.int64)
    rec = np.full((M, CAPT, K + 1, NV), -9, np.int32)
    batch(cf, Ts, legal, good, bad, GS, runs, nr, edge, tg, ntg, rec)
    return dict(runs=runs, nr=nr[:, 0], edge=edge[:, 0], tg=tg, ntg=ntg[:, 0], rec=rec)


def save_atomic(path, **z):
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, **z)
    os.replace(tmp, path)


if __name__ == "__main__":
    N = int(sys.argv[1]); off = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    T = np.load("trans_n5.npy").astype(np.int64)
    cf_all = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)
    for a in range(off, off + N, CH):
        b = min(a + CH, off + N); out = f"explore_echo_{a}_{b - a}.npz"
        if os.path.exists(out): print("skip", out, flush=True); continue
        cf = cf_all[a:b]; t1 = time.time(); z = simulate(cf, T[cf])
        save_atomic(out, cfg=cf, **z)
        print(f"{out}: {time.time() - t1:.0f}s; edge {int(z['edge'].sum())}, run overflow {int((z['nr'] > CAPR).sum())}, "
              f"targets {int(np.minimum(z['ntg'], CAPT).sum())}, target overflow {int((z['ntg'] > CAPT).sum())}", flush=True)
