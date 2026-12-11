"""Exploratory (not preregistered): ensembles that may reach explored areas A of tens of thousands.
Initial board: an L x L box centred on the ant (each cell black with probability rho), white outside.
No precomputed T: captured when a legal run reaches length LCAP; stopped at TMAX steps otherwise.
Per target run (good entrance, length 21, letter at rel 22 on the main path; as F§25) with A_birth >= AMIN records:
  A_birth, final length (114 = success), #mines on the main path, p + 2v visited (C = not visited), outward (cos <= 0),
  whether the ant at the rel-22 read is outside the initial box (white-plane debris only near it?), orbit index.
  python explore_bigbox2.py <name> <L> <rho> <n> [seed]
"""
import sys, time
import numpy as np
from numba import njit, prange
from fate_confirm import tables
from explore_mines import main_words
from explore_hyp_geom import directions

LCAP = 2000; TMAX = 40_000_000; G = 2048; NCH = 48; CAP = 4000; AMIN = 2000


@njit(cache=True)
def one(board, L, legal, gcodes, gwords, vdir, g, lastt, stamp, sid, runs, nr, out):
    o = G // 2; h0 = L // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(L):
        for j in range(L):
            g[o + i - h0, o + j - h0] = board[i, j]
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; area = 0; area_s = 0; slot = -1
    Sx = 0.0; Sy = 0.0
    for t in range(TMAX):
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if t == lastv + 1: area_s = area; slot = -1
        if lt < 0: area += 1; Sx += x; Sy += y
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21 and area_s >= AMIN:
                code = np.int64((h >> np.uint64(1)) & mask)
                j = np.searchsorted(gcodes, code)
                if j < gcodes.size and gcodes[j] == code and tr == gwords[j, 0] and nr[0] < CAP:
                    slot = nr[0]; nr[0] += 1
                    vx = vdir[j, 0]; vy = vdir[j, 1]
                    for _ in range(d):
                        tmp = vx; vx = -vy; vy = tmp
                    sid[0] += 1; s0 = sid[0]
                    px = x + DX[d]; py = y + DY[d]; pd = d; w0 = lastv - 8; n_mis = 0
                    for s in range(23, 115):
                        q = gwords[j, s - 22]
                        if not (stamp[o + py, o + px] == s0 or lastt[o + py, o + px] >= w0):
                            letter = 1 if g[o + py, o + px] == 0 else 0
                            if letter != q: n_mis += 1
                        stamp[o + py, o + px] = s0
                        pd = (pd + 1) & 3 if q == 1 else (pd + 3) & 3
                        px += DX[pd]; py += DY[pd]
                    cx = Sx / area; cy = Sy / area; ux = cx - x; uy = cy - y
                    r = runs[slot]
                    r[0] = j; r[1] = area_s; r[2] = -1; r[3] = n_mis
                    r[4] = 1 if lastt[o + y + 2 * vy, o + x + 2 * vx] >= 0 else 0
                    r[5] = 1 if vx * ux + vy * uy <= 0 else 0
                    r[6] = 1 if (abs(x) > h0 or abs(y) > h0) else 0
            if slot >= 0 and runs[slot, 2] == -1:
                if ill: runs[slot, 2] = l
                elif l == 113: runs[slot, 2] = 114
            if ill: lastv = t
            elif l >= LCAP:
                out[0] = lastv + 1; out[1] = area_s; out[2] = 1; return
        x += DX[d]; y += DY[d]
        if abs(x) > o - 200 or abs(y) > o - 200:
            out[0] = t; out[1] = area; out[2] = -1; return
    out[0] = TMAX; out[1] = area; out[2] = 0


@njit(parallel=True, cache=True)
def batch(boards, L, legal, gcodes, gwords, vdir, runs, nr, out):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int32); stamp = np.zeros((G, G), np.int32)
        sid = np.zeros(1, np.int32)
        for i in range(ch, boards.shape[0], NCH):
            one(boards[i], L, legal, gcodes, gwords, vdir, g, lastt, stamp, sid, runs[i], nr[i], out[i])


def simulate(L, rho, n, seed):
    legal, good, bad, known = tables(); gcodes, gwords = main_words(); vdir = directions(gcodes, gwords)
    rng = np.random.default_rng(seed)
    B = (rng.random((n, L, L)) < rho).astype(np.uint8)
    runs = np.full((n, CAP, 7), -2, np.int32); nr = np.zeros((n, 1), np.int64); out = np.zeros((n, 3), np.int64)
    batch(B, L, legal, gcodes, gwords, vdir, runs, nr, out)
    oi, si = np.nonzero(runs[:, :, 0] >= 0)
    return np.column_stack([oi, runs[oi, si]]), out, int((nr[:, 0] > CAP).sum())


def report(name, rows, out, over, log):
    cap = out[:, 2] == 1; A = rows[:, 2]; s = rows[:, 3] == 114; C = rows[:, 5] == 0
    log(f"{name}: orbits {len(out)} captured {cap.sum()} TMAX {(out[:, 2] == 0).sum()} edge {(out[:, 2] == -1).sum()} overflow {over} | "
        f"T median {np.median(out[cap, 0]):.0f} | A_cap pct(10,50,90) {np.percentile(out[cap, 1], [10, 50, 90]).astype(int).tolist()} max {out[cap, 1].max()}")
    for a, b in ((2000, 6000), (6000, 10000), (10000, 20000), (20000, 40000), (40000, 10 ** 9)):
        m = (A >= a) & (A < b)
        if m.sum() == 0: continue
        log(f"   A [{a},{b}): runs {m.sum()} orbits {np.unique(rows[m, 0]).size} success {s[m].mean():.4f} | C share {C[m].mean():.3f} "
            f"succ|C {s[m & C].mean() if (m & C).any() else float('nan'):.4f} succ|notC {s[m & ~C].mean() if (m & ~C).any() else float('nan'):.4f} | "
            f"zero-mine {(rows[m, 4] == 0).mean():.3f} outside box {(rows[m, 7] == 1).mean():.3f}")


if __name__ == "__main__":
    name, L, rho, n = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 4242
    f = open("explore_bigbox2.log", "a", encoding="utf-8")
    def log(t): print(t, flush=True); f.write(t + "\n"); f.flush()
    t0 = time.time(); rows, out, over = simulate(L, rho, n, seed)
    np.savez_compressed(f"explore_bigbox2_{name}.npz", rows=rows, out=out)
    report(f"{name} (L={L}, rho={rho}, seed={seed}, {time.time() - t0:.0f}s)", rows, out, over, log)
