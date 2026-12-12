"""paper3 measurements 1 and 2 (exploratory, DESIGN_color.md): visit counts and colour correlations of the debris.
Run from the repository root:
  python paper3/p3_color_rec.py m1 N        stage 1 (measurement 1), first N orbits of the s5 sample (seed 11)
  python paper3/p3_color_rec.py m2 N        stage 2 (measurement 2); needs paper3/p3_color_pb.json from p3_color_m1.py
Boards
  run board     : a target run (F§25: G entrance, reached length 21, start <= T + 50, letter at rel 22 = main letter)
                  right after its rel-22 read; as in F§23/F§24.  CAP runs per orbit (overflow counted).
  capture board : right after step t = T (trans_n5.npy).  One per orbit.  Its highway direction is
                  (x(T+104) - x(T), y(T+104) - y(T)) / 2, recorded as the sign product sxy.
Debris = visited cells outside the initial 5x5 box (the box cells' colour is initial colour XOR parity).
Validity: for every visited cell and every box cell, colour == initial colour XOR (visits mod 2): violations counted.
Run header (int64): 0 orbit 1 entrance j 2 explored cells at run start 3 l_end (114 success) 4 C (p + 2v never visited)
  5 visited in the 21x21 box around p 6 vx 7 vy 8 explored cells at the board 9 board time 10 violations
  11 unvisited black box cells
m1 record (int32): 0..63 n_k (k = 1..63, 64 = k >= 64) ; 64 + 3b + (0 n, 1 sum k, 2 black), b = first-visit age band ;
  79 + 2b + (0 n, 1 black), b = last-visit age band.   Bands: [0,100) [100,300) [300,1000) [1000,3000) [3000,inf).
m2 record (float64): [Delta (8), class (0 same pass |dt_last| <= W, 1 different), stat (7)], stat:
  n, sum a, sum b, sum ab, sum ra rb, sum ra^2, sum rb^2; a, b = black of the cell and of the cell + Delta;
  r = colour - pb[board type, last-visit band] (pooled black share from stage 1).
  Delta in the frame where the highway direction v is (+1, +1): lab Delta = (vx dx, vy dy).  On capture boards
  Delta is in the lab frame; (1,1)<->(1,-1) and (2,2)<->(2,-2) are swapped in the analysis when sxy = -1.
Chunks of CH orbits saved atomically (tmp + rename) and skipped on restart.
"""
import sys, os, time, json
import numpy as np
from numba import njit, prange
sys.path.insert(0, os.getcwd())
from fate_confirm import tables
from explore_mines import main_words
from explore_hyp_geom import directions

NCH = 256; CAP = 64; CH = 5000; W = 200; NREC1 = 89
DXS = np.array([1, 0, 1, 1, 2, 0, 2, 2], np.int64); DYS = np.array([0, 1, 1, -1, 0, 2, 2, -2], np.int64)
BANDS = np.array([100, 300, 1000, 3000], np.int64)
OUT = "paper3/p3_color"


@njit(cache=True)
def band(a, B):
    b = 0
    while b < 4 and a >= B[b]: b += 1
    return b


@njit(cache=True)
def snap(stage, t, o, g, cnt, firstt, lastt, init, lx, ly, nvis, vx, vy, B, DXS, DYS, pb, rec1, rec2):
    """statistics of the current board into rec1 (m1) or rec2 (m2); returns violations, unvisited black box cells"""
    viol = 0; ubb = 0
    for dy in range(-2, 3):
        for dx in range(-2, 3):
            c = g[o + dy, o + dx]
            if c != (init[o + dy, o + dx] ^ (cnt[o + dy, o + dx] & 1)): viol += 1
            if cnt[o + dy, o + dx] == 0 and c == 1: ubb += 1
    for i in range(nvis):
        X = lx[i]; Y = ly[i]
        c = g[o + Y, o + X]
        if c != (init[o + Y, o + X] ^ (cnt[o + Y, o + X] & 1)): viol += 1
        if abs(X) <= 2 and abs(Y) <= 2: continue
        if stage == 1:
            k = cnt[o + Y, o + X]
            rec1[min(k, 64) - 1] += 1
            bf = band(t - firstt[o + Y, o + X], B)
            rec1[64 + 3 * bf] += 1; rec1[64 + 3 * bf + 1] += k; rec1[64 + 3 * bf + 2] += c
            bl = band(t - lastt[o + Y, o + X], B)
            rec1[79 + 2 * bl] += 1; rec1[79 + 2 * bl + 1] += c
        else:
            ra = c - pb[band(t - lastt[o + Y, o + X], B)]
            for q in range(8):
                X2 = X + vx * DXS[q]; Y2 = Y + vy * DYS[q]
                if abs(X2) <= 2 and abs(Y2) <= 2: continue
                if cnt[o + Y2, o + X2] == 0: continue
                c2 = g[o + Y2, o + X2]
                cl = 0 if abs(lastt[o + Y, o + X] - lastt[o + Y2, o + X2]) <= 200 else 1
                rb = c2 - pb[band(t - lastt[o + Y2, o + X2], B)]
                rec2[q, cl, 0] += 1; rec2[q, cl, 1] += c; rec2[q, cl, 2] += c2; rec2[q, cl, 3] += c * c2
                rec2[q, cl, 4] += ra * rb; rec2[q, cl, 5] += ra * ra; rec2[q, cl, 6] += rb * rb
    return viol, ubb


@njit(cache=True)
def one(stage, cfg, T, legal, gcodes, gwords, vdir, G, g, cnt, firstt, lastt, init, lx, ly, B, DXS, DYS, pbr, pbc,
        head, r1, r2, ch, c1, c2, nr):
    o = G // 2
    g[:, :] = 0; cnt[:, :] = 0; lastt[:, :] = -1; firstt[:, :] = -1; init[:, :] = 0
    for i in range(25):
        if (cfg >> i) & 1:
            g[o + i // 5 - 2, o + i % 5 - 2] = 1; init[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; slot = -1; area = 0; area_s = 0; nvis = 0
    xT = 0; yT = 0
    for t in range(T + 300):
        if t == lastv + 1: slot = -1; area_s = area
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if lt < 0:
            area += 1; firstt[o + y, o + x] = t; lx[nvis] = x; ly[nvis] = y; nvis += 1
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t; cnt[o + y, o + x] += 1
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21 and lastv + 1 <= T + 50:
                code = np.int64((h >> np.uint64(1)) & mask)
                j = np.searchsorted(gcodes, code)
                if j < gcodes.size and gcodes[j] == code and tr == gwords[j, 0]:
                    if nr[0] < CAP:
                        slot = nr[0]
                        vx = vdir[j, 0]; vy = vdir[j, 1]
                        for _ in range(d):
                            tmp = vx; vx = -vy; vy = tmp
                        v21 = 0
                        for dy in range(-10, 11):
                            for dx in range(-10, 11):
                                if lastt[o + y + dy, o + x + dx] >= 0: v21 += 1
                        hd = head[slot]
                        hd[1] = j; hd[2] = area_s; hd[3] = -1
                        hd[4] = 1 if lastt[o + y + 2 * vy, o + x + 2 * vx] < 0 else 0
                        hd[5] = v21; hd[6] = vx; hd[7] = vy; hd[8] = area; hd[9] = t
                        viol, ubb = snap(stage, t, o, g, cnt, firstt, lastt, init, lx, ly, nvis, vx, vy, B, DXS, DYS,
                                         pbr, r1[slot], r2[slot])
                        hd[10] = viol; hd[11] = ubb
                    nr[0] += 1
            if slot >= 0 and head[slot, 3] == -1:
                if ill: head[slot, 3] = l
                elif l == 113: head[slot, 3] = 114
            if ill: lastv = t
        if t == T:
            viol, ubb = snap(stage, t, o, g, cnt, firstt, lastt, init, lx, ly, nvis, 1, 1, B, DXS, DYS, pbc, c1, c2)
            ch[1] = T; ch[2] = area; ch[3] = viol; ch[4] = ubb
            xT = x; yT = y          # position before the move of step T; the highway check uses the same convention
        if t == T + 104:
            ex = x - xT; ey = y - yT
            ch[5] = ex; ch[6] = ey
        x += DX[d]; y += DY[d]
        if abs(x) > o - 160 or abs(y) > o - 160:
            ch[7] = 1; return


@njit(parallel=True, cache=True)
def batch(stage, cfgs, Ts, legal, gcodes, gwords, vdir, G, B, DXS, DYS, pbr, pbc, head, r1, r2, ch, c1, c2, nr):
    for k in prange(NCH):
        g = np.zeros((G, G), np.uint8); cnt = np.zeros((G, G), np.int32); lastt = np.full((G, G), -1, np.int64)
        firstt = np.full((G, G), -1, np.int64); init = np.zeros((G, G), np.uint8)
        lx = np.zeros(G * G // 4, np.int64); ly = np.zeros(G * G // 4, np.int64)
        for i in range(k, cfgs.size, NCH):
            one(stage, cfgs[i], Ts[i], legal, gcodes, gwords, vdir, G, g, cnt, firstt, lastt, init, lx, ly, B, DXS, DYS,
                pbr, pbc, head[i], r1[i], r2[i], ch[i], c1[i], c2[i], nr[i])


if __name__ == "__main__":
    st = sys.argv[1]; N = int(sys.argv[2]); stage = 1 if st == "m1" else 2
    stop_after = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9      # for the kill/resume test
    legal, good, bad, known = tables()
    gcodes, gwords = main_words(); vdir = directions(gcodes, gwords)
    if stage == 2:
        P = json.load(open("paper3/p3_color_pb.json")); pbr = np.array(P["run"], float); pbc = np.array(P["capture"], float)
    else:
        pbr = np.zeros(5); pbc = np.zeros(5)
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:N]
    done = 0
    for c0 in range(0, N, CH):
        fn = f"{OUT}_{st}_{c0}.npz"
        if os.path.exists(fn): continue
        if done >= stop_after: print("stop (test)"); sys.exit(3)
        c = cf[c0:c0 + CH]; M = c.size
        head = np.full((M, CAP, 12), -2, np.int64)
        r1 = np.zeros((M, CAP, NREC1), np.int32) if stage == 1 else np.zeros((M, CAP, 1), np.int32)
        r2 = np.zeros((M, CAP, 8, 2, 7), np.float64) if stage == 2 else np.zeros((M, CAP, 1, 1, 1), np.float64)
        ch = np.zeros((M, 8), np.int64); c1 = np.zeros((M, NREC1), np.int32); c2 = np.zeros((M, 8, 2, 7), np.float64)
        nr = np.zeros((M, 1), np.int64)
        t0 = time.time()
        batch(stage, c, T[c], legal, gcodes, gwords, vdir, 1024, BANDS, DXS, DYS, pbr, pbc, head, r1, r2, ch, c1, c2, nr)
        keep = head[:, :, 1] >= 0
        orbs = np.arange(c0, c0 + M)
        head[:, :, 0] = orbs[:, None]
        ch[:, 0] = orbs
        out = dict(head=head[keep], ch=ch, c1=c1, c2=c2.astype(np.float32), overflow=int((nr[:, 0] > CAP).sum()))
        if stage == 1: out["r1"] = r1[keep]
        else: out["r2"] = r2[keep].astype(np.float32)
        tmp = fn + ".tmp.npz"
        np.savez_compressed(tmp, **out); os.replace(tmp, fn); done += 1
        print(f"{st} chunk {c0}: {M} orbits {time.time() - t0:.0f}s, runs {int(keep.sum())}, max {int(nr.max())}, "
              f"overflow {out['overflow']}, violations {int(head[keep][:, 10].sum() + ch[:, 3].sum())}, edge {int(ch[:, 7].sum())}",
              flush=True)
