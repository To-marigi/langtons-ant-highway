"""Exploratory (s5 sample, first N orbits): 'mines' ahead of a good-entrance run.
When a run with a G entrance reaches length 21 (the read at rel 22 is done), walk its main path (the entrance's unique
junction-free highway continuation, F§21) virtually over the current board for steps 23..114, without changing it.
A read on the main path is
  internal : the cell was read at rel >= -8 (by the run) or earlier on the virtual walk -> letter forced = main letter;
  external : otherwise. Its colour cannot change before the run reads it, as long as the run stays on the main path,
             so it is known now. A 'mine' is an external read whose current colour gives the wrong letter.
The run reaches 114 on the main path iff it has no mine; otherwise it leaves the main path at the first mine.
Recorded per run: area at the run start, l_end, number of external reads, of which visited / fresh, mines, of which
on visited cells / on fresh cells, first mine step, and the external reads' visited share before the first mine; split by
the required letter: R (the cell must be white) n, visited, mines; L (must be black) n, visited, mines on fresh / visited;
visited cells older than the recent track (previous read before rel -60) among R / L reads; the killing (first) mine's
required letter, visited flag and rel of its previous read; and whether the letter read at rel 22 equals the main path's.
"""
import sys, json, time
import numpy as np
from numba import njit, prange
from fate_confirm import tables
from ke_cert import standard_word

NCH = 256; CAP = 64


def main_words():
    W = "".join("R" if c == 1 else "L" for c in standard_word()); WW = W * 4
    T = json.load(open("entrance_tree.json", encoding="utf-8"))
    codes = []; words = []
    for k, v in T.items():
        if not k.startswith("G"): continue
        e = k.split()[1]; m = next(m for m in range(31) if e[m:] in WW)
        ws = [p["word_22_114"] for p in v["success"] if (e[m:] + p["word_22_114"]) in WW]
        assert len(ws) == 1
        codes.append(int(e.replace("R", "1").replace("L", "0"), 2)); words.append([1 if c == "R" else 0 for c in ws[0]])
    o = np.argsort(codes)
    return np.array(codes, np.int64)[o], np.array(words, np.int64)[o]


@njit(cache=True)
def one(cfg, T, legal, gcodes, gwords, G, g, lastt, stamp, sid, runs, nr):
    o = G // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; slot = -1; area = 0; area_s = 0
    for t in range(T + 300):
        if t == lastv + 1: slot = -1; area_s = area
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if lt < 0: area += 1
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21 and lastv + 1 <= T + 50:
                code = np.int64((h >> np.uint64(1)) & mask)
                j = np.searchsorted(gcodes, code)
                if j < gcodes.size and gcodes[j] == code and nr[0] < CAP:
                    slot = nr[0]; nr[0] += 1
                    sid[0] += 1; s0 = sid[0]
                    px = x + DX[d]; py = y + DY[d]; pd = d
                    w0 = lastv - 8
                    n_ext = 0; n_vis = 0; n_mis = 0; n_mis_f = 0; n_mis_v = 0; first = -1; vis_before = 0; ext_before = 0
                    nR = 0; nRv = 0; mR = 0; nL = 0; nLv = 0; mLf = 0; mLv = 0
                    nRo = 0; nLo = 0; fq = -1; fv = -1; frel = -999999; t0r = lastv + 1
                    for s in range(23, 115):
                        q = gwords[j, s - 22]
                        if stamp[o + py, o + px] == s0 or lastt[o + py, o + px] >= w0:
                            pass                                          # internal: forced = main letter
                        else:
                            n_ext += 1
                            vis = lastt[o + py, o + px] >= 0
                            if vis: n_vis += 1
                            letter = 1 if g[o + py, o + px] == 0 else 0
                            if q == 1:
                                nR += 1
                                if vis: nRv += 1
                                if vis and lastt[o + py, o + px] < lastv - 60: nRo += 1
                                if letter != q: mR += 1
                            else:
                                nL += 1
                                if vis: nLv += 1
                                if vis and lastt[o + py, o + px] < lastv - 60: nLo += 1
                                if letter != q:
                                    if vis: mLv += 1
                                    else: mLf += 1
                            if first < 0:
                                ext_before += 1
                                if vis: vis_before += 1
                            if letter != q:
                                n_mis += 1
                                if vis: n_mis_v += 1
                                else: n_mis_f += 1
                                if first < 0:
                                    first = s; fq = q; fv = 1 if vis else 0
                                    if vis: frel = lastt[o + py, o + px] - t0r
                        stamp[o + py, o + px] = s0
                        pd = (pd + 1) & 3 if q == 1 else (pd + 3) & 3
                        px += DX[pd]; py += DY[pd]
                    r = runs[slot]
                    r[0] = j; r[1] = area_s; r[2] = -1; r[3] = n_ext; r[4] = n_vis; r[5] = n_mis; r[6] = n_mis_v
                    r[7] = n_mis_f; r[8] = first; r[9] = ext_before; r[10] = vis_before
                    r[11] = nR; r[12] = nRv; r[13] = mR; r[14] = nL; r[15] = nLv; r[16] = mLf; r[17] = mLv
                    r[18] = nRo; r[19] = nLo; r[20] = fq; r[21] = fv; r[22] = frel; r[23] = 1 if tr == gwords[j, 0] else 0
            if slot >= 0 and runs[slot, 2] == -1:
                if ill: runs[slot, 2] = l
                elif l == 113: runs[slot, 2] = 114
            if ill: lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 160 or abs(y) > o - 160: return


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, gcodes, gwords, G, runs, nr):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64); stamp = np.zeros((G, G), np.int64)
        sid = np.zeros(1, np.int64)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, gcodes, gwords, G, g, lastt, stamp, sid, runs[i], nr[i])


if __name__ == "__main__":
    N = int(sys.argv[1])
    legal, good, bad, known = tables()
    gcodes, gwords = main_words()
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)[:N]
    runs = np.full((N, CAP, 24), -2, np.int64); nr = np.zeros((N, 1), np.int64)
    t0 = time.time(); batch(cf, T[cf], legal, gcodes, gwords, 1024, runs, nr)
    print(f"{N} orbits {time.time() - t0:.0f}s, max runs {int(nr.max())}, overflow {int((nr[:, 0] >= CAP).sum())}")
    np.savez_compressed(f"explore_mines_{N}.npz", cfg=cf, runs=runs, nr=nr[:, 0])
