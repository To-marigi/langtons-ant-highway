"""Single-orbit trial recorder for the longest-transient dissection (paper3, exploratory, n = 1).
Run from the repository root (fate_confirm.tables reads PREREG_fate.md from the cwd):
  python paper3/dissect.py check   : code check against explore_frontier's records (5x5 configs)
  python paper3/dissect.py run     : record the three orbits (longest k=6, blank, median k=6) -> paper3/dissect_<name>.npz
Definitions follow explore_frontier.one (target runs, mines, C via d_ray_hole, cos, intervals) with these changes:
  no caps on the number of runs / intervals (overflow is checked), all target runs recorded (no T + 50 cut),
  every legal run reaching length 21 is logged with its entrance class, the census s is recomputed inline,
  and the first mine of each target run is located (position, last read, first visit, initial black cell index).
"""
import os, sys, json, time
import numpy as np
from numba import njit

sys.path.insert(0, os.getcwd())
from fate_confirm import tables
from explore_mines import main_words
from explore_hyp_geom import directions

MAIN = "."     # untracked data (read only)
OUT = "paper3"
G = 2048; RCAP = 20000; ACAP = 200000; ICAP = 200000; EXTRA = 1000; P = 104
NT = 28
# target-run columns
(T_J, T_BIRTH, T_T22, T_ABIRTH, T_A22, T_LEN, T_TEND, T_NMIS, T_FQ, T_FMREL, T_FMX, T_FMY, T_FMLAST, T_FMFIRST,
 T_FMINIT, T_COS, T_KHOLE, T_VX, T_VY, T_FAILX, T_FAILY, T_IVB, T_IV, T_NOLD, T_NEW, T_X22, T_Y22, T_D22) = range(NT)
# all-run columns: t_birth, class (0 target, 1 G off-path at 22, 2 B, 3 other known, 4 unknown), len_end, t_end, code
NA = 5


@njit(cache=True)
def one(bx, by, h, tstop, legal, gcodes, gwords, vdir, bcodes, kcodes,
        tr_, ntr, ar_, nar, ivt, iva, niv, xs, ys, cs, firstv, nfv, misc):
    o = G // 2
    g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64); firstt = np.full((G, G), -1, np.int64)
    stamp = np.zeros((G, G), np.int64); initid = np.full((G, G), -1, np.int64)
    for i in range(bx.size):
        g[o + by[i], o + bx[i]] = 1; initid[o + by[i], o + bx[i]] = i
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; hh = np.uint64(0); lastv = 8; slot = -1; aslot = -1; area = 0; area_s = 0
    Sx = 0.0; Sy = 0.0; sid = 0
    bx0 = -h; bx1 = h; by0 = -h; by1 = h; iv = 0; ivb = 0
    ivt[0] = 0; iva[0] = 0; niv[0] = 1
    rd = np.zeros(P, np.uint8); s_c = 0
    for t in range(tstop):
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        xs[t] = x; ys[t] = y; cs[t] = c
        # census s (1-based time t + 1), as ant_cpu.run_cells
        k1 = (t + 1) % P
        if (t + 1 > P and c != rd[k1]) or t + 1 == P: s_c = t + 1
        rd[k1] = c
        if lt < 0:
            ext = 0
            if x < bx0: bx0 = x; ext = 1
            elif x > bx1: bx1 = x; ext = 1
            if y < by0: by0 = y; ext += 1
            elif y > by1: by1 = y; ext += 1
            if ext > 0:
                iv += 1
                if iv < ivt.size: ivt[iv] = t; iva[iv] = area
                niv[0] = iv + 1
        if t == lastv + 1: slot = -1; aslot = -1; area_s = area; ivb = iv
        if lt < 0:
            area += 1; Sx += x; Sy += y; firstt[o + y, o + x] = t
            if nfv[0] < firstv.size: firstv[nfv[0]] = t
            nfv[0] += 1
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        hh = (hh << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            if not ill and l == 21:
                code = np.int64((hh >> np.uint64(1)) & mask)
                cls = 4
                j = np.searchsorted(gcodes, code)
                if j < gcodes.size and gcodes[j] == code:
                    cls = 0 if tr == gwords[j, 0] else 1
                else:
                    jb = np.searchsorted(bcodes, code)
                    if jb < bcodes.size and bcodes[jb] == code: cls = 2
                    else:
                        jk = np.searchsorted(kcodes, code)
                        if jk < kcodes.size and kcodes[jk] == code: cls = 3
                if nar[0] < ar_.shape[0]:
                    aslot = nar[0]
                    ar_[aslot, 0] = lastv + 1; ar_[aslot, 1] = cls; ar_[aslot, 2] = -1; ar_[aslot, 3] = -1; ar_[aslot, 4] = code
                nar[0] += 1
                if cls == 0:
                    if ntr[0] < tr_.shape[0]:
                        slot = ntr[0]
                        sid += 1; s0 = sid
                        px = x + DX[d]; py = y + DY[d]; pd = d
                        w0 = lastv - 8
                        n_mis = 0; fq = -1; n_old = 0; n_new = 0; fmrel = -1; fmx = 0; fmy = 0; fml = -2; fmf = -2; fmi = -1
                        for s in range(23, 115):
                            q = gwords[j, s - 22]
                            if stamp[o + py, o + px] != s0:
                                if lastt[o + py, o + px] < 0: n_new += 1
                                elif lastt[o + py, o + px] < w0: n_old += 1
                            if not (stamp[o + py, o + px] == s0 or lastt[o + py, o + px] >= w0):
                                letter = 1 if g[o + py, o + px] == 0 else 0
                                if letter != q:
                                    n_mis += 1
                                    if fq < 0:
                                        fq = q; fmrel = s; fmx = px; fmy = py
                                        fml = lastt[o + py, o + px]; fmf = firstt[o + py, o + px]; fmi = initid[o + py, o + px]
                            stamp[o + py, o + px] = s0
                            pd = (pd + 1) & 3 if q == 1 else (pd + 3) & 3
                            px += DX[pd]; py += DY[pd]
                        vx = vdir[j, 0]; vy = vdir[j, 1]
                        for _ in range(d):
                            tmp = vx; vx = -vy; vy = tmp
                        cx = Sx / area; cy = Sy / area
                        ux = cx - x; uy = cy - y; un = np.sqrt(ux * ux + uy * uy)
                        cosv = (vx * ux + vy * uy) / (un * np.sqrt(2.0)) if un > 1e-9 else 0.0
                        kk = 1
                        while kk < 64 and lastt[o + y + 2 * kk * vy, o + x + 2 * kk * vx] >= 0: kk += 1
                        r = tr_[slot]
                        r[0] = j; r[1] = lastv + 1; r[2] = t; r[3] = area_s; r[4] = area; r[5] = -1; r[6] = -1
                        r[7] = n_mis; r[8] = fq; r[9] = fmrel; r[10] = fmx; r[11] = fmy; r[12] = fml; r[13] = fmf; r[14] = fmi
                        r[15] = int(round(1000 * cosv)); r[16] = kk; r[17] = vx; r[18] = vy; r[19] = 0; r[20] = 0
                        r[21] = ivb; r[22] = iv; r[23] = n_old; r[24] = n_new; r[25] = x; r[26] = y; r[27] = d
                    ntr[0] += 1
            if aslot >= 0 and ar_[aslot, 2] == -1:
                if ill: ar_[aslot, 2] = l; ar_[aslot, 3] = t
                elif l == 113: ar_[aslot, 2] = 114; ar_[aslot, 3] = t
            if slot >= 0 and tr_[slot, 5] == -1:
                if ill: tr_[slot, 5] = l; tr_[slot, 6] = t; tr_[slot, 19] = x; tr_[slot, 20] = y
                elif l == 113: tr_[slot, 5] = 114; tr_[slot, 6] = t
            if ill:
                misc[0] = t           # last illegal window (lastv)
                lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 160 or abs(y) > o - 160: misc[1] = 1; return
    misc[2] = s_c; misc[3] = area; misc[4] = (bx1 - bx0 + 1 - (2 * h + 1)) + (by1 - by0 + 1 - (2 * h + 1)); misc[5] = iv


def record(bx, by, h, tstop):
    legal, good, bad, known = tables(); gcodes, gwords = main_words(); vdir = directions(gcodes, gwords)
    assert np.array_equal(np.sort(good), gcodes)
    tr_ = np.full((RCAP, NT), -2, np.int64); ntr = np.zeros(1, np.int64)
    ar_ = np.full((ACAP, NA), -2, np.int64); nar = np.zeros(1, np.int64)
    ivt = np.full(ICAP, -1, np.int64); iva = np.full(ICAP, -1, np.int64); niv = np.zeros(1, np.int64)
    xs = np.zeros(tstop, np.int16); ys = np.zeros(tstop, np.int16); cs = np.zeros(tstop, np.uint8)
    firstv = np.full(ICAP, -1, np.int64); nfv = np.zeros(1, np.int64); misc = np.zeros(8, np.int64)
    one(np.asarray(bx, np.int64), np.asarray(by, np.int64), h, tstop, legal, gcodes, gwords, vdir,
        np.sort(bad), np.sort(known), tr_, ntr, ar_, nar, ivt, iva, niv, xs, ys, cs, firstv, nfv, misc)
    over = dict(runs=int(ntr[0] > RCAP), allruns=int(nar[0] > ACAP), iv=int(niv[0] > ICAP), fv=int(nfv[0] > ICAP), edge=int(misc[1]))
    nt, na, ni, nf = (min(int(v[0]), c) for v, c in ((ntr, RCAP), (nar, ACAP), (niv, ICAP), (nfv, ICAP)))
    return dict(tr=tr_[:nt], ar=ar_[:na], ivt=ivt[:ni], iva=iva[:ni], xs=xs, ys=ys, cs=cs, firstv=firstv[:nf],
                lastv_final=int(misc[0]), s=int(misc[2]), A_end=int(misc[3]), bbox_identity=int(misc[4]), n_ext=int(misc[5]),
                over=over, gcodes=gcodes, gwords=gwords, bx=np.asarray(bx), by=np.asarray(by), h=h, tstop=tstop)


def check(n=300):
    """5x5 configs of explore_frontier_raw_200000_0.npz: compare shared columns of target runs with lastv+1 <= T+50."""
    z = np.load(f"{MAIN}/explore_frontier_raw_200000_0.npz"); R = z["rows"]; cf = z["cfg"][:n]; Ts = z["T"][:n]
    # explore_frontier row = [cfg, r0..r25]; shared: j, A_birth, len, n_mis, fq, cos, ivb, iv, khole, t_end, t_birth, n_old, n_new
    ef = {0: T_J, 1: T_ABIRTH, 2: T_LEN, 3: T_NMIS, 4: T_FQ, 5: T_COS, 16: T_IVB, 17: T_IV, 21: T_KHOLE, 22: T_TEND,
          23: T_BIRTH, 24: T_NOLD, 25: T_NEW}
    bad = 0; nrun = 0; s_bad = 0
    for i, (c, T) in enumerate(zip(cf, Ts)):
        cells = [b for b in range(25) if (int(c) >> b) & 1]
        bx = [b % 5 - 2 for b in cells]; by = [b // 5 - 2 for b in cells]
        r = record(bx, by, 2, int(T) + 700)
        mine = r["tr"][r["tr"][:, T_BIRTH] <= T + 50][:160]
        ref = R[R[:, 0] == c][:, 1:]
        ok = len(mine) == len(ref) and all(np.array_equal(mine[:, v], ref[:, k]) for k, v in ef.items())
        ok_iv = np.array_equal(r["ivt"][:min(len(r["ivt"]), 1024)], z["ivt"][i][:min(len(r["ivt"]), 1024)])
        if r["s"] - 103 != T: s_bad += 1
        nrun += len(ref)
        if not (ok and ok_iv): bad += 1; print("MISMATCH cfg", c, len(mine), len(ref), ok, ok_iv)
    print(f"check: {n} configs, {nrun} target runs, mismatching configs {bad}, s-103 != T in {s_bad}")
    return bad == 0 and s_bad == 0


def configs():
    out = json.load(open("sparse_m11_k6.json")); smp = np.load("sample_m11_k6.npy")
    from ant_sparse import unrank
    m, h = 11, 5
    def xy(cells): return [p % m - h for p in cells], [p // m - h for p in cells]
    med = int(np.median(smp[smp[:, 0] == 1, 1]))
    imed = int(np.nonzero((smp[:, 0] == 1) & (smp[:, 1] == med))[0].min())
    rmed = imed * out["sample_every"]; cmed = unrank(rmed, 6, m * m)
    return {"longest": dict(cells=out["argmax_cells"], rank=out["argmax_rank"], T=out["max_transient"], xy=xy(out["argmax_cells"])),
            "blank": dict(cells=[], rank=0, T=9978, xy=([], [])),
            "median": dict(cells=cmed, rank=rmed, T=med, xy=xy(cmed))}


def run():
    info = {}
    for name, c in configs().items():
        t0 = time.time(); bx, by = c["xy"]
        r = record(bx, by, 5, c["T"] + EXTRA)
        assert not any(r["over"].values()), r["over"]
        fn = f"{OUT}/dissect_{name}.npz"
        np.savez_compressed(fn + ".tmp.npz", **{k: v for k, v in r.items() if k != "over"}); os.replace(fn + ".tmp.npz", fn)
        info[name] = dict(cells=[int(v) for v in c["cells"]], rank=int(c["rank"]), T_census=int(c["T"]), T_recorder=r["s"] - 103,
                          lastv_final=r["lastv_final"], lastv_minus_T=r["lastv_final"] - int(c["T"]), target_runs=int(len(r["tr"])),
                          runs21=int(len(r["ar"])), bbox_identity=r["bbox_identity"] == r["n_ext"], over=r["over"],
                          seconds=round(time.time() - t0, 1))
        print(name, info[name], flush=True)
    json.dump(info, open(f"{OUT}/dissect_run.json", "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "check": sys.exit(0 if check(int(sys.argv[2]) if len(sys.argv) > 2 else 300) else 1)
    else: run()
