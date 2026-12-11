"""PREREG_direction.md: highway direction vs debris, and the good-entrance drift.
  python direction_confirm.py check     : code check on the s5 sample (seed 11, 200,000 configurations); no verdict
  python direction_confirm.py run [L]   : judged run, seed 20261219, 1,000,000 configurations in chunks of 100,000
                                          (with L: compute at most L missing chunks and stop, for the kill / resume test)
  python direction_confirm.py sample    : only reproduce the samples and check the family exclusion (no simulation)
Target runs: G entrance (frozen list), reached length 21, start lastv + 1 <= T + 50, letter at rel 22 equal to the main
path's.  Measured right after the rel-22 read.  The recorder is explore_hyp_geom.py's, with a cap of 160 runs per
orbit, a run to T + 700, the board-frame highway direction v, and the direction check for every run reaching 114.
Columns of a run row:
  0 entrance index  1 A_birth  2 l_end  3 #mines  4 required letter of the first mine (-1 none)  5 inward cos (x1000)
  6 dist ant->centroid / Rg (x1000)  7 visited in the forward 15x15 box  8 visited in the backward 15x15 box
  9 perimeter  10 visited in the 21x21 box  11 Rg (x1000)  12 vx  13 vy (board frame, +-1)
  14 direction check: -1 run did not reach 114, 1 match, 0 mismatch, 2 unresolved (orbit ended), 3 overwritten
  15 1 if an illegal window occurred after the run reached 114 (the run reached 114 but was not captured), else 0
Validity (PREREG_direction.md, pre-measurement addendum): the direction check must be 1 for every captured run
(reached 114, column 15 = 0); runs that reached 114 and failed later are reported, not judged.
"""
import json, os, sys, time
import numpy as np
from numba import njit, prange
from fate_confirm import tables
from explore_mines import main_words
from explore_hyp_geom import directions
from geom_confirm import verdict

SEED = 20261219; M_RUN = 1_000_000; CS = 100_000; RAW = "direction_confirm_raw"
NCH = 256; CAP = 160; NC = 16; EXTRA = 700
EXC = "RLLRLLRRRRLLRLLRRRRLLRRRRLLRLR"
BINS = [1000, 1500, 2000, 3000, 6000]


@njit(cache=True)
def one(cfg, T, legal, gcodes, gwords, vdir, G, g, lastt, stamp, sid, runs, nr, edge):
    o = G // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    mask = np.uint64((1 << 30) - 1)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; slot = -1; area = 0; area_s = 0
    Sx = 0.0; Sy = 0.0; Sxx = 0.0; Syy = 0.0; per = 0
    pend = -1; pt0 = -1; p2x = 0; p2y = 0; last114 = -1
    for t in range(T + EXTRA):
        if pend >= 0:
            if t == pt0 + 200: p2x = x; p2y = y
            elif t == pt0 + 616:
                sx = 1 if x > p2x else (-1 if x < p2x else 0); sy = 1 if y > p2y else (-1 if y < p2y else 0)
                runs[pend, 14] = 1 if (sx == runs[pend, 12] and sy == runs[pend, 13]) else 0
                pend = -1
        if t == lastv + 1: slot = -1; area_s = area
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if lt < 0:
            area += 1; Sx += x; Sy += y; Sxx += x * x; Syy += y * y
            nb = 0
            for k in range(4):
                if lastt[o + y + DY[k], o + x + DX[k]] >= 0: nb += 1
            per += 4 - 2 * nb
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
                if j < gcodes.size and gcodes[j] == code and tr == gwords[j, 0]:
                    if nr[0] < CAP:
                        slot = nr[0]
                        sid[0] += 1; s0 = sid[0]
                        px = x + DX[d]; py = y + DY[d]; pd = d
                        w0 = lastv - 8
                        n_mis = 0; fq = -1
                        for s in range(23, 115):
                            q = gwords[j, s - 22]
                            if not (stamp[o + py, o + px] == s0 or lastt[o + py, o + px] >= w0):
                                letter = 1 if g[o + py, o + px] == 0 else 0
                                if letter != q:
                                    n_mis += 1
                                    if fq < 0: fq = q
                            stamp[o + py, o + px] = s0
                            pd = (pd + 1) & 3 if q == 1 else (pd + 3) & 3
                            px += DX[pd]; py += DY[pd]
                        vx = vdir[j, 0]; vy = vdir[j, 1]
                        for _ in range(d):
                            tmp = vx; vx = -vy; vy = tmp
                        cx = Sx / area; cy = Sy / area
                        rg = np.sqrt(max(Sxx / area - cx * cx + Syy / area - cy * cy, 1e-9))
                        ux = cx - x; uy = cy - y; un = np.sqrt(ux * ux + uy * uy)
                        cosv = (vx * ux + vy * uy) / (un * np.sqrt(2.0)) if un > 1e-9 else 0.0
                        fa = 0; ba = 0
                        for dy in range(-7, 8):
                            for dx in range(-7, 8):
                                if lastt[o + y + 7 * vy + dy, o + x + 7 * vx + dx] >= 0: fa += 1
                                if lastt[o + y - 7 * vy + dy, o + x - 7 * vx + dx] >= 0: ba += 1
                        v21 = 0
                        for dy in range(-10, 11):
                            for dx in range(-10, 11):
                                if lastt[o + y + dy, o + x + dx] >= 0: v21 += 1
                        r = runs[slot]
                        r[0] = j; r[1] = area_s; r[2] = -1; r[3] = n_mis; r[4] = fq
                        r[5] = int(round(1000 * cosv)); r[6] = int(round(1000 * un / rg)); r[7] = fa; r[8] = ba
                        r[9] = per; r[10] = v21; r[11] = int(round(1000 * rg)); r[12] = vx; r[13] = vy; r[14] = -1; r[15] = 0
                    nr[0] += 1
            if slot >= 0 and runs[slot, 2] == -1:
                if ill: runs[slot, 2] = l
                elif l == 113:
                    runs[slot, 2] = 114
                    if pend >= 0: runs[pend, 14] = 3
                    pend = slot; pt0 = lastv + 1; runs[slot, 14] = 2; last114 = slot
            if ill:
                if last114 >= 0: runs[last114, 15] = 1; last114 = -1
                lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 160 or abs(y) > o - 160: edge[0] = 1; return


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, gcodes, gwords, vdir, G, runs, nr, edge):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64); stamp = np.zeros((G, G), np.int64)
        sid = np.zeros(1, np.int64)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, gcodes, gwords, vdir, G, g, lastt, stamp, sid, runs[i], nr[i], edge[i])


def simulate(cf, Ts):
    legal, good, bad, known = tables()
    gcodes, gwords = main_words(); vdir = directions(gcodes, gwords)
    M = cf.size
    runs = np.full((M, CAP, NC), -2, np.int64); nr = np.zeros((M, 1), np.int64); edge = np.zeros((M, 1), np.int64)
    batch(cf, Ts, legal, gcodes, gwords, vdir, 1024, runs, nr, edge)
    oi, si = np.nonzero(runs[:, :, 0] >= 0)
    rows = np.column_stack([cf[oi], runs[oi, si]]).astype(np.int64)     # col 0 = cfg, then the NC columns
    return dict(rows=rows, overflow=np.int64((nr[:, 0] > CAP).sum()), edge=np.int64(edge.sum()),
                max_runs=np.int64(nr.max()))


def chunk(fn, cf, T):
    if os.path.exists(fn): return dict(np.load(fn))
    t0 = time.time(); c = simulate(cf, T[cf])
    np.savez_compressed(fn + ".tmp.npz", **c); os.replace(fn + ".tmp.npz", fn)
    print(f"{fn}: {time.time() - t0:.0f}s, rows {len(c['rows'])}, overflow {int(c['overflow'])}, edge {int(c['edge'])}, "
          f"max runs {int(c['max_runs'])}", flush=True)
    return dict(np.load(fn))


def run_all(cf, T, tag, limit=None):
    parts = []; done = 0
    for k in range((cf.size + CS - 1) // CS):
        fn = f"{RAW}_{tag}_{k}.npz"
        if not os.path.exists(fn):
            if limit is not None and done >= limit:
                print(f"stopped after {done} new chunk(s) (limit)"); return None
            done += 1
        parts.append(chunk(fn, cf[k * CS:(k + 1) * CS], T))
    rows = np.concatenate([p["rows"] for p in parts])
    over = {k: int(sum(int(p[k]) for p in parts)) for k in ("overflow", "edge")}
    over["max_runs"] = int(max(int(p["max_runs"]) for p in parts))
    return rows, over


# ------------------------------------------------------------------ statistics
class Data:
    def __init__(self, rows, fam_all):
        self.cfg = rows[:, 0]; R = rows[:, 1:]
        self.j = R[:, 0]; self.A = R[:, 1].astype(float); self.lend = R[:, 2]; self.nmis = R[:, 3]; self.fq = R[:, 4]
        self.cos = R[:, 5]; self.fa = R[:, 7]; self.ba = R[:, 8]; self.per = R[:, 9]; self.v21 = R[:, 10]
        self.distrg = R[:, 6] / 1000; self.rg = R[:, 11] / 1000; self.chk = R[:, 14]; self.post = R[:, 15]
        self.succ = (self.lend == 114).astype(float); self.inw = (self.cos > 0).astype(float); self.x = np.log(np.maximum(self.A, 1))
        fam = fam_all[self.cfg]; fu, self.fi = np.unique(fam, return_inverse=True); self.F = fu.size
        ou, self.oi = np.unique(self.cfg, return_inverse=True); self.NO = ou.size
        # A_cap per orbit: A_birth of the orbit's target run that reached 114 (last one if several)
        acap = np.full(self.NO, -1.0); s = self.lend == 114; acap[self.oi[s]] = self.A[s]
        self.acap = acap[self.oi]; self.n_orbits_nocap = int((acap < 0).sum())
        gc, _ = main_words()
        ent = ["".join("R" if (int(c) >> (29 - i)) & 1 else "L" for i in range(30)) for c in gc]
        self.ent = ent; self.jx = ent.index(EXC)


def wmean(y, m, w):
    ww = w[m]; return float((ww * y[m]).sum() / ww.sum())


def slope(y, x, g, m, w):
    """weighted within-group least-squares slope of y on x over mask m"""
    ww = w[m]; xx = x[m]; yy = y[m]; gg = g[m]; n = int(gg.max()) + 1
    sw = np.maximum(np.bincount(gg, ww, n), 1e-300)
    dx = xx - (np.bincount(gg, ww * xx, n) / sw)[gg]; dy = yy - (np.bincount(gg, ww * yy, n) / sw)[gg]
    return float((ww * dx * dy).sum() / (ww * dx * dx).sum())


def decomposition(D, m, w, base=1):
    lo = m & (D.A < 1500); hi = m & (D.A >= 3000); inw = D.inw == 1
    q1, q4 = wmean(D.inw, lo, w), wmean(D.inw, hi, w)
    S1, S4 = wmean(D.succ, lo, w), wmean(D.succ, hi, w)
    if base == 1:
        so, si = wmean(D.succ, lo & ~inw, w), wmean(D.succ, lo & inw, w)
        return (S1 - ((1 - q4) * so + q4 * si)) / (S1 - S4)
    so, si = wmean(D.succ, hi & ~inw, w), wmean(D.succ, hi & inw, w)
    return (((1 - q1) * so + q1 * si) - S4) / (S1 - S4)


def decomposition_std(D, m, w):
    lo = m & (D.A < 1500); hi = m & (D.A >= 3000); inw = D.inw == 1; num = den = 0.0
    for e in range(15):
        l, h = lo & (D.j == e), hi & (D.j == e)
        if w[l & inw].sum() == 0 or w[l & ~inw].sum() == 0 or w[h].sum() == 0: continue
        q1, q4 = wmean(D.inw, l, w), wmean(D.inw, h, w)
        o1, i1 = wmean(D.succ, l & ~inw, w), wmean(D.succ, l & inw, w)
        wt = min(w[l].sum(), w[h].sum())
        num += wt * (((1 - q1) * o1 + q1 * i1) - ((1 - q4) * o1 + q4 * i1)); den += wt * (wmean(D.succ, l, w) - wmean(D.succ, h, w))
    return num / den


def h5_mask(D, m, gap):
    return m & (D.acap >= 0) & (D.lend != 114) & (D.acap - D.A >= gap)


def hstats(D, m, w):
    inw = D.inw == 1
    return dict(H1=wmean(D.succ, m & inw, w), H2=slope(D.inw, D.x, D.j, m, w), H3=decomposition(D, m, w),
                H4=slope(D.succ, D.x, D.j, m & ~inw, w), H5=slope(D.inw, D.x, D.oi, h5_mask(D, m, 1000), w))


def boot(D, fn, nboot, seed):
    rng = np.random.default_rng(seed); est = fn(np.ones(len(D.A))); bs = []
    for _ in range(nboot):
        wf = np.bincount(rng.integers(0, D.F, D.F), minlength=D.F).astype(float)
        bs.append(fn(wf[D.fi]))
    if isinstance(est, dict):
        return {k: dict(est=est[k], lo=float(np.quantile([b[k] for b in bs], .025)),
                        hi=float(np.quantile([b[k] for b in bs], .975))) for k in est}
    return dict(est=est, lo=float(np.quantile(bs, .025)), hi=float(np.quantile(bs, .975)))


def verdicts(h):
    v = lambda e, **kw: verdict((e["est"], e["lo"], e["hi"]), **kw)
    lt = lambda e, a, b: "支持" if e["hi"] < a else ("支持せず" if e["lo"] > b else "部分的")      # strict upper bounds
    gt = lambda e, a, b: "支持" if e["lo"] > a else ("支持せず" if e["hi"] < b else "部分的")      # strict lower bounds
    return dict(H1=lt(h["H1"], 0.05, 0.15), H2=gt(h["H2"], 0.0, 0.0), H3=v(h["H3"], sup_lo=0.5, no_hi=0.3),
                H4=lt(h["H4"], 0.0, 0.0), H5=gt(h["H5"], 0.0, 0.0))


def summarize(D, nboot=1000):
    res = {}; ones = np.ones(len(D.A)); inw = D.inw == 1
    S = (D.A >= 1000) & (D.A < 6000)
    res["n"] = dict(target_runs=int(len(D.A)), in_S=int(S.sum()), inward_in_S=int((S & inw).sum()),
                    orbits_with_target_runs=int(D.NO), orbits_without_capture_run=D.n_orbits_nocap,
                    H5_runs=int(h5_mask(D, S, 1000).sum()))
    cap = (D.lend == 114) & (D.post == 0); nc = (D.lend == 114) & (D.post == 1)
    res["direction_check"] = dict(captured={str(k): int((cap & (D.chk == k)).sum()) for k in (0, 1, 2, 3)},
                                  reached114_not_captured={str(k): int((nc & (D.chk == k)).sum()) for k in (0, 1, 2, 3)},
                                  not_reached114=int((D.chk == -1).sum()))
    t0 = time.time()
    h = boot(D, lambda w: hstats(D, S, w), nboot, 1); res["H"] = h; res["verdict"] = verdicts(h)
    print(f"  main bootstrap {time.time() - t0:.0f}s", flush=True)
    rep = {}
    rep["C_std"] = boot(D, lambda w: decomposition_std(D, S, w), 200, 2)
    rep["C_base4"] = decomposition(D, S, ones, base=4)
    rep["without_exception"] = boot(D, lambda w: hstats(D, S & (D.j != D.jx), w), 200, 3)
    rep["band_0_6000"] = boot(D, lambda w: hstats(D, (D.A < 6000), w), 200, 4)
    rep["band_1000_inf"] = boot(D, lambda w: hstats(D, (D.A >= 1000), w), 200, 5)
    cell = np.unique(D.oi * 64 + D.j, return_inverse=True)[1]
    rep["H5_within_orbit_x_entrance"] = boot(D, lambda w: slope(D.inw, D.x, cell, h5_mask(D, S, 1000), w), 200, 6)
    for gap in (500, 2000):
        rep[f"H5_gap{gap}"] = boot(D, lambda w: slope(D.inw, D.x, D.oi, h5_mask(D, S, gap), w), 200, 7)
    rep["inward_only_success_slope"] = boot(D, lambda w: slope(D.succ, D.x, D.j, S & inw, w), 200, 8)
    # bin table
    tab = {}
    for lo, hi in [(0, 1000)] + list(zip(BINS[:-1], BINS[1:])) + [(6000, 10**9)]:
        m = (D.A >= lo) & (D.A < hi)
        tab[f"{lo}-{hi}"] = dict(n=int(m.sum()), q=float(D.inw[m].mean()), s_out=float(D.succ[m & ~inw].mean()),
                                 s_in=float(D.succ[m & inw].mean()) if (m & inw).any() else None, S=float(D.succ[m].mean()))
    rep["bins"] = tab
    # entrance table
    et = {}
    for e in range(15):
        m = S & (D.j == e)
        et[D.ent[e]] = dict(n=int(m.sum()), q=float(D.inw[m].mean()), s_in=float(D.succ[m & inw].mean()) if (m & inw).any() else None,
                            s_out=float(D.succ[m & ~inw].mean()), q_slope=slope(D.inw, D.x, np.zeros(len(D.A), int), m, ones))
    rep["entrances"] = et
    # cos bands
    cb = {}
    for lo, hi in ((-1001, -500), (-500, 0), (0, 500), (500, 1001)):
        m = S & (D.cos >= lo) & (D.cos < hi)
        cb[f"[{lo / 1000:.1f},{min(hi, 1000) / 1000:.1f})"] = dict(share=float(m.sum() / S.sum()), success=float(D.succ[m].mean()),
                                                               fe_slope=slope(D.succ, D.x, D.j, m, ones))
    rep["cos_bands"] = cb
    # other spatial quantities
    cov = {"forward_box": D.fa / 225, "backward_box": D.ba / 225, "box21": D.v21 / 441,
           "roughness": D.per / (2 * np.sqrt(np.pi * np.maximum(D.A, 1))), "dist_over_Rg": D.distrg}
    b = np.digitize(D.A, BINS) - 1
    rep["covariates"] = {k: dict(by_bin=[float(v[S & (b == q)].mean()) for q in range(4)], fe_slope=slope(v, D.x, D.j, S, ones))
                         for k, v in cov.items()}
    # mines by direction
    mines = {}
    for nm, m in (("outward", S & ~inw), ("inward", S & inw)):
        mm = m & (D.nmis > 0)
        mines[nm] = dict(p_mine=float((D.nmis[m] > 0).mean()), mean_mines=float(D.nmis[m].mean()),
                         kill_white_needed=float((D.fq[mm] == 1).mean()),
                         hist_0_20=np.bincount(np.minimum(D.nmis[m], 20), minlength=21).tolist())
    rep["mines_by_direction"] = mines
    # matched comparison (report only)
    def deciles(v):
        e = np.unique(np.quantile(v[S], np.linspace(0, 1, 11)))
        return np.clip(np.searchsorted(e, v, side="right") - 1, 0, e.size - 2), e
    bf, ef = deciles(cov["forward_box"]); bb, eb = deciles(cov["box21"])
    cellm = (bf * 16 + bb) * 15 + D.j; dif = []; wt = []
    for c in np.unique(cellm[S]):
        m = S & (cellm == c)
        if (m & inw).sum() >= 5 and (m & ~inw).sum() >= 5:
            dif.append(D.succ[m & ~inw].mean() - D.succ[m & inw].mean()); wt.append(int((m & inw).sum()))
    one_way = {}
    for nm, (bx, ed) in (("forward_box", (bf, ef)), ("box21", (bb, eb))):
        one_way[nm] = [dict(range=[float(ed[k]), float(ed[k + 1])], q=float(D.inw[S & (bx == k)].mean()),
                            s_out=float(D.succ[S & (bx == k) & ~inw].mean()) if (S & (bx == k) & ~inw).any() else None,
                            s_in=float(D.succ[S & (bx == k) & inw].mean()) if (S & (bx == k) & inw).sum() >= 30 else None,
                            n_in=int((S & (bx == k) & inw).sum())) for k in range(ed.size - 1)]
    rep["matched"] = dict(raw_difference=float(D.succ[S & ~inw].mean() - D.succ[S & inw].mean()),
                          matched_difference=float(np.average(dif, weights=wt)), cells=len(dif),
                          inward_covered=int(sum(wt)), inward_total=int((S & inw).sum()), one_way=one_way)
    res["report"] = rep
    return res


def s5_cf():
    T = np.load("trans_n5.npy").astype(np.int64)
    return T, np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)


def check():
    T, cf = s5_cf(); fam_all = np.load("family_n5.npy")
    rows, over = run_all(cf, T, "check")
    res = {"overflow": over}
    # (a) exact agreement with the exploratory recorder (explore_hyp_geom_200000.npz, columns 0..11)
    z = np.load("explore_hyp_geom_200000.npz"); RR = z["runs"]; k = RR[:, :, 0] >= 0
    oi, si = np.nonzero(k); E = np.column_stack([z["cfg"][oi], RR[oi, si]])
    res["vs_explore_hyp_geom"] = dict(rows_new=int(len(rows)), rows_old=int(len(E)),
                                      identical=bool(len(rows) == len(E) and (rows[:, :13] == E).all()))
    # (b) agreement with explore_mines_200000.npz (entrance, A, l_end, #mines, first-mine letter)
    z = np.load("explore_mines_200000.npz"); RR = z["runs"]; k = (RR[:, :, 0] >= 0) & (RR[:, :, 23] == 1)
    oi, si = np.nonzero(k); Mn = RR[oi, si]
    fqm = np.where(Mn[:, 5] > 0, Mn[:, 20], -1)
    res["vs_explore_mines"] = dict(rows_mines=int(len(Mn)),
                                   identical=bool(len(Mn) == len(rows) and (z["cfg"][oi] == rows[:, 0]).all()
                                                  and (Mn[:, [0, 1, 2, 5]] == rows[:, [1, 2, 3, 4]]).all() and (fqm == rows[:, 5]).all()))
    D = Data(rows, fam_all)
    cap = (D.lend == 114) & (D.post == 0)
    res["direction_valid_captured"] = bool(cap.any() and (D.chk[cap] == 1).all())
    out = summarize(D)
    res.update(out)
    res["preanalysis_values"] = dict(H1=0.0138, H2=0.0598, H3=0.691, C_std=0.808, H4=-0.0124, H5=0.082,
                                     in_S=120731, inward_in_S=12428, matched_raw=0.314, matched=0.025)
    json.dump(res, open("direction_confirm_check.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    show(res)


def show(res):
    keys = ("overflow", "vs_explore_hyp_geom", "vs_explore_mines", "direction_valid_captured", "valid", "n", "direction_check", "H", "verdict", "preanalysis_values")
    print(json.dumps({k: res[k] for k in keys if k in res}, ensure_ascii=False, indent=1))
    r = res["report"]
    print("C_std", r["C_std"], "C_base4", r["C_base4"])
    print("matched", {k: v for k, v in r["matched"].items() if k != "one_way"})


def sample():
    from echo_confirm import sample as s18
    T, fam_all, cf18, cand18, badf18, cf17 = s18()
    badf = badf18.copy(); badf[fam_all[cf18]] = True
    cand = np.nonzero(~badf[fam_all])[0]
    cf = np.random.default_rng(SEED).choice(cand, M_RUN, replace=False).astype(np.int64)
    r18 = json.load(open("echo_confirm_results.json", encoding="utf-8"))
    assert int(np.unique(fam_all[cf18]).size) == r18["families"], "s18 sample not reproduced (families)"
    assert np.isin(np.load(f"echo_confirm_raw_run_0.npz")["runs"][:, 0], cf18[:10_000]).all(), "s18 sample not reproduced (chunk 0)"
    assert int(badf18.sum()) == r18["excluded_families"], "s18 exclusion not reproduced"
    assert not np.isin(fam_all[cf], fam_all[cf18]).any(), "family overlap with the s18 sample"
    assert not badf[fam_all[cf]].any(), "excluded family in the sample"
    return T, fam_all, cf, cand, badf


def run(limit=None):
    T, fam_all, cf, cand, badf = sample()
    print(f"candidates {cand.size}, excluded families {int(badf.sum())}, sample families {np.unique(fam_all[cf]).size}", flush=True)
    out = run_all(cf, T, "run", limit)
    if out is None: return
    rows, over = out
    D = Data(rows, fam_all)
    res = {"overflow": over}
    cap = (D.lend == 114) & (D.post == 0)
    res["valid"] = bool(over["overflow"] == 0 and over["edge"] == 0 and cap.any() and bool((D.chk[cap] == 1).all()))
    res.update(summarize(D))
    res.update(seed=SEED, M=int(cf.size), n_candidates=int(cand.size), excluded_families=int(badf.sum()),
               families=int(np.unique(fam_all[cf]).size))
    json.dump(res, open("direction_confirm_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    show(res); print("valid:", res["valid"])


if __name__ == "__main__":
    if sys.argv[1] == "run": run(int(sys.argv[2]) if len(sys.argv) > 2 else None)
    elif sys.argv[1] == "sample":
        T, fam_all, cf, cand, badf = sample()
        print(f"samples reproduced; candidates {cand.size}, excluded families {int(badf.sum())}, sample families {np.unique(fam_all[cf]).size}")
    else: check()
