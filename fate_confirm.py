"""Confirmation of FINDINGS_2 s11-12 (PREREG_fate.md, commit 4229c43).

  python fate_confirm.py check : code check on the s5 sample (seed 11, 200,000 configurations); no verdict
  python fate_confirm.py run   : judged run, seed 20261214, 1,000,000 configurations (chunks of 100,000)

Definitions as in run_fate.py / seed_census.py (lengths in the s11 convention). Word start s0 = lastv - c
for the cuts c in CUTS (c = 8 is the registered definition; 4, 13, 18 are the robustness cuts R1-R3).
Per orbit:
  * records of runs that failed with l >= 100 and of the final (successful) run: outcome, A_birth and the
    30-letter entrance code for every cut (H1, H2, R1, coverage at 100);
  * per A-bin (s10 bins): exposure (new cells at t < T), births of good-entrance runs reaching length 22,
    good-entrance runs reaching length 114 (H3), with all-entrance totals for the code check;
  * coverage counts at 22 and 114 (entrance outside the 54 of entrance_words.json);
  * s11 tables: steps / failures by (l, read type) and the age of old reads (c = 8);
  * R2: read type of every failing read (l >= 10) under each cut; R3: for failures at l = 100..112, the age
    of the failing read under each cut and the cut-free D = lastv - (time of the previous read of that cell).
"""
import sys, os, json, time
import numpy as np
from numba import njit, prange

CUTS = np.array([8, 4, 13, 18], np.int64); NC = 4
EDGES = np.array([1000, 1500, 2000, 2500, 3000, 4000, 6000], np.int64); NB = 6
LMAX = 4096; AMAX = 4096; CAPR = 8; NCH = 256
SEED = 20261214; M_RUN = 1_000_000; CHUNK = 100_000; RAW = "fate_confirm_raw"
# v2 (2026-12-08): negative D (failing cell last read after the run start) is binned separately in r3n;
# in v1 a negative D indexed r3d from its end (D = -19 appeared as 4077). Verdict quantities are unaffected.


@njit(cache=True)
def abin(a):
    if a < EDGES[0] or a >= EDGES[NB]: return -1
    for b in range(NB):
        if a < EDGES[b + 1]: return b
    return -1


@njit(cache=True)
def member(code, arr):
    lo = 0; hi = arr.size
    while lo < hi:
        m = (lo + hi) // 2
        if arr[m] < code: lo = m + 1
        else: hi = m
    return lo < arr.size and arr[lo] == code


@njit(cache=True)
def one(cfg, T, legal, good, known, G, g, lastt, rec, nrec, orb, tot, cnt, fail, age, r2, r3a, r3d, r3n):
    """orb[b, 0..2] = exposure, good births at 22, good reached 114 (per A-bin);
    tot = [births22 all, reached114 all, cov22 unknown, cov114 unknown, edge flag]"""
    o = G // 2
    g[:, :] = 0; lastt[:, :] = -1
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; cd = 0; h = np.uint64(0); lastv = 8; area = 0; a_birth = 0
    codes = np.full(NC, -1, np.int64)
    mask = np.uint64((1 << 30) - 1)
    for t in range(T + 300):
        if t == lastv + 1:
            a_birth = area
            for j in range(NC): codes[j] = -1
        lt = lastt[o + y, o + x]; c = g[o + y, o + x]
        if lt < 0: ty = 2 if c == 1 else 0
        elif lt >= lastv - 8: ty = 1
        else: ty = 2
        if lt < 0 and t < T:
            b = abin(area)
            if b >= 0: orb[b, 0] += 1
        if lt < 0: area += 1
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        h = (h << np.uint64(1)) | np.uint64(tr)
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; lastt[o + y, o + x] = t
        if t >= 9:
            ill = not legal[cd]
            l = t - lastv - 1
            # entrance codes: letters s0 .. s0+29 are complete once t - 1 >= s0 + 29 (t is the next letter)
            if not ill:
                for j in range(NC):
                    if codes[j] < 0 and t == lastv - CUTS[j] + 30:
                        codes[j] = np.int64((h >> np.uint64(1)) & mask)
            # s11 tables (cut 8)
            li = l if l < LMAX else LMAX - 1
            cnt[li, ty] += 1
            if ty == 2:
                ag = AMAX - 1 if lt < 0 else min((lastv - 8) - lt, AMAX - 2)
                band = 0 if l < 2 else (1 if l < 100 else (2 if l < 113 else 3))
                age[1 if ill else 0, band, ag] += 1
            if not ill and l == 21:
                tot[0] += 1
                if not member(codes[0], known): tot[2] += 1
                if member(codes[0], good) and lastv + 1 <= T + 50:
                    b = abin(a_birth)
                    if b >= 0: orb[b, 1] += 1
            if not ill and l == 113:
                tot[1] += 1
                if not member(codes[0], known): tot[3] += 1
                if member(codes[0], good):
                    b = abin(a_birth)
                    if b >= 0: orb[b, 2] += 1
            if ill:
                fail[li, ty] += 1
                if l >= 10:
                    for j in range(NC):
                        tj = 0 if (lt < 0 and c == 0) else (1 if lt >= lastv - CUTS[j] else 2)
                        r2[j, tj] += 1
                if 100 <= l <= 112:
                    for j in range(NC):
                        if lt < 0: r3a[j, AMAX - 1] += 1
                        elif lt < lastv - CUTS[j]: r3a[j, min(lastv - CUTS[j] - lt, AMAX - 2)] += 1
                        else: r3a[j, 0] += 1          # bin 0 = self read under this cut
                    if lt < 0: r3d[AMAX - 1] += 1
                    elif lastv - lt < 0: r3n[min(lt - lastv, 255)] += 1   # read after the run start (self)
                    else: r3d[min(lastv - lt, AMAX - 2)] += 1
                if l >= 100:
                    if nrec[0] < CAPR - 1:
                        r = nrec[0]; rec[r, 0] = l; rec[r, 1] = a_birth
                        for j in range(NC): rec[r, 2 + j] = codes[j]
                    nrec[0] += 1
                lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 40 or abs(y) > o - 40:
            tot[4] = 1; return
    r = CAPR - 1; rec[r, 0] = -1; rec[r, 1] = a_birth          # final run = success
    for j in range(NC): rec[r, 2 + j] = codes[j]


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, good, known, G, rec, nrec, orb, tot, cnt_ch, fail_ch, age_ch, r2_ch, r3a_ch, r3d_ch, r3n_ch):
    for ch in prange(NCH):
        g = np.zeros((G, G), np.uint8); lastt = np.full((G, G), -1, np.int64)
        for i in range(ch, cfgs.size, NCH):
            one(cfgs[i], Ts[i], legal, good, known, G, g, lastt, rec[i], nrec[i], orb[i], tot[i],
                cnt_ch[ch], fail_ch[ch], age_ch[ch], r2_ch[ch], r3a_ch[ch], r3d_ch[ch], r3n_ch[ch])


def tables():
    from ke_cert import standard_word, code
    W = standard_word(); legal = np.zeros(1024, np.bool_)
    for c in {code((W + W)[i:i + 10]) for i in range(104)}: legal[c] = True
    enc = lambda s: int("".join('1' if ch == 'R' else '0' for ch in s), 2)
    pre = open("PREREG_fate.md", encoding="utf-8").read()
    gpart = pre.split("**G（良い入口")[1].split("**B（悪い入口")[0]
    bpart = pre.split("**B（悪い入口")[1]
    import re
    G_ = re.findall(r"\| ([RL]{30}) \|", gpart); B_ = re.findall(r"\| ([RL]{30}) \|", bpart)
    assert len(G_) == 15 and len(B_) == 9
    known = sorted(enc(r["entrance"]) for r in json.load(open("entrance_words.json", encoding="utf-8")))
    assert len(known) == 54
    return legal, np.array(sorted(enc(s) for s in G_), np.int64), np.array(sorted(enc(s) for s in B_), np.int64), \
        np.array(known, np.int64)


def simulate(cf, Ts, legal, good, known):
    M = cf.size
    rec = np.full((M, CAPR, 2 + NC), -2, np.int64); nrec = np.zeros((M, 1), np.int64)
    orb = np.zeros((M, NB, 3), np.int64); tot = np.zeros((M, 5), np.int64)
    cnt = np.zeros((NCH, LMAX, 3), np.int64); fail = np.zeros((NCH, LMAX, 3), np.int64)
    age = np.zeros((NCH, 2, 4, AMAX), np.int64); r2 = np.zeros((NCH, NC, 3), np.int64)
    r3a = np.zeros((NCH, NC, AMAX), np.int64); r3d = np.zeros((NCH, AMAX), np.int64); r3n = np.zeros((NCH, 256), np.int64)
    batch(cf, Ts, legal, good, known, 1024, rec, nrec, orb, tot, cnt, fail, age, r2, r3a, r3d, r3n)
    return dict(rec=rec, nrec=nrec[:, 0], orb=orb, tot=tot, cnt=cnt.sum(0), fail=fail.sum(0), age=age.sum(0),
                r2=r2.sum(0), r3a=r3a.sum(0), r3d=r3d.sum(0), r3n=r3n.sum(0))


def summarize(z, fam, good, bad, known, nboot=1000, seed=1):
    """returns the H1-H3 estimates with family bootstrap intervals and the reported quantities"""
    rec = z["rec"]; M = rec.shape[0]
    ok = rec[:, :, 0] != -2
    oi, si = np.nonzero(ok); R = rec[oi, si]
    succ = (R[:, 0] == -1).astype(np.int64); c8 = R[:, 2]
    isg = np.isin(c8, good); isb = np.isin(c8, bad)
    fu, finv = np.unique(fam, return_inverse=True); F = fu.size
    rng = np.random.default_rng(seed)
    fo_rec = finv[oi]                                   # family of each record
    orb = z["orb"].astype(np.float64)                   # (M, NB, 3)
    fam_orb = np.zeros((F, NB, 3)); np.add.at(fam_orb, finv, orb)
    logA = np.log(np.sqrt(EDGES[:-1] * EDGES[1:]).astype(np.float64))

    def slopes(E, nb, nr):
        n = nb / E; P = nr / nb; r = nr / E
        w = E / E.sum(); X = logA - (w * logA).sum()
        f = lambda yv: float((w * X * (yv - (w * yv).sum())).sum() / (w * X * X).sum())
        return f(np.log(r)), f(np.log(n)), f(np.log(P)), n, P, r

    def stats(wf):                                       # wf: weight per family
        wrec = wf[fo_rec].astype(np.float64)
        pg = (wrec * succ * isg).sum() / (wrec * isg).sum()
        pb = (wrec * succ * isb).sum() / (wrec * isb).sum()
        sb = np.tensordot(wf.astype(np.float64), fam_orb, axes=(0, 0))
        br, bn, bp, *_ = slopes(sb[:, 0], sb[:, 1], sb[:, 2])
        return pg, pb, br, bn, bp, bp / br
    BS = []
    for _ in range(nboot):
        BS.append(stats(np.bincount(rng.integers(0, F, F), minlength=F)))
    BS = np.array(BS); q = lambda v: [float(np.quantile(v, .025)), float(np.quantile(v, .975))]

    def pooled(mask, k):
        n = int(mask.sum()); s = int((succ * mask).sum())
        return dict(n=n, success=s, p=s / n, ci=q(BS[:, k]))
    enc_s = lambda c: "".join('R' if (int(c) >> (29 - k)) & 1 else 'L' for k in range(30))
    def per_entrance(lst):
        out = []
        for c in lst:
            m = c8 == c; n = int(m.sum())
            out.append(dict(entrance=enc_s(c), n=n, p=float(succ[m].mean()) if n else None))
        return out
    res = dict(H1=pooled(isg, 0), H2=pooled(isb, 1), H1_entr=per_entrance(good), H2_entr=per_entrance(bad))
    tot_b = orb.sum(0)
    br, bn, bp, n, P, r = slopes(tot_b[:, 0], tot_b[:, 1], tot_b[:, 2])
    res["H3"] = dict(E=tot_b[:, 0].tolist(), births22_good=tot_b[:, 1].tolist(), reached114_good=tot_b[:, 2].tolist(),
                     n_per_k=(n * 1000).tolist(), P=P.tolist(), r_per_k=(r * 1000).tolist(),
                     b_r=br, b_n=bn, b_P=bp, S_P=bp / br, b_r_ci=q(BS[:, 2]), b_n_ci=q(BS[:, 3]),
                     b_P_ci=q(BS[:, 4]), S_P_ci=q(BS[:, 5]))
    tot = z["tot"]
    res["coverage"] = dict(at22=float(tot[:, 2].sum() / tot[:, 0].sum()), at114=float(tot[:, 3].sum() / tot[:, 1].sum()),
                           at100=float((~np.isin(c8, known)).mean()))
    res["totals"] = dict(births22_all=int(tot[:, 0].sum()), reached114_all=int(tot[:, 1].sum()),
                         fail_l_ge_104=int(z["fail"][104:].sum()), edge=int(tot[:, 4].sum()),
                         rec_overflow=int((z["nrec"] > CAPR - 1).sum()), runs_l_ge_100=int(len(R)))
    # R1: intermediate share per cut (entrances with >= 100 runs reaching 100)
    r1 = []
    for j in range(NC):
        cj = R[:, 2 + j]; u, inv, cntu = np.unique(cj, return_inverse=True, return_counts=True)
        ps = np.bincount(inv, weights=succ) / cntu
        big = cntu >= 100; inter = big & (ps > 0.1) & (ps < 0.9)
        r1.append(dict(cut=int(CUTS[j]), entrances=int(u.size), entrances_ge100=int(big.sum()),
                       intermediate_runs_share=float(cntu[inter].sum() / len(R)),
                       undefined_codes=int((cj < 0).sum())))
    res["R1"] = r1
    r2 = z["r2"]; res["R2"] = [dict(cut=int(CUTS[j]), fresh=float(r2[j, 0] / r2[j].sum()), self=float(r2[j, 1] / r2[j].sum()),
                                    old=float(r2[j, 2] / r2[j].sum())) for j in range(NC)]
    r3a = z["r3a"]; r3d = z["r3d"]
    def top(hh, k=5): n = hh.sum(); idx = np.argsort(hh)[::-1][:k]; return [(int(i), round(float(hh[i] / n), 3)) for i in idx]
    r3n = z["r3n"]; ntot = r3d.sum() + r3n.sum()
    res["R3_D"] = dict(total=int(ntot), never_read=int(r3d[AMAX - 1]), cap_ge_4094=int(r3d[AMAX - 2]),
                       D13_share=float(r3d[13] / ntot), D_0_20_share=float(r3d[:21].sum() / ntot),
                       negative_share=float(r3n.sum() / ntot),
                       negative_top=[(-int(i), round(float(r3n[i] / ntot), 4)) for i in np.argsort(r3n)[::-1][:5] if r3n[i]],
                       positive_top=[(int(i), round(float(r3d[i] / ntot), 4)) for i in np.argsort(r3d[:AMAX - 2])[::-1][:5]])
    res["R3"] = dict(age_by_cut=[dict(cut=int(CUTS[j]), self_share=float(r3a[j, 0] / r3a[j].sum()), top_ages=top(r3a[j]))
                                 for j in range(NC)], D_top=top(r3d), D_le_20=float(r3d[:21].sum() / r3d.sum()))
    return res


def check():
    legal, good, bad, known = tables()
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)
    t0 = time.time(); z = simulate(cf, T[cf], legal, good, known)
    print(f"simulated {cf.size} in {time.time() - t0:.0f}s", flush=True)
    fam = np.load("family_n5.npy")[cf]
    res = summarize(z, fam, good, bad, known, nboot=200)
    print(json.dumps(res["totals"]))
    print("H1 pooled", res["H1"], "\nH2 pooled", res["H2"])
    print("expected (s11): G 199361/200249 = 0.9956, B 527/10158 = 0.0519, births22 6374066, reached114 200459, fail>=104 10451")
    print("H3 (code check, s5 sample; no verdict):", json.dumps({k: res["H3"][k] for k in ("b_r", "b_n", "b_P", "S_P", "S_P_ci")}))
    print("coverage", res["coverage"]); print("R1", res["R1"]); print("R2", res["R2"]); print("R3", res["R3"]); print("R3_D", res["R3_D"])
    json.dump(res, open(f"fate_confirm_check{VER}.json", "w", encoding="utf-8"), indent=1, default=float)


def run():
    legal, good, bad, known = tables()
    T = np.load("trans_n5.npy").astype(np.int64); fam_all = np.load("family_n5.npy")
    old = np.concatenate([np.load("attempts_200000.npz")["cfg"], np.load("area_sample_n5.npy")[0],
                          np.load("attempts_heterogeneity.npz")["cfg"]]).astype(np.int64)
    badf = np.zeros(fam_all.max() + 1, np.bool_); badf[fam_all[old]] = True
    cand = np.nonzero(~badf[fam_all])[0]
    cf = np.random.default_rng(SEED).choice(cand, M_RUN, replace=False).astype(np.int64)
    print(f"candidates {cand.size}, excluded families {int(badf.sum())}", flush=True)
    keys = ("rec", "nrec", "orb", "tot", "cnt", "fail", "age", "r2", "r3a", "r3d", "r3n")
    for s in range(0, M_RUN, CHUNK):
        fn = f"{RAW}{VER}_{s // CHUNK}.npz"
        if os.path.exists(fn): continue
        c = cf[s:s + CHUNK]; t0 = time.time()
        z = simulate(c, T[c], legal, good, known)
        np.savez_compressed(fn + ".tmp.npz", cfg=c, **z); os.replace(fn + ".tmp.npz", fn)
        print(f"chunk {s // CHUNK}: {time.time() - t0:.0f}s, edge {int(z['tot'][:, 4].sum())}, "
              f"overflow {int((z['nrec'] > CAPR - 1).sum())}", flush=True)
    parts = [np.load(f"{RAW}{VER}_{k}.npz") for k in range(M_RUN // CHUNK)]
    z = {k: (np.concatenate([p[k] for p in parts]) if k in ("rec", "nrec", "orb", "tot") else sum(p[k] for p in parts))
         for k in keys}
    cfa = np.concatenate([p["cfg"] for p in parts]); assert np.array_equal(cfa, cf)
    res = summarize(z, fam_all[cf], good, bad, known, nboot=1000)
    res.update(seed=SEED, M=int(cf.size), n_candidates=int(cand.size), excluded_families=int(badf.sum()),
               families=int(np.unique(fam_all[cf]).size))
    json.dump(res, open(f"fate_confirm_results{VER}.json", "w", encoding="utf-8"), indent=1, default=float)
    print(json.dumps(res, default=float)[:4000]); print("R3_D", res["R3_D"])


VER = "_v2"   # v1 outputs (fate_confirm_results.json) are kept as the record of the judged run

if __name__ == "__main__":
    {"check": check, "run": run}[sys.argv[1]]()
