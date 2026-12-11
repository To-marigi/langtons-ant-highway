"""Recompute the mean curves needed for figures (paper2), on the same seeds as the judged runs.
No verdict is recomputed; each block checks that the exponents reproduce the saved result files exactly.
Outputs paper2/figdata/{bridge,density,renewal,direction}.json.
  bridge  : FINDINGS_2 §6 (bridge_mishra.py, seed 20261207, rng sequence replayed incl. bootstrap draws)
  density : FINDINGS_2 §7 (density_sweep.py, seed 20261208)
  renewal : FINDINGS_2 §9 (renewal.py, seeds 20261210 / 20261211, point estimate only)
  direction: FINDINGS_2 §25 / paper2 §4.8 (direction_confirm.py, seed 20261219; read from the raw chunks
             direction_confirm_raw_run_*.npz, no simulation; checks the bin table and the matched comparison
             against direction_confirm_results.json)
Usage: python paper2/figdata.py [bridge|density|renewal|direction ...]   (default: all; finished parts are skipped)
"""
import os, sys, json
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
OUT = os.path.join(ROOT, "paper2", "figdata")
os.makedirs(OUT, exist_ok=True)


def save(name, obj):
    tmp = os.path.join(OUT, name + ".json.tmp")
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, os.path.join(OUT, name + ".json"))


def r6(a):
    return [round(float(v), 6) for v in a]


def bridge():
    import bridge_mishra as bm
    import density_sweep as ds
    ref = json.load(open(os.path.join(ROOT, "bridge_mishra.json")))
    rng = np.random.default_rng(20261207)
    t = bm.TS.astype(float); res = {"t": [int(v) for v in bm.TS]}
    for name, r in (("r=0 (control)", 0.0), ("r=1/8", 1/8), ("r=1/3", 1/3), ("r=1", 1.0)):
        q = r / (1 + r); n = 1 if r == 0 else 2000
        seeds = rng.integers(1, 2**31 - 1, n).astype(np.int64)
        out = np.zeros((n, bm.TS.size), np.int64); edge = np.zeros(n, np.int64)
        if r == 0:
            # control: deterministic all-white ant; the 2048 board is too small (preregistered rerun on a larger board)
            Ac = np.zeros((1, ds.GRID.size), np.int64); A = Ac.copy()
            segl = np.zeros((1, ds.SEGCAP), np.int64); st = np.zeros((1, 6), np.int64)
            ds.batch(0.0, np.array([1], np.int64), 1, ds.GRID, Ac, A, segl, st, 100_000)
            assert np.array_equal(ds.GRID, bm.TS) and st[0, 1] == 0
            A_mean = A[0].astype(float)
            assert int(A_mean[-1]) == ref[name]["A_1e5"], (A_mean[-1], ref[name]["A_1e5"])
            res[name] = dict(q=q, N=1, board=16384, A_mean=r6(A_mean))
            continue
        bm.batch(q, seeds, bm.TS, out, edge)
        A_mean = out.mean(0).astype(float)
        g = round(bm.fit(t, A_mean, 1e3, 1e5), 4)
        assert g == ref[name]["gamma_1e3_1e5"] and edge.sum() == 0, (name, g)
        for _ in range(1000):          # replay the bootstrap draws so the next seeds match
            rng.integers(0, n, n)
        res[name] = dict(q=q, N=n, gamma_1e3_1e5=g, A_mean=r6(A_mean),
                         A_q10=r6(np.quantile(out, .1, 0)), A_q90=r6(np.quantile(out, .9, 0)))
        print(name, "gamma", g, "matches", flush=True)
    save("bridge", res)


def density():
    import density_sweep as ds
    ref = {}
    for l in open(os.path.join(ROOT, "density_results.jsonl")):
        d = json.loads(l); ref[d["q"]] = d
    qs = [0.003, 0.01, 0.03, 0.1, 0.25, 0.5]
    master = np.random.default_rng(20261208)
    seeds_all = {q: master.integers(1, 2**31 - 1, 2000).astype(np.int64) for q in qs}
    t = ds.GRID.astype(float); res = {"grid": [int(v) for v in ds.GRID]}
    for q in qs:
        n = 2000
        Ac = np.zeros((n, ds.GRID.size), np.int64); A = Ac.copy()
        segl = np.zeros((n, ds.SEGCAP), np.int64); st = np.zeros((n, 6), np.int64)
        ds.batch(q, seeds_all[q], 8, ds.GRID, Ac, A, segl, st, ds.TOT_CAP)
        Acm = Ac.mean(0).astype(float); Am = A.mean(0).astype(float)
        gc = round(ds.fit(t, Acm, 1e3, 1e5), 4); gr = round(ds.fit(t, Am, 1e3, 1e5), 4)
        assert gc == ref[q]["gamma_c"] and gr == ref[q]["gamma_realtime"], (q, gc, gr)
        res[str(q)] = dict(gamma_c=gc, gamma_realtime=gr, Ac_mean_tau=r6(Acm), A_mean_t=r6(Am),
                           hw_fraction_t_lt_1e5=round(float((st[:, 4] / 1e5).mean()), 6))
        print("q", q, "gamma_c", gc, "gamma_realtime", gr, "match", flush=True)
    ctl = json.loads(open(os.path.join(ROOT, "density_results.jsonl")).readline())
    assert ctl["q"] == "control"
    Ac = np.zeros((1, ds.GRID.size), np.int64); A = Ac.copy()
    segl = np.zeros((1, ds.SEGCAP), np.int64); st = np.zeros((1, 6), np.int64)
    ds.batch(0.0, np.array([1], np.int64), 1, ds.GRID, Ac, A, segl, st, 10_000)
    gw = round(ds.fit(t, A[0].astype(float), 1e3, 9e3), 4)
    assert gw == ctl["gamma_white"], gw
    res["control"] = dict(gamma_white=gw, A_t_upto_1e4=r6(A[0][ds.GRID <= 10_000]))
    save("density", res)


def renewal():
    import renewal as rn
    ref = {}
    for l in open(os.path.join(ROOT, "renewal_results.jsonl")):
        d = json.loads(l); ref[d["q"]] = d
    NJ, NFr = 2000, 20000
    mj = np.random.default_rng(rn.SEED_J); mf = np.random.default_rng(rn.SEED_F)
    sj = {q: mj.integers(1, 2**31 - 1, NJ).astype(np.int64) for q in rn.QS}
    sf = {q: mf.integers(1, 2**31 - 1, NFr).astype(np.int64) for q in rn.QS}
    t = rn.GRID.astype(float); res = {"grid": [int(v) for v in rn.GRID]}

    def sim(q, seeds):
        n = seeds.size
        Ac = np.zeros((n, rn.GRID.size), np.int64); pf = np.zeros((n, rn.NF, 2), np.int64)
        eps = np.zeros((n, rn.EPCAP), np.int64); epr = np.full((n, rn.EPCAP), -1, np.int64)
        st = np.zeros((n, 6), np.int64)
        rn.batch(q, seeds, 8, rn.GRID, Ac, pf, eps, epr, st, rn.TOT_CAP)
        return Ac, pf, eps, epr, st

    for q in rn.QS:
        AcJ, _, epsJ, eprJ, stJ = sim(q, sj[q])
        _, pfF, _, _, stF = sim(q, sf[q])
        okJ = np.nonzero((stJ[:, 1] == 0) & (stJ[:, 2] == 0) & (stJ[:, 4] == 1))[0]
        okF = np.nonzero((stF[:, 1] == 0) & (stF[:, 2] == 0))[0]
        tab, kmax, c, g = rn.build_a(pfF[okF].sum(0), stF[okF, 5])
        out = np.zeros((okJ.size, 3, rn.GRID.size)); ext = np.zeros((okJ.size, 1))
        rn.predict_all(okJ.astype(np.int64), epsJ, eprJ, stJ[:, 3].copy(), rn.GRID, tab, kmax, c, g, out, ext)
        A = AcJ[okJ].mean(0).astype(float); M = out.mean(0)
        e = dict(gamma_c=round(rn.fit(t, A, 1e3, 1e5), 4), kmax=int(kmax), g=round(g, 4))
        for j, nm in enumerate(("Mcont", "M0", "M1")):
            e["gamma_" + nm] = round(rn.fit(t, M[j], 1e3, 1e5), 4)
        for k in ("gamma_c", "gamma_Mcont", "gamma_M0", "gamma_M1", "kmax", "g"):
            assert e[k] == ref[q][k], (q, k, e[k], ref[q][k])
        e.update(Ac_mean=r6(A), Mcont=r6(M[0]), M0=r6(M[1]), M1=r6(M[2]),
                 a_k=r6([rn.a_eval(float(k), tab, kmax, c, g) for k in rn.GRID]), a_c=float(c))
        res[str(q)] = e
        print("q", q, "gammas match:", {k: e[k] for k in ("gamma_c", "gamma_M1")}, flush=True)
    save("renewal", res)


def direction(nboot=200):
    import direction_confirm as dc
    rows = np.concatenate([np.load(os.path.join(ROOT, f"{dc.RAW}_run_{k}.npz"))["rows"] for k in range(10)])
    D = dc.Data(rows, np.load(os.path.join(ROOT, "family_n5.npy")))
    ref = json.load(open(os.path.join(ROOT, "direction_confirm_results.json"), encoding="utf-8"))["report"]
    inw = D.inw == 1
    # (a) check: the preregistered bin table is reproduced
    for key, v in ref["bins"].items():
        lo, hi = map(int, key.split("-")); m = (D.A >= lo) & (D.A < hi)
        assert abs(D.inw[m].mean() - v["q"]) < 1e-12 and abs(D.succ[m].mean() - v["S"]) < 1e-12, key
    # (b) panel 1: inward share and success by A_birth (fine log bins), family-bootstrap 95 % intervals
    edges = [100, 200, 300, 500, 700, 1000, 1500, 2000, 3000, 4000, 6000, 10000]
    b = np.digitize(D.A, edges) - 1; ok = (b >= 0) & (b < len(edges) - 1); nb = len(edges) - 1
    def stats(w):
        out = {}
        for nm, y, m in (("q", D.inw, ok), ("S", D.succ, ok), ("s_out", D.succ, ok & ~inw), ("s_in", D.succ, ok & inw)):
            num = np.bincount(b[m], w[m] * y[m], nb); den = np.bincount(b[m], w[m], nb)
            out[nm] = num / np.maximum(den, 1e-300)
        return out
    est = stats(np.ones(len(D.A))); rng = np.random.default_rng(1); bs = {k: [] for k in est}
    for _ in range(nboot):
        wf = np.bincount(rng.integers(0, D.F, D.F), minlength=D.F).astype(float)[D.fi]
        for k, v in stats(wf).items(): bs[k].append(v)
    panel1 = dict(edges=edges, n=np.bincount(b[ok], minlength=nb).tolist(), n_inward=np.bincount(b[ok & inw], minlength=nb).tolist(),
                  A_median=[float(np.median(D.A[b == k])) for k in range(nb)])
    for k in est:
        panel1[k] = r6(est[k]); panel1[k + "_lo"] = r6(np.quantile(bs[k], .025, axis=0)); panel1[k + "_hi"] = r6(np.quantile(bs[k], .975, axis=0))
    # (c) panel 2: success by forward-box decile, outward vs inward (judged range), as in the preregistered report
    S = (D.A >= 1000) & (D.A < 6000); fwd = D.fa / 225
    e = np.unique(np.quantile(fwd[S], np.linspace(0, 1, 11))); d = np.clip(np.searchsorted(e, fwd, side="right") - 1, 0, e.size - 2)
    panel2 = dict(edges=r6(e), rows=[])
    for k in range(e.size - 1):
        m = S & (d == k)
        panel2["rows"].append(dict(n_out=int((m & ~inw).sum()), n_in=int((m & inw).sum()),
                                   s_out=float(D.succ[m & ~inw].mean()), s_in=float(D.succ[m & inw].mean()) if (m & inw).any() else None))
    for r_, r0 in zip(panel2["rows"], ref["matched"]["one_way"]["forward_box"]):
        assert r_["n_in"] == r0["n_in"] and abs(r_["s_out"] - r0["s_out"]) < 1e-12
    save("direction", dict(source="direction_confirm_raw_run_*.npz (seed 20261219)", judged_range=[1000, 6000],
                           by_A=panel1, by_forward_decile=panel2, matched_difference=ref["matched"]["matched_difference"],
                           raw_difference=ref["matched"]["raw_difference"]))
    print("direction: bin table and forward-decile table reproduced; saved", flush=True)


if __name__ == "__main__":
    parts = sys.argv[1:] or ["bridge", "density", "renewal", "direction"]
    for p in parts:
        if os.path.exists(os.path.join(OUT, p + ".json")):
            print(p, "already done, skipping", flush=True); continue
        globals()[p]()
