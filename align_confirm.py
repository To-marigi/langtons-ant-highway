"""PREREG_alignment.md: window-defined vs alignment-defined attempts, recomputed on the confirmation samples.
  python align_confirm.py check : code check on the §3 sample (seed 11, 200,000 configurations)
  python align_confirm.py run   : judged run on the §13 sample (seed 20261214) and the §17 sample (seed 20261217),
                                  1,000,000 configurations each, in chunks of 100,000
  python align_confirm.py run K : compute at most K missing chunks and stop (for the kill / resume test)
Simulation: align_sim.simulate (exact suffix-automaton alignment; window runs as attempts.py / fate_confirm.py).
"""
import json, os, sys, time
import numpy as np
from align_sim import simulate, CAPW, CAPA

CH = 100_000; RAW = "align_confirm_raw"
BINS = [1000, 1500, 2000, 2500, 3000, 4000, 6000]


def chunk(fn, cf, T):
    if os.path.exists(fn): return np.load(fn)
    t0 = time.time(); wr, ar, info = simulate(cf, T)
    np.savez_compressed(fn + ".tmp.npz", cfg=cf, wr=wr, ar=ar, info=info); os.replace(fn + ".tmp.npz", fn)
    print(f"{fn}: {time.time() - t0:.0f}s, edge {int(info[:, 4].sum())}, overflow {int((info[:, 2] > 0).sum())}", flush=True)
    return np.load(fn)


def load(cf, T, tag, limit=None):
    parts = []; done = 0
    for k in range((cf.size + CH - 1) // CH):
        fn = f"{RAW}_{tag}_{k}.npz"
        if limit is not None and not os.path.exists(fn):
            if done >= limit: return None
            done += 1
        parts.append(chunk(fn, cf[k * CH:(k + 1) * CH], T))
    return {key: np.concatenate([p[key] for p in parts]) for key in ("cfg", "wr", "ar", "info")}


def fam_ratio(num, den, fam, nboot=1000, seed=1):
    """ratio of sums with a family bootstrap; num, den per orbit"""
    u, inv = np.unique(fam, return_inverse=True)
    sn = np.bincount(inv, num, u.size); sd = np.bincount(inv, den, u.size)
    rng = np.random.default_rng(seed); est = np.empty(nboot)
    for b in range(nboot):
        w = np.bincount(rng.integers(0, u.size, u.size), minlength=u.size)
        est[b] = (w * sn).sum() / (w * sd).sum()
    return [float(sn.sum() / sd.sum()), float(np.quantile(est, 0.025)), float(np.quantile(est, 0.975))]


def exact_lo(n):  # all n successes: two-sided 95 % Clopper-Pearson lower bound
    return float(0.025 ** (1 / n))


def verdict(est, lo_sup, hi_no):
    return "支持" if est[1] >= lo_sup else ("支持せず" if est[2] < hi_no else "部分的")


def decomposition(fail_starts, acap, fam, nboot=1000, seed=1):
    """per orbit and explored-cell bin: exposure E (new cells before capture), attempts K (failures + the success),
    successes S (the success, placed at its start = capture). h = S/E, alpha = K/E, p = S/K; exposure-weighted slopes
    on log A; family bootstrap of the slopes. fail_starts: (M, CAP) area at the start of failed attempts, -2 = none."""
    nb = len(BINS) - 1; M = len(acap)
    E = np.zeros((M, nb)); K = np.zeros((M, nb)); S = np.zeros((M, nb))
    for b in range(nb):
        lo, hi = BINS[b], BINS[b + 1]
        E[:, b] = np.clip(np.minimum(acap, hi) - lo, 0, None)
        sb = (acap >= lo) & (acap < hi)
        S[:, b] = sb; K[:, b] = ((fail_starts >= lo) & (fail_starts < hi)).sum(1) + sb
    x = np.log(np.sqrt(np.array(BINS[:-1]) * np.array(BINS[1:])))
    def slopes(Es, Ks, Ss):
        w = np.sqrt(Es)
        f = lambda yv: np.polyfit(x, np.log(yv), 1, w=w)[0]
        bh, ba, bp = f(Ss / Es), f(Ks / Es), f(Ss / Ks)
        return bh, ba, bp
    Et, Kt, St = E.sum(0), K.sum(0), S.sum(0)
    bh, ba, bp = slopes(Et, Kt, St)
    u, inv = np.unique(fam, return_inverse=True)
    Ef = np.zeros((u.size, nb)); Kf = np.zeros((u.size, nb)); Sf = np.zeros((u.size, nb))
    np.add.at(Ef, inv, E); np.add.at(Kf, inv, K); np.add.at(Sf, inv, S)
    rng = np.random.default_rng(seed); bs = np.empty((nboot, 3))
    for r in range(nboot):
        wgt = np.bincount(rng.integers(0, u.size, u.size), minlength=u.size).astype(float)
        bs[r] = slopes(wgt @ Ef, wgt @ Kf, wgt @ Sf)
    q = lambda j: [float(np.quantile(bs[:, j], 0.025)), float(np.quantile(bs[:, j], 0.975))]
    sa = bs[:, 1] / bs[:, 0]
    return {"h_per_1e3": (St / Et * 1e3).round(4).tolist(), "alpha_per_1e3": (Kt / Et * 1e3).round(4).tolist(),
            "p": (St / Kt).round(4).tolist(), "b_h": [float(bh)] + q(0), "b_alpha": [float(ba)] + q(1), "b_p": [float(bp)] + q(2),
            "S_alpha": [float(ba / bh), float(np.quantile(sa, 0.025)), float(np.quantile(sa, 0.975))]}


def summarize(z, fam_all):
    wr, ar, info, cfg = z["wr"], z["ar"], z["info"], z["cfg"]; M = len(cfg); fam = fam_all[cfg]
    wl = wr[:, :CAPW, 0]; wa = wr[:, :CAPW, 2]; wc = wr[:, :CAPW, 3]; ws = wr[:, :CAPW, 1]
    al = ar[:, :CAPA, 0]; as_ = ar[:, :CAPA, 1]
    fw = wr[:, CAPW, 0]; fa = ar[:, CAPA, 0]; fc = wr[:, CAPW, 3]
    one = np.ones(M)
    res = {"M": M, "edge": int(info[:, 4].sum()), "overflow_orbits": int((info[:, 2] > 0).sum()),
           "final_aligned_ge_104": int((fa >= 104).sum()), "final_a_le_l": bool((fa <= fw).all())}
    # H1 aligned success probability at 104
    nfa = (al >= 104).sum(1).astype(float)
    res["H1"] = fam_ratio(one, one + nfa, fam); res["H1_failures"] = int(nfa.sum())
    res["H1_verdict"] = verdict(res["H1"], 0.99, 0.97)
    # H2 the aligned success probability falls with explored cells: b_p of the aligned decomposition
    acap_w = wr[:, CAPW, 1]; acap_a = ar[:, CAPA, 1]
    dw = decomposition(np.where(wl >= 104, ws, -2), acap_w, fam)
    da = decomposition(np.where(al >= 104, as_, -2), acap_a, fam)
    res["H2"] = da["b_p"]
    res["H2_verdict"] = "支持" if da["b_p"][2] < 0 else ("支持せず" if da["b_p"][1] > 0 else "部分的")
    # reports
    rep = {"decomp_window_104": dw, "decomp_aligned_104": da}
    f104 = wl >= 104
    nonB = f104 & (wc != 1)
    rep["window_fail104_maxa_lt104"] = {"all": [int((f104 & (wa < 104)).sum()), int(f104.sum())],
                                        "B (forced, code check)": [int((f104 & (wc == 1) & (wa < 104)).sum()), int((f104 & (wc == 1)).sum())],
                                        "non-B": [int((nonB & (wa < 104)).sum()), int(nonB.sum())]}
    # B runs reaching window 100 and aligned 100 (survivorship; reported)
    sB = int(((fw >= 100) & (fc == 1) & (fa >= 100)).sum()); fB = int(((wl >= 100) & (wc == 1) & (wa >= 100)).sum())
    rep["B_reach100_and_aligned100"] = [sB, sB + fB]
    rep["B_failures_l100_l_minus_maxa"] = [list(map(int, t)) for t in zip(*np.unique((wl - wa)[(wl >= 100) & (wc == 1)], return_counts=True))]
    for L in (110, 114, 118, 122):
        kw = (wl >= L).sum(); rep[f"window_L{L}_p"] = [M / (M + kw), int(kw)]
    for L in (52, 104, 156, 208):
        kw = (wl >= L).sum(); ka = (al >= L).sum()
        rep[f"L{L}"] = {"window_p": M / (M + kw), "aligned_p": M / (M + ka), "window_failures": int(kw), "aligned_failures": int(ka)}
    rep["H2_by_class"] = {nm: [int((f104 & (wc == k)).sum()), int((f104 & (wc == k) & (wa < 104)).sum())]
                          for k, nm in ((0, "G"), (1, "B"), (2, "other"), (-1, "none"))}
    for k, nm in ((0, "G"), (1, "B")):
        s = int(((fw >= 100) & (fc == k)).sum()); f = int(((wl >= 100) & (wc == k)).sum())
        s2 = int(((fw >= 100) & (fc == k) & (fa >= 100)).sum()); f2 = int(((wl >= 100) & (wc == k) & (wa >= 100)).sum())
        rep[f"{nm}_window_reach100"] = [s, s + f, s / max(s + f, 1)]
        rep[f"{nm}_window_reach100_and_aligned100"] = [s2, s2 + f2, s2 / max(s2 + f2, 1)]
    res["report"] = rep
    return res


def check():
    T = np.load("trans_n5.npy").astype(np.int64); fam_all = np.load("family_n5.npy")
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)
    z = load(cf, T, "check")
    res = summarize(z, fam_all)
    print("expected (§3 / §11): window p104 0.9503 (failures 10,451), G 199,361/200,249, B 527/10,158; "
          "exploratory aligned p104 0.9976, aligned b_p about -0.017")
    print(json.dumps({k: v for k, v in res.items() if k != "report"}, ensure_ascii=False))
    print(json.dumps(res["report"]["L104"]), res["report"]["G_window_reach100"], res["report"]["B_window_reach100"])
    json.dump(res, open("align_confirm_check.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)


def samples():
    from drift_confirm import sample as s14
    from geom_confirm import sample as s17
    T, fam_all, cf14, cand14, badf14, s13 = s14()
    cf17 = s17()[2]
    f13 = json.load(open("fate_confirm_results.json", encoding="utf-8"))["families"]
    f17 = json.load(open("geom_confirm_results.json", encoding="utf-8"))["families"]
    assert int(np.unique(fam_all[s13]).size) == f13, "§13 sample not reproduced"
    assert int(np.unique(fam_all[cf17]).size) == f17, "§17 sample not reproduced"
    assert not np.isin(fam_all[cf17], fam_all[s13]).any(), "§13 and §17 samples share a family"
    return T, fam_all, np.asarray(s13, np.int64), cf17


def run(limit=None):
    T, fam_all, s13, s17 = samples()
    out = {}
    zs = {}
    for tag, cf in (("s13", s13), ("s17", s17)):
        z = load(cf, T, tag, limit)
        if z is None: return
        zs[tag] = z
    for tag in zs: out[tag] = summarize(zs[tag], fam_all)
    pooled = {k: np.concatenate([zs["s13"][k], zs["s17"][k]]) for k in ("cfg", "wr", "ar", "info")}
    out["pooled"] = summarize(pooled, fam_all)
    g = out["s13"]["report"]["G_window_reach100"]; b = out["s13"]["report"]["B_window_reach100"]
    out["code_check_s13_reproduces_fate"] = (g[0], g[1], b[0], b[1]) == (996911, 1001303, 2568, 51531)
    if not out["code_check_s13_reproduces_fate"]:
        for tag in ("pooled", "s13", "s17"): out[tag]["H1_verdict"] = out[tag]["H2_verdict"] = "無効（§13 の再現に失敗）"
    json.dump(out, open("align_confirm_results.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for tag in ("pooled", "s13", "s17"):
        print(tag, json.dumps({k: v for k, v in out[tag].items() if k != "report"}, ensure_ascii=False))


if __name__ == "__main__":
    if sys.argv[1] == "run": run(int(sys.argv[2]) if len(sys.argv) > 2 else None)
    else: check()
