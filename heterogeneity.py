"""Drift decomposition h_b = alpha_b * p_b on the explored-cell clock (PREREG_heterogeneity.md).
The per-orbit run recorder is attempts.py's `one`, copied with a variable record cap (CAP = runs.shape[0]).
  python heterogeneity.py check    : aggregation code on the §5 sample (attempts_200000.npz), not judged
  python heterogeneity.py run      : judged run, seed 20261213, 1,000,000 configurations (chunks of 100,000)
"""
import sys, os, json, time
import numpy as np
from numba import njit, prange
from ke_cert import standard_word, code

MARGIN = 20; LMIN = 52; CAPN = 256
BINS = np.array([1000, 1500, 2000, 2500, 3000, 4000, 6000], np.int64)
LS = (52, 104, 156)
SEED = 20261213; M_RUN = 1_000_000; CHUNK = 100_000
RAW = "attempts_heterogeneity.npz"


@njit(cache=True)
def one(cfg, T, legal, G, runs, info):
    CAP = runs.shape[0]
    g = np.zeros((G, G), np.uint8); vis = np.zeros((G, G), np.uint8)
    o = G // 2
    for i in range(25):
        if (cfg >> i) & 1:
            g[o + i // 5 - 2, o + i % 5 - 2] = 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    rx = np.zeros(104, np.int64); ry = np.zeros(104, np.int64)
    x = 0; y = 0; d = 0; cd = 0; area = 0
    mnx = -2; mxx = 2; mny = -2; mxy = 2
    lastv = 8; area_start = 0
    nr = 0; over = 0
    A_T = 0
    for t in range(T + 300):
        a = lastv + 1
        if t == a: area_start = area
        if t == T: A_T = area
        if vis[o + y, o + x] == 0:
            vis[o + y, o + x] = 1; area += 1
        rx[t % 104] = x; ry[t % 104] = y
        c = g[o + y, o + x]
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9 and not legal[cd]:
            run = t - lastv - 1
            if run >= LMIN:
                if nr < CAP - 1:
                    runs[nr, 0] = run; runs[nr, 1] = area_start
                    nr += 1
                else:
                    over += 1
            lastv = t
        x += DX[d]; y += DY[d]
        if abs(x) > o - 40 or abs(y) > o - 40:
            info[1] = -1; return
        if x < mnx: mnx = x
        if x > mxx: mxx = x
        if y < mny: mny = y
        if y > mxy: mxy = y
    runs[CAP - 1, 0] = (T + 300) - lastv - 1; runs[CAP - 1, 1] = area_start
    info[0] = nr; info[1] = over; info[2] = A_T; info[3] = lastv


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, legal, G, runs, info):
    for i in prange(cfgs.size):
        one(cfgs[i], Ts[i], legal, G, runs[i], info[i])


def per_orbit_matrix(A_T, nr, fail_len, fail_area, fin_len):
    """Per-orbit contributions: columns = E (6 bins), then for each L: K (6), S (6). fail_* are lists per orbit (flat + offsets)."""
    nb = BINS.size - 1
    n = A_T.size
    lo = BINS[:-1][None, :]; hi = BINS[1:][None, :]
    E = np.clip(np.minimum(A_T[:, None], hi) - lo, 0, hi - lo).astype(float)
    sb = np.searchsorted(BINS, A_T, side="right") - 1          # success bin
    insb = (sb >= 0) & (sb < nb)
    cols = [E]
    owner = np.repeat(np.arange(n), nr)
    fb = np.searchsorted(BINS, fail_area, side="right") - 1
    for L in LS:
        S = np.zeros((n, nb)); ok = insb & (fin_len >= L)
        S[np.nonzero(ok)[0], sb[ok]] = 1.0
        K = S.copy()
        m = (fail_len >= L) & (fb >= 0) & (fb < nb)
        np.add.at(K, (owner[m], fb[m]), 1.0)
        cols += [K, S]
    return np.hstack(cols)


def decompose(tot):
    nb = BINS.size - 1
    E = tot[:nb]
    x = np.log(np.sqrt(BINS[:-1] * BINS[1:]).astype(float))
    w = E / E.sum()
    xm = (w * x).sum()
    def slope(y):
        ym = (w * y).sum()
        return float((w * (x - xm) * (y - ym)).sum() / (w * (x - xm) ** 2).sum())
    out = {}
    for j, L in enumerate(LS):
        K = tot[nb * (1 + 2 * j): nb * (2 + 2 * j)]; S = tot[nb * (2 + 2 * j): nb * (3 + 2 * j)]
        h = S / E; al = K / E; p = S / K
        bh, ba, bp = slope(np.log(h)), slope(np.log(al)), slope(np.log(p))
        lh, la, lp = np.log(h), np.log(al), np.log(p)
        lhm = (w * lh).sum(); vh = (w * (lh - lhm) ** 2).sum()
        cov_a = (w * (lh - lhm) * (la - (w * la).sum())).sum()
        out[L] = dict(h=h * 1e3, alpha=al * 1e3, p=p, b_h=bh, b_alpha=ba, b_p=bp, S_alpha=ba / bh,
                      var_share_alpha=cov_a / vh, dlogp=bp * np.log(6000 / 1000), half_drift=bh * np.log(6000 / 1000) / 2,
                      identity_maxerr=float(np.abs(h - al * p).max()), K=K, S=S)
    out["E"] = E
    return out


def flatten(runs, info):
    nr = info[:, 0]; CAP = runs.shape[1]
    idx = np.arange(CAP - 1)[None, :]
    v = idx < nr[:, None]
    return nr, runs[:, :CAP - 1, 0][v], runs[:, :CAP - 1, 1][v], runs[:, CAP - 1, 0]


def legal_table():
    W = standard_word()
    legal = np.zeros(1024, np.bool_)
    for c in {code((W + W)[i:i + 10]) for i in range(104)}: legal[c] = True
    return legal


def check():
    z = np.load("attempts_200000.npz")
    runs, info = z["runs"], z["info"]
    nr, fl, fa, fin = flatten(runs[:, :, :2], info)
    A_T = info[:, 2]
    # all-A totals vs §5
    for L in (104,):
        K = ((fl >= L).sum() + (fin >= L).sum()); S = (fin >= L).sum()
        print(f"L={L}: alpha = {K / A_T.sum() * 1e3:.4f} /1000 cells, p = {S / K:.4f}  (§5: 1.72, 0.950)")
    mat = per_orbit_matrix(A_T, nr, fl, fa, fin)
    D = decompose(mat.sum(0))
    for L in LS:
        d = D[L]
        print(L, "identity max err", d["identity_maxerr"], "h", np.round(d["h"], 3), "alpha", np.round(d["alpha"], 3), "p", np.round(d["p"], 4))
    print("E", D["E"].astype(int), "(code check only; no verdict from this sample)")


def run():
    T = np.load("trans_n5.npy").astype(np.int64)
    fam = np.load("family_n5.npy")
    if not os.path.exists(RAW):
        old = np.concatenate([np.load("attempts_200000.npz")["cfg"], np.load("area_sample_n5.npy")[0]]).astype(np.int64)
        bad = np.zeros(fam.max() + 1, np.bool_); bad[fam[old]] = True
        cand = np.nonzero(~bad[fam])[0]
        rng = np.random.default_rng(SEED)
        cf = rng.choice(cand, M_RUN, replace=False).astype(np.int64)
        legal = legal_table()
        parts = []
        for s in range(0, M_RUN, CHUNK):
            c = cf[s:s + CHUNK]
            runs = np.full((c.size, CAPN, 2), -1, np.int64); info = np.zeros((c.size, 4), np.int64)
            t0 = time.time(); batch(c, T[c], legal, 1024, runs, info)
            nr, fl, fa, fin = flatten(runs, info)
            parts.append((info.copy(), fl.astype(np.int32), fa.astype(np.int32), fin))
            print(f"chunk {s // CHUNK}: {time.time() - t0:.0f}s, overflow {int((info[:, 1] > 0).sum())}, edge {int((info[:, 1] < 0).sum())}, max runs {int(nr.max())}", flush=True)
        info = np.concatenate([p[0] for p in parts])
        np.savez_compressed(RAW + ".tmp.npz", cfg=cf, excluded_families=int(bad.sum()), n_candidates=cand.size,
                            info=info, fl=np.concatenate([p[1] for p in parts]), fa=np.concatenate([p[2] for p in parts]),
                            fin=np.concatenate([p[3] for p in parts]))
        os.replace(RAW + ".tmp.npz", RAW)
    z = np.load(RAW)
    cf, info, fl, fa, fin = z["cfg"], z["info"], z["fl"].astype(np.int64), z["fa"].astype(np.int64), z["fin"]
    res = dict(seed=SEED, M=int(cf.size), n_candidates=int(z["n_candidates"]), excluded_families=int(z["excluded_families"]),
               overflow=int((info[:, 1] > 0).sum()), edge=int((info[:, 1] < 0).sum()), max_runs=int(info[:, 0].max()),
               final_run_lt_156=int((fin < 156).sum()))
    if res["overflow"] or res["edge"]:
        print(json.dumps(res)); raise SystemExit("overflow/edge > 0: rerun with a larger cap (preregistered)")
    A_T = info[:, 2]
    mat = per_orbit_matrix(A_T, info[:, 0], fl, fa, fin)
    famid = np.unique(fam[cf], return_inverse=True)[1]
    F = famid.max() + 1
    fmat = np.zeros((F, mat.shape[1])); np.add.at(fmat, famid, mat)
    res["families_in_sample"] = int(F)
    D = decompose(fmat.sum(0))
    rng = np.random.default_rng(4)
    boots = []
    for _ in range(1000):
        wts = np.bincount(rng.integers(0, F, F), minlength=F).astype(float)
        boots.append(decompose(wts @ fmat))
    q = lambda a: [round(float(np.quantile(a, .025)), 4), round(float(np.quantile(a, .975)), 4)]
    res["E"] = D["E"].astype(int).tolist()
    for L in LS:
        d = D[L]; e = {}
        for k in ("b_h", "b_alpha", "b_p", "S_alpha", "var_share_alpha", "dlogp", "half_drift"):
            e[k] = round(float(d[k]), 4); e[k + "_CI95"] = q([b[L][k] for b in boots])
        for k in ("h", "alpha", "p"):
            e[k] = np.round(d[k], 4).tolist()
            arr = np.array([b[L][k] for b in boots])
            e[k + "_CI95"] = [np.round(np.quantile(arr, .025, 0), 4).tolist(), np.round(np.quantile(arr, .975, 0), 4).tolist()]
        e["K"] = d["K"].astype(int).tolist(); e["S"] = d["S"].astype(int).tolist()
        e["identity_maxerr"] = d["identity_maxerr"]
        res[f"L{L}"] = e
    d = res["L104"]
    lo, hi = d["b_h_CI95"]
    if hi >= 0:
        verdict = "判定不能（ドリフトが検出されない）"
    elif d["S_alpha_CI95"][0] > 0.5:
        verdict = "ドリフトは主に試行の頻度の側（支持）"
    elif d["S_alpha_CI95"][1] < 0.5:
        verdict = "ドリフトは主に成功確率の側（支持せず、逆向き）"
    else:
        verdict = "どちらが主か決められない"
    res["verdict_L104"] = verdict
    res["dlogp_CI_contains_half_drift"] = bool(d["dlogp_CI95"][0] <= d["half_drift"] <= d["dlogp_CI95"][1])
    with open("heterogeneity_results.json", "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False)
    print(json.dumps({k: res[k] for k in ("M", "overflow", "edge", "max_runs", "families_in_sample", "verdict_L104")}, ensure_ascii=False))
    print("L104", {k: d[k] for k in ("b_h", "b_h_CI95", "b_alpha", "b_p", "S_alpha", "S_alpha_CI95", "dlogp", "dlogp_CI95", "half_drift")})


if __name__ == "__main__":
    {"check": check, "run": run}[sys.argv[1]]()
