"""Lock-in length L* in Ke's language (L10 = cyclic 10-factors of the standard word, 84 words).
For each n=5 box configuration: run until transient T (from trans_n5.npy) + 300, mark violation
times t (window of turns t-9..t not in L10, t >= 9). Between consecutive violations lies a legal
run; its length = number of steps strictly between them. Report:
  * L* = longest legal run that ENDS in a violation (i.e., failed to lock in), with the black mass
    at its start and Ke's horizon 12 m + 212;
  * the number of violations per orbit vs transient and vs new cells (defect production rate);
  * sanity: the last violation is < T + 9 for every orbit (Ke 3.8 / standard entry).
Population: random sample + the longest transients (both flagged)."""
import sys, json
import numpy as np
from numba import njit, prange
from ke_cert import standard_word, code


@njit(cache=True)
def one(cfg, n, T, legal, G, maxrun_out):
    g = np.zeros((G, G), np.uint8); vis = np.zeros((G, G), np.uint8)
    o = G // 2; h = n // 2; mass = 0
    for i in range(n * n):
        if (cfg >> i) & 1:
            g[o + i // n - h, o + i % n - h] = 1; mass += 1
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; cd = 0
    lastv = -1; nviol = 0; area = 0
    best = -1; best_m = 0; best_start = 0
    mass_at = mass  # mass right after the last violation
    for t in range(T + 300):
        if vis[o + y, o + x] == 0:
            vis[o + y, o + x] = 1; area += 1
        c = g[o + y, o + x]
        tr = 1 if c == 0 else 0
        cd = ((cd << 1) | tr) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        mass += 1 if c == 0 else -1
        if t >= 9 and not legal[cd]:
            run = t - lastv - 1
            if lastv >= 0 and run > best:
                best = run; best_m = mass_at; best_start = lastv + 1
            lastv = t; nviol += 1; mass_at = mass
        x += DX[d]; y += DY[d]
    maxrun_out[0] = best; maxrun_out[1] = best_m; maxrun_out[2] = best_start
    maxrun_out[3] = lastv; maxrun_out[4] = nviol; maxrun_out[5] = area


@njit(parallel=True, cache=True)
def batch(cfgs, Ts, n, legal, G):
    out = np.zeros((cfgs.size, 6), np.int64)
    for i in prange(cfgs.size):
        one(cfgs[i], n, Ts[i], legal, G, out[i])
    return out


if __name__ == "__main__":
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
    W = standard_word()
    L10 = {code((W + W)[i:i + 10]) for i in range(104)}
    # code() uses R=1 as bit; in the simulation tr=1 means white = R. Same convention.
    legal = np.zeros(1024, np.bool_)
    for c in L10: legal[c] = True
    T = np.load("trans_n5.npy").astype(np.int64)
    rng = np.random.default_rng(5)
    samp = rng.choice(T.size, M, replace=False).astype(np.int64)
    top = np.argsort(T)[-2000:].astype(np.int64)
    res = {}
    for name, cf in (("random", samp), ("longest2000", top)):
        G = 1024 if name == "random" else 2048
        out = batch(cf, T[cf], 5, legal, G)
        best, bm, bs, lastv, nv, area = out.T
        i = int(np.argmax(best))
        late = int(np.sum(lastv >= T[cf] + 9))
        r = dict(n=int(cf.size), L_star=int(best[i]), L_star_cfg=int(cf[i]), L_star_T=int(T[cf][i]),
                 mass_at_start=int(bm[i]), ke_horizon=int(12 * bm[i] + 212), start=int(bs[i]),
                 runs_ge_100=int(np.sum(best >= 100)), runs_ge_200=int(np.sum(best >= 200)),
                 max_ratio_run_over_horizon=float(np.max(best / (12 * bm + 212))),
                 last_violation_after_T_plus_9=late,
                 viol_per_step_median=float(np.median(nv / np.maximum(T[cf], 1))),
                 viol_per_newcell_median=float(np.median(nv / np.maximum(area, 1))),
                 quantiles_L=[int(np.quantile(best, q)) for q in (.5, .9, .99, .999, 1.0)])
        # defect rate vs transient (does the per-new-cell rate decline for long orbits?)
        Tc = T[cf]
        bins = [0, 2000, 5000, 10000, 20000, 50000, 10**7]
        r["viol_per_newcell_by_T"] = []
        for a, b in zip(bins[:-1], bins[1:]):
            mk = (Tc >= a) & (Tc < b)
            if mk.sum():
                r["viol_per_newcell_by_T"].append([a, b, int(mk.sum()), float(np.mean(nv[mk] / area[mk])),
                                                   float(np.mean(nv[mk] / np.maximum(Tc[mk], 1)))])
        res[name] = r
        print(name, json.dumps(r), flush=True)
    json.dump(res, open("ke_lockin.json", "w"), indent=1)
