"""E5 post-hoc sensitivity (not preregistered). Re-records the judged E5 sample in sub-chunks with the interval log and all
target-run rows, and recomputes the X1 sufficient statistics under two cuts:
  pre  : intervals that started at or before the capture run's start (the preregistered cut; must equal e5_run_<k>.npz)
  incl : intervals that started at or before the capture run's rel-22 read (the interval holding the capture run's mark kept)
Also counts orbits whose capture-run mark falls in an interval cut by 'pre'.
  python paper3/exit_e5_sens.py   (from the repository root) -> paper3/e5/e5_sens_<k>.npz, paper3/e5/e5_sens.json
"""
import json, math, os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
import paper3.exit_e5 as E
from paper3.exit_rec import simulate, NK, KS, LCAP, ALO, AHI, C_T22, C_M0, C_TBIRTH, C_FINAL
SUB = 10_000


def stats(o, R, ivo, i, cut):
    st = ivo[i, :o[i, 6], 0]; sa = ivo[i, :o[i, 6], 1]
    rr = R[R[:, 0] == i]
    S = np.zeros((NK + 1, 5))
    for q in range(len(st)):
        if st[q] > cut: break
        if not (ALO <= sa[q] < AHI): continue
        t1 = st[q + 1] if q + 1 < len(st) else 1 << 62
        inq = rr[(rr[:, 1 + C_T22] >= st[q]) & (rr[:, 1 + C_T22] < t1)]
        x = math.log(sa[q])
        for k in range(NK + 1):
            y = float(len(inq) > 0) if k == NK else float((inq[:, 1 + C_M0 + k] == 0).any())
            S[k] += [1.0, x, y, x * x, x * y]
    return S


def main():
    r, cells = E.ranks_cells(E.SEED, E.M_RUN)
    for k in range(E.M_RUN // E.CS):
        fn = f"paper3/e5/e5_sens_{k}.npz"
        if os.path.exists(fn): continue
        ref = np.load(f"{E.RAW}_{k}.npz")
        P = []; I = []; cutn = 0; maxiv = 0
        for j in range(0, E.CS, SUB):
            sl = slice(k * E.CS + j, k * E.CS + j + SUB)
            R, o, e5, ov, ivo = simulate(cells[sl], 5, rcap=400, ivlog=4096)
            assert ov == 0 and o[:, 6].max() <= 4096
            maxiv = max(maxiv, int(o[:, 6].max()))
            for i in range(len(o)):
                if o[i, 2] < ALO: P.append(np.zeros((NK + 1, 5))); I.append(np.zeros((NK + 1, 5))); continue
                cr = R[(R[:, 0] == i) & (R[:, 1 + C_FINAL] == LCAP) & (R[:, 1 + C_TBIRTH] == o[i, 1])]
                t22 = int(cr[0, 1 + C_T22]) if len(cr) else int(o[i, 1])
                P.append(stats(o, R, ivo, i, o[i, 1])); I.append(stats(o, R, ivo, i, t22))
                st = ivo[i, :o[i, 6], 0]
                if len(cr) and np.searchsorted(st, t22, side="right") - 1 > np.searchsorted(st, o[i, 1], side="right") - 1: cutn += 1
        P = np.array(P); I = np.array(I)
        assert np.allclose(P, ref["e5"], rtol=1e-12, atol=1e-9), "pre cut does not reproduce the judged run"
        np.savez_compressed(fn + ".tmp.npz", pre=P, incl=I, cut=cutn, maxiv=maxiv); os.replace(fn + ".tmp.npz", fn)
        print(f"{fn}: reproduced judged statistics; orbits with the capture mark cut by the preregistered rule {cutn}", flush=True)
    P = np.concatenate([np.load(f"paper3/e5/e5_sens_{k}.npz")["pre"] for k in range(E.M_RUN // E.CS)])
    I = np.concatenate([np.load(f"paper3/e5/e5_sens_{k}.npz")["incl"] for k in range(E.M_RUN // E.CS)])
    cut = sum(int(np.load(f"paper3/e5/e5_sens_{k}.npz")["cut"]) for k in range(E.M_RUN // E.CS))
    res = {"orbits_capture_mark_cut": cut}
    for name, S in (("pre", P), ("incl", I)):
        keep = S[:, 0, 0] > 0; Sk = S[keep]; no = Sk.shape[0]; out = {}
        for k in range(NK + 1):
            kk = "any" if k == NK else f"K={int(KS[k])}"
            est = E.slope_stats(Sk[:, k]); bs = []
            for b in range(1000):
                w = np.bincount(np.random.default_rng([1, b]).integers(0, no, no), minlength=no).astype(float)
                bs.append(E.slope_stats(Sk[:, k], w))
            out[kk] = dict(est=float(est), lo=float(np.quantile(bs, .025)), hi=float(np.quantile(bs, .975)),
                           share=float(Sk[:, k, 2].sum() / Sk[:, k, 0].sum()), intervals=float(Sk[:, k, 0].sum()))
        res[name] = out
    json.dump(res, open("paper3/e5/e5_sens.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
