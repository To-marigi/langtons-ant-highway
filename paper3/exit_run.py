"""Drivers for exit_rec (paper3 E1-E4). Run from the repository root.
  python paper3/exit_run.py check [N]   : code check on the first N s5 configs against explore_frontier records
  python paper3/exit_run.py s5          : 5x5 s5 sample (seed 11, 200,000 configs, T known) -> paper3/exit/s5_<k>.npz
  python paper3/exit_run.py k6s         : 11x11 k=6 census sample (50,001 ranks, T known) -> paper3/exit/k6s_<k>.npz
  python paper3/exit_run.py sparse      : F29 sparse boxes, seed 4242, 2,000 orbits (as explore_break) -> paper3/exit/sparse_<k>.npz
Chunks are saved atomically and skipped on rerun.
"""
import glob, json, os, sys, time
import numpy as np
sys.path.insert(0, os.getcwd())
from paper3.exit_rec import simulate, C_J, C_ABIRTH, C_LEN114, C_NMIS, C_P2V, C_OUT, C_TBIRTH
MAIN = "."
OUT = "paper3/exit"


def cells5(c):
    b = [i for i in range(25) if (int(c) >> i) & 1]
    return np.array([i % 5 - 2 for i in b], np.int64), np.array([i // 5 - 2 for i in b], np.int64)


def s5():
    T = np.load(f"{MAIN}/trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False).astype(np.int64)
    return cf, T[cf]


def k6s():
    from ant_sparse import unrank
    smp = np.load("sample_m11_k6.npy"); se = json.load(open("sparse_m11_k6.json"))["sample_every"]
    idx = np.nonzero(smp[:, 0] == 1)[0]; ranks = idx * se
    cells = []
    for r in ranks:
        c = unrank(int(r), 6, 121); cells.append((np.array([p % 11 - 5 for p in c], np.int64), np.array([p // 11 - 5 for p in c], np.int64)))
    return ranks, smp[idx, 1].astype(np.int64), cells


def chunks(name, cells, h, T, cs, tmax=10_000_000, G=1024):
    os.makedirs(OUT, exist_ok=True)
    for k in range((len(cells) + cs - 1) // cs):
        fn = f"{OUT}/{name}_{k}.npz"
        if os.path.exists(fn): continue
        t0 = time.time(); sl = slice(k * cs, (k + 1) * cs)
        R, o, e5, ov = simulate(cells[sl], h, tmax=tmax, G=G)
        R[:, 0] += k * cs
        np.savez_compressed(fn + ".tmp.npz", rows=R, out=o, T=T[sl] if T is not None else np.full(len(o), -1), overflow=ov)
        os.replace(fn + ".tmp.npz", fn)
        print(f"{fn}: {time.time() - t0:.0f}s orbits {len(o)} runs {len(R)} overflow {ov} edge {(o[:, 0] == -1).sum()} tmax {(o[:, 0] == 0).sum()}", flush=True)


def check(n):
    cf, T = s5(); cf = cf[:n]; T = T[:n]
    R, o, e5, ov = simulate([cells5(c) for c in cf], 2)
    z = [np.load(f) for f in sorted(glob.glob(f"{MAIN}/explore_frontier_raw_200000_*.npz"), key=lambda f: int(f.split("_")[-1].split(".")[0]))]
    E = np.concatenate([q["rows"] for q in z]).astype(np.int64); E = E[np.isin(E[:, 0], cf)]
    # explore_frontier row: [cfg, j, A_birth, len, n_mis, fq, cos, ..., khole (22), t_end (23), t_birth (24)]
    bad = 0
    for i, c in enumerate(cf):
        mine = R[R[:, 0] == i]; mine = mine[mine[:, 1 + C_TBIRTH] <= T[i] + 50][:160]
        ref = E[E[:, 0] == c]
        ok = len(mine) == len(ref) and np.array_equal(mine[:, 1 + C_J], ref[:, 1]) and np.array_equal(mine[:, 1 + C_ABIRTH], ref[:, 2]) \
            and np.array_equal(mine[:, 1 + C_LEN114], ref[:, 3]) and np.array_equal(mine[:, 1 + C_NMIS], ref[:, 4]) \
            and np.array_equal(mine[:, 1 + C_TBIRTH], ref[:, 24]) and np.array_equal(mine[:, 1 + C_P2V], (ref[:, 22] > 1).astype(np.int64)) \
            and np.array_equal(mine[:, 1 + C_OUT], (ref[:, 6] <= 0).astype(np.int64))
        if not ok:
            bad += 1
            if bad < 5: print("MISMATCH", i, c, len(mine), len(ref))
    print(f"check: {n} configs, {len(E)} reference runs, mismatching configs {bad}; s-103 != T: {(o[:, 3] - 103 != T).sum()}; "
          f"status {np.unique(o[:, 0], return_counts=True)}; bbox fail {(o[:, 8] != 0).sum()}; overflow {ov}")
    return bad == 0 and (o[:, 3] - 103 == T).all()


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "check": sys.exit(0 if check(int(sys.argv[2]) if len(sys.argv) > 2 else 2000) else 1)
    if m == "s5":
        cf, T = s5(); chunks("s5", [cells5(c) for c in cf], 2, T, 20000)
    if m == "k6s":
        ranks, T, cells = k6s(); chunks("k6s", cells, 5, T, 10000)
    if m == "sparse":
        cells = []
        for k in range(4):
            B = np.random.default_rng(4242 * 1000 + k).random((500, 401, 401)) < 0.01
            for b in B:
                yy, xx = np.nonzero(b); cells.append((xx - 200, yy - 200))
        chunks("sparse", cells, 200, None, 500, tmax=40_000_000, G=2048)
