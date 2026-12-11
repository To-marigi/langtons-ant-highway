"""Exploratory pass (not preregistered) for extending the A range: sparse L x L boxes (each cell black with prob rho).
Uses explore_bigbox2.one / batch (target runs with A_birth >= 2000). Chunks of 500 orbits.
  python explore_sparse.py sim <L> <rho> <n> <seed>   ->  explore_sparse_<L>_<rho>_<seed>.npz
  python explore_sparse.py ana <file>
"""
import sys, time
import numpy as np
import explore_bigbox2 as bb

def sim(L, rho, n, seed):
    rows_l = []; out_l = []; over = 0
    for k in range(0, n, 500):
        r, o, ov = bb.simulate(L, rho, min(500, n - k), seed * 1000 + k // 500)
        r[:, 0] += k; rows_l.append(r); out_l.append(o); over += ov
    np.savez_compressed(f"explore_sparse_{L}_{rho}_{seed}.npz", rows=np.concatenate(rows_l), out=np.concatenate(out_l), overflow=over)

def slope(y, x, g, m, w):
    ww = w[m]; xx = x[m]; yy = y[m]; gg = np.unique(g[m], return_inverse=True)[1]; n = gg.max() + 1
    sw = np.bincount(gg, ww, n); sw[sw == 0] = 1
    dx = xx - (np.bincount(gg, ww * xx, n) / sw)[gg]; dy = yy - (np.bincount(gg, ww * yy, n) / sw)[gg]
    return float((ww * dx * dy).sum() / (ww * dx * dx).sum())

def ana(fn):
    z = np.load(fn); R = z["rows"].astype(np.int64); out = z["out"]
    orb = R[:, 0]; ent = R[:, 1]; A = R[:, 2].astype(float); s = (R[:, 3] == 114).astype(float); C = R[:, 5] == 0; Z = R[:, 4] == 0
    x = np.log(A); no = out.shape[0]
    print(fn, "orbits", no, "captured", int((out[:, 2] == 1).sum()), "overflow", int(z["overflow"]), "runs", len(R))
    print(" identity: Z&fail", int((Z & (s == 0)).sum()), "notZ&succ", int((~Z & (s == 1)).sum()), "of notZ", int((~Z).sum()))
    rng = np.random.default_rng(1)
    def ci(fun):
        e = fun(np.ones(len(R))); bs = []
        for _ in range(200):
            w = np.bincount(rng.integers(0, no, no), minlength=no).astype(float)[orb]; bs.append(fun(w))
        return f"{e:+.4f} [{np.quantile(bs, .025):+.4f}, {np.quantile(bs, .975):+.4f}]"
    for a, b in ((2000, 8000), (8000, 64000), (2000, 64000), (16000, 64000)):
        m = (A >= a) & (A < b)
        print(f" A [{a},{b}): runs {m.sum()} C {(m & C).sum()} | F1 slope (C, entrance FE) {ci(lambda w: slope(s, x, ent, m & C, w))}"
              f" | all-runs slope {ci(lambda w: slope(s, x, ent, m, w))} | C-share slope {ci(lambda w: slope(C.astype(float), x, ent, m, w))}")
    E = [2000, 4000, 8000, 16000, 32000, 64000]
    print(" by bin: " + "; ".join(f"[{a},{b}) n {((A >= a) & (A < b) & C).sum()} succ|C {s[(A >= a) & (A < b) & C].mean():.4f} Cshare {C[(A >= a) & (A < b)].mean():.3f}"
                                  for a, b in zip(E[:-1], E[1:])))

if __name__ == "__main__":
    if sys.argv[1] == "sim": sim(int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
    else: ana(sys.argv[2])
