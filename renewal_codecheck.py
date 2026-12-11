"""Code checks for renewal.py: (1) A_c identical to density_sweep.py on the same seeds;
(2) for realizations without highways, M_cont = M0 = M1 exactly; (3) a_inv(a(k)) == k."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import density_sweep as ds, renewal as rn
s = np.random.default_rng(5).integers(1, 2**31 - 1, 64).astype(np.int64)
for q in (0.003, 0.03):
    n = s.size
    Ac = np.zeros((n, ds.GRID.size), np.int64); A = Ac.copy(); segl = np.zeros((n, ds.SEGCAP), np.int64); st = np.zeros((n, 6), np.int64)
    ds.batch(q, s, 8, ds.GRID, Ac, A, segl, st, ds.TOT_CAP)
    Ac2 = np.zeros((n, rn.GRID.size), np.int64); pf = np.zeros((n, rn.NF, 2), np.int64)
    eps = np.zeros((n, rn.EPCAP), np.int64); epr = np.full((n, rn.EPCAP), -1, np.int64); st2 = np.zeros((n, 6), np.int64)
    rn.batch(q, s, 8, rn.GRID, Ac2, pf, eps, epr, st2, rn.TOT_CAP)
    print(q, "A_c identical:", np.array_equal(Ac, Ac2), "epochs == closed segments:", np.array_equal(st2[:, 3], np.minimum(st[:, 3], 10**9)) or "differs (ok if final open segment)",
          "P steps == plen:", np.array_equal(pf[:, :, 0].sum(1), st2[:, 5]))
    tab, kmax, c, g = rn.build_a(pf.sum(0), st2[:, 5])
    out = np.zeros((n, 3, rn.GRID.size)); ext = np.zeros((n, 1))
    rn.predict_all(np.arange(n), eps, epr, st2[:, 3].copy(), rn.GRID, tab, kmax, c, g, out, ext)
    z = st2[:, 3] == 0
    print("   no-highway realizations:", int(z.sum()), "models equal:", bool(np.allclose(out[z, 0], out[z, 1]) and np.allclose(out[z, 0], out[z, 2])) if z.any() else None)
    ks = np.array([1.0, 7.5, 100.0, kmax * 0.9, kmax * 1.5, kmax * 5.0])
    print("   a_inv(a(k)) - k:", np.round([rn.a_inv(rn.a_eval(k, tab, kmax, c, g), tab, kmax, c, g) - k for k in ks], 6), "kmax", kmax, "g", round(g, 3))
