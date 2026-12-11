import sys, numpy as np
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import density_sweep as ds, carryover as co
N = int(sys.argv[1])
master = np.random.default_rng(20261208)
seeds_all = {q: master.integers(1, 2**31 - 1, 2000).astype(np.int64) for q in [0.003, 0.01, 0.03, 0.1, 0.25, 0.5]}
for q in [0.003, 0.01, 0.03]:
    s = seeds_all[q][:N]; n = len(s)
    Ac = np.zeros((n, ds.GRID.size), np.int64); A = Ac.copy(); segl = np.zeros((n, ds.SEGCAP), np.int64); st = np.zeros((n, 6), np.int64)
    ds.batch(q, s, 8, ds.GRID, Ac, A, segl, st, ds.TOT_CAP)
    Acp = np.zeros((n, 3, co.GRID.size), np.int64); cell = np.zeros((n, 3, 6, 4), np.int64); pf = np.zeros((n, co.NF, 2), np.int64)
    bf = np.zeros((n, 6, co.NF), np.int64); Cs = np.zeros((n, 6)); hws = np.zeros((n, 2), np.int64); rk = np.full((n, co.SEGCAP), -3, np.int64); st2 = np.zeros((n, 5), np.int64)
    co.batch(q, s, 8, co.GRID, co.KS, Acp, cell, pf, bf, Cs, hws, rk, st2, co.TOT_CAP)
    print(q, "K0==A_c all points:", np.array_equal(Acp[:, 0], Ac), "nseg equal:", np.array_equal(st[:, 3], st2[:, 3]),
          "chaos steps per real (should be 1e5):", np.unique(cell.sum((1, 2))[:, 0]), "full:", st2[:, 4].min(),
          "gamma_c:", round(co.fit(co.GRID.astype(float), Acp[:, 0].mean(0).astype(float), 1e3, 1e5), 4))
