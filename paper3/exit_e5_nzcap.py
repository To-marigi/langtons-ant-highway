"""E5 follow-up (exploratory): the 9 target runs with an extended mine (K=520) that were captured. Re-records the chunks
that hold them, keeping rows, and prints entrance, first-mine step, class of the first-mine cell and K counts."""
import os, sys, numpy as np
sys.path.insert(0, os.getcwd())
import paper3.exit_e5 as E
from paper3.exit_rec import *
r, cells = E.ranks_cells(E.SEED, E.M_RUN)
for k in range(E.M_RUN // E.CS):
    z = np.load(f"{E.RAW}_{k}.npz")
    if z["ident"][:, 1].sum() == 0: continue
    sl = slice(k * E.CS, (k + 1) * E.CS)
    R, o, e5, ov = simulate(cells[sl], 5, rcap=400)
    assert np.array_equal(o, z["out"]) and np.array_equal(e5, z["e5"])
    pre = R[R[:, 1 + C_TBIRTH] <= o[R[:, 0], 1]]
    x = pre[(pre[:, 1 + C_M0 + NK - 1] > 0) & (pre[:, 1 + C_FINAL] == LCAP)]
    for q in x:
        print(f"chunk {k} orbit {q[0]} rank {r[k * E.CS + q[0]]}: entrance {q[1 + C_J]}, first mine s {q[1 + C_FMS]}, cell class {q[1 + C_FMCLS]} "
              f"(0 visited, 1 untouched black, 2 never-visited white), mines by K {[int(q[1 + C_M0 + i]) for i in range(NK)]}, A_birth {q[1 + C_ABIRTH]}")
