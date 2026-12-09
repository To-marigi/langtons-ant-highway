"""CPU cross-check of the sampled ranks (every sample_every-th) of a sparse run."""
import sys, json
import numpy as np
from ant_cpu import run_cells
from ant_sparse import unrank
m = int(sys.argv[1]); k = int(sys.argv[2]); lim = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
out = json.load(open(f"sparse_m{m}_k{k}.json")); smp = np.load(f"sample_m{m}_k{k}.npy")
se = out["sample_every"]; N = m * m; h = m // 2
rows = [i for i in range(len(smp)) if smp[i, 0] >= 0]
step = max(1, len(rows) // lim)
bad = 0; cnt = 0
for i in rows[::step]:
    cells = unrank(i * se, k, N)
    xs = np.array([p % m - h for p in cells], np.int64); ys = np.array([p // m - h for p in cells], np.int64)
    st, tc, x, y, d, s = run_cells(xs, ys, h, 2_000_000, 2048, 9)
    tr = s - 103 if st == 1 else tc
    cnt += 1
    if st != smp[i, 0] or (st == 1 and tr != smp[i, 1]):
        bad += 1; print("MISMATCH rank", i * se, (st, tr), tuple(smp[i]))
# also the argmax
cells = out["argmax_cells"]
xs = np.array([p % m - h for p in cells], np.int64); ys = np.array([p // m - h for p in cells], np.int64)
st, tc, x, y, d, s = run_cells(xs, ys, h, 5_000_000, 4096, 9)
print(f"m={m} k={k}: checked {cnt} sampled configs, mismatches {bad}; argmax cpu=({st},{s-103}) gpu={out['max_transient']}")
