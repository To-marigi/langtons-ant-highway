"""Cross-check GPU results against the CPU reference, and check certified highways persist."""
import sys
import numpy as np
from ant_cpu import run as cpu_run, trace_positions

n = int(sys.argv[1]); samples = int(sys.argv[2]) if len(sys.argv) > 2 else 0
status = np.load(f"status_n{n}.npy"); trans = np.load(f"trans_n{n}.npy")
total = status.size
rng = np.random.default_rng(1)
idx = np.arange(total) if samples == 0 else rng.choice(total, samples, replace=False)
bad = 0
for c in idx:
    st, tc, x, y, d, s = cpu_run(int(c), n, 2_000_000, 2048, 9)
    g_st = status[c] & 15
    g_tr = trans[c]
    c_tr = s - 103 if st == 1 else tc
    if st != g_st or (st == 1 and c_tr != g_tr):
        bad += 1
        if bad < 10:
            print("MISMATCH cfg", c, "cpu", st, c_tr, "gpu", g_st, g_tr)
print(f"checked {len(idx)} configs, mismatches {bad}")

# persistence: for a few certified configs, run far beyond certification and verify the
# trace stays 104-periodic with diagonal drift.
cert = np.nonzero((status & 15) == 1)[0]
pick = rng.choice(cert, min(20, cert.size), replace=False)
ok = 0
for c in pick:
    T = int(trans[c]) + 100_000
    xs, ys = trace_positions(int(c), n, T, 8192)
    a = int(trans[c]) + 5000
    dx = xs[a + 104:T + 1] - xs[a:T + 1 - 104]
    dy = ys[a + 104:T + 1] - ys[a:T + 1 - 104]
    if np.all(np.abs(dx) == 2) and np.all(np.abs(dy) == 2) and np.unique(dx).size == 1 and np.unique(dy).size == 1:
        ok += 1
print(f"persistence check: {ok}/{len(pick)} kept drifting (+-2,+-2) per 104 steps for 100k extra steps")
