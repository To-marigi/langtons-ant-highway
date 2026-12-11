"""Post-hoc re-aggregation (not preregistered) of the F§19 records (echo_confirm_raw_run_*.npz, seed 20261218):
delta = tau - tau_base by Delta, for hypotheses 2-3 (a clear memory-length cutoff in Delta) and 2-4 (tail = rereads).
Per Delta (0..60) and stratum (G success, B fail 100-112): number of candidate cells, share with delta != 0,
share re-read at all (s_r >= 0 within the horizon), and among re-read cells the share with delta != 0.
"""
import numpy as np

K = 61
acc = {nm: np.zeros((K, 4)) for nm in ("G_success", "B_fail")}
med = {nm: [[] for _ in range(K)] for nm in ("G_success", "B_fail")}
for i in range(100):
    z = np.load(f"echo_confirm_raw_run_{i}.npz")
    R = z["runs"]; run = z["f_run"]; D = z["f_delta"].astype(int); tau = z["f_tau"].astype(np.int64); sr = z["f_s_r"]
    cls = R[run, 2]; end = R[run, 4]; tb = R[run, 5]
    dl = tau - tb
    for nm, m in (("G_success", (cls == 0) & (end == 114)), ("B_fail", (cls == 1) & (end >= 100) & (end <= 112))):
        for col, v in enumerate((np.ones(m.sum()), dl[m] != 0, sr[m] >= 0, (sr[m] >= 0) & (dl[m] != 0))):
            acc[nm][:, col] += np.bincount(D[m], v.astype(float), K)
        if i < 20:
            for d in range(K):
                w = m & (D == d) & (dl != 0)
                med[nm][d].extend(np.abs(dl[w]).tolist())
for nm in acc:
    a = acc[nm]
    print(f"\n== {nm} ==  Delta: n, P(delta!=0), P(reread), P(delta!=0 | reread), median |delta| (first 20 chunks)")
    for d in range(K):
        if a[d, 0] == 0: continue
        mm = np.median(med[nm][d]) if med[nm][d] else float("nan")
        print(f"  {d:2d}: {int(a[d,0]):8d}  {a[d,1]/a[d,0]:.4f}  {a[d,2]/a[d,0]:.4f}  {a[d,3]/max(a[d,2],1):.4f}  {mm:.0f}")
    for lo, hi in ((0, 9), (9, 14), (14, 21), (21, 31), (31, 46), (46, 61)):
        s = a[lo:hi].sum(0)
        print(f"  bin {lo}-{hi-1}: P(delta!=0) {s[1]/s[0]:.4f}, P(reread) {s[2]/s[0]:.4f}, P(delta!=0|reread) {s[3]/max(s[2],1):.4f}")
