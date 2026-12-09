"""GPU vs CPU: exact equality of nodes / leaves / g0 leaves / accepted for periods 20..36 (from
period_log.txt), with several prefix depths and a tiny work budget to force many resumes;
positive control with the standard word at n=104."""
import json, sys
import numpy as np
from gpu_period import run_period, run_prefixes
from period_validate import standard_word
cpu = {}
for l in open("period_log.txt"):
    if l.startswith("{"):
        r = json.loads(l); cpu[r["period"]] = r
bad = 0
for n, k, budget in [(20, 10, 50), (24, 12, 7), (28, 16, 300), (30, 20, 4000), (32, 14, 1000), (36, 20, 4000)]:
    g = run_period(n, 0, k=k, nthreads=8192, budget=budget)
    c = cpu[n]
    same = all(g[f] == c[f] for f in ("nodes", "leaves", "leaves_g0", "accepted"))
    bad += not same
    print(n, k, budget, "launches", g["launches"], "gpu", g["nodes"], g["leaves"], g["leaves_g0"], g["accepted"],
          "| cpu", c["nodes"], c["leaves"], c["leaves_g0"], c["accepted"], "OK" if same else "MISMATCH", flush=True)
sw, _ = standard_word()
H = np.concatenate([[0], np.cumsum(sw)]); j = int(np.argmin(H[:-1])); rot = sw[j:] + sw[:j]
for K in (95, 75):
    c, hw, L, _ = run_prefixes(np.array([rot[:K]], np.int64), K, 104, 0, nthreads=128, budget=1000)
    print("posctrl K", K, "nodes", int(c[0]), "leaves", int(c[1]), "accepted", int(c[3]),
          "standard word found:", any(list(h) == rot for h in hw.tolist()))
print("mismatches:", bad)
