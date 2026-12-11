"""Mod-4 structure of the echo rescues (HYPOTHESES_RECHECK §5).
1. Lemma check: every return interval of Langton's ant to the same cell is a multiple of 4
   (moves alternate horizontal / vertical, so a closed walk has n/2 horizontal steps summing to 0).
   Random backgrounds q = 0, 0.1, 0.3, 0.5, 20 runs of up to 200,000 steps.
2. F§19 rescue fraction of B failures (tau = 0 after one flip) by the residue of Delta mod 4
   (echo_confirm_results.json, report.B_fail_R_tau0_by_delta).
"""
import json
import numpy as np

rng = np.random.default_rng(0); bad = 0; tot = 0
for trial in range(20):
    G = 1200; g = (rng.random((G, G)) < [0, 0.1, 0.3, 0.5][trial % 4]).astype(np.uint8); last = -np.ones((G, G), np.int64)
    x = y = G // 2; d = 0; DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    for t in range(200000):
        if last[y, x] >= 0:
            tot += 1; bad += (t - last[y, x]) % 4 != 0
        last[y, x] = t; c = g[y, x]; d = (d + 1) & 3 if c == 0 else (d + 3) & 3; g[y, x] ^= 1; x += DX[d]; y += DY[d]
        if not (5 < x < G - 5 and 5 < y < G - 5): break
print(f"lemma: returns {tot}, intervals not a multiple of 4: {bad}")

d = json.load(open("echo_confirm_results.json", encoding="utf-8"))["report"]["B_fail_R_tau0_by_delta"]
for r in range(4):
    items = sorted(((int(k), v) for k, v in d.items() if int(k) % 4 == r))
    n = sum(v["n"] for _, v in items); res = sum(v["n"] * v["tau0"] for _, v in items)
    print(f"Delta = {r} mod 4: rescued {res:.0f} / {n} = {res / n:.4f};  " +
          ", ".join(f"{k}:{v['tau0']:.2f}({v['n']})" for k, v in items))
