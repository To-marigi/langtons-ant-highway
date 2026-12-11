"""Sensitivity for the deviation in geom_confirm run (2 G orbits hit the cap of 48): recompute the G part (first 100,000
configurations of the seed-20261217 sample) with cap 400 and report H1_G and the overflow count. Not a judged quantity."""
import json, numpy as np
import geom_confirm as gc
gc.CAPG = 400
T, fam_all, cf, cand, badf = gc.sample()
legal, good, bad, known = gc.tables()
parts = [gc.chunk(f"{gc.RAW}_cap400_G_{k}.npz", cf[k * gc.CG:(k + 1) * gc.CG], T, True, legal, good, bad) for k in range(gc.NG // gc.CG)]
G = gc.table(parts, 0)
est = gc.boot(G[:, 6], fam_all[G[:, 0]])
out = {"cap": 400, "G_overflow_orbits": int(sum(int(p["over"]) for p in parts)), "unfinished": int(sum(int(p["unfinished"]) for p in parts)),
       "n_reach100": int(len(G)), "late_count": int(G[:, 6].sum()), "H1_G": est, "verdict": gc.verdict(est, sup_hi=0.005, no_lo=0.05)}
print(json.dumps(out, ensure_ascii=False))
json.dump(out, open("geom_confirm_overflow.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
