"""Deviation handling for echo_confirm.py run: one orbit exceeded the cap of 4 target runs (tgt_over = 1).
Finds the orbit, recomputes it with a cap of 16 (copy of explore_echo.py with CAPT = 16, written to
explore_echo_cap16.py; nothing else changed), replaces its records and re-summarizes -> echo_confirm_results_cap16.json."""
import json, os
import numpy as np

src = open("explore_echo.py", encoding="utf-8").read()
assert src.count("CAPT = 4;") == 1
open("explore_echo_cap16.py", "w", encoding="utf-8").write(src.replace("CAPT = 4;", "CAPT = 16;"))

import echo_confirm as ec
from explore_echo import simulate as sim4
from explore_echo_cap16 import simulate as sim16

T, fam_all, cf, cand, badf, cf17 = ec.sample()
parts = [dict(np.load(f"{ec.RAW}_run_{k}.npz")) for k in range(100)]
over = [k for k, p in enumerate(parts) if int(p["tgt_over"]) > 0]
print("chunks with target overflow:", over)
fix = {}
for k in over:
    c = cf[k * ec.CS:(k + 1) * ec.CS]
    z = sim4(c, T[c]); bad = np.nonzero(z["ntg"] > ec.CAPT)[0]
    print(f"chunk {k}: orbits {bad.tolist()}, ntg {z['ntg'][bad].tolist()}")
    for i in bad:
        z16 = sim16(c[i:i + 1], T[c[i:i + 1]])
        assert int(z16["ntg"][0]) <= 16
        ec.CAPT = 16; p16 = ec.compact(z16, c[i:i + 1]); ec.CAPT = 4
        fix[int(c[i])] = (k, p16)


def drop(p, cfg):
    keep = p["runs"][:, 0] != cfg
    newidx = np.cumsum(keep) - 1
    q = dict(p); q["runs"] = p["runs"][keep]; q["nat"] = p["nat"][p["nat"][:, 0] != cfg]
    fk = keep[p["f_run"]]
    for col in ec.FLIP_COLS:
        q["f_" + col] = p["f_" + col][fk]
    q["f_run"] = newidx[p["f_run"][fk]].astype(np.int32)
    q["tgt_over"] = np.int64(0)
    return q


for cfg, (k, p16) in fix.items():
    nat_n = int((parts[k]["nat"][:, 0] == cfg).sum())
    old_runs = int((parts[k]["runs"][:, 0] == cfg).sum())
    parts[k] = drop(parts[k], cfg)
    p16 = dict(p16); p16["n113"] = np.zeros(3, np.int64)  # n113 of this orbit is already counted in the chunk
    p16["nat"] = p16["nat"][:0] if nat_n else p16["nat"]   # natural failures were recorded in the chunk; keep them there
    parts.append(p16)
    print(f"cfg {cfg}: target runs {old_runs} -> {len(p16['runs'])}")
    # restore the natural-failure rows dropped above (they do not depend on the target cap)
    parts[k]["nat"] = np.concatenate([parts[k]["nat"], dict(np.load(f"{ec.RAW}_run_{k}.npz"))["nat"][
        dict(np.load(f"{ec.RAW}_run_{k}.npz"))["nat"][:, 0] == cfg]])
R, nat, fl, ov, n113 = ec.merge(parts)
res, _ = ec.summarize(R, nat, fl, ov, n113, fam_all)
res["deviation"] = {"orbits_recomputed_with_cap_16": list(fix.keys())}
json.dump(res, open("echo_confirm_results_cap16.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print(json.dumps({k: res[k] for k in ("overflow", "condition_zero_overflow_edge_censor", "n_runs", "H1", "H2", "H3", "code")},
                 ensure_ascii=False, indent=1))
