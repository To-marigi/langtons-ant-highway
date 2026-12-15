"""Compare line_farleft_q batch records with the true-orbit scan records (sc_*, scb_*): t0 = t_hit(d) + t0_Q."""
import json, glob, os, sys
from collections import Counter
H = os.path.dirname(os.path.abspath(__file__)); O = os.path.dirname(H)
TRUE = {}
for fn in glob.glob(H + "/sc_[0-9].jsonl") + glob.glob(H + "/scb_*.jsonl"):
    for l in open(fn):
        r = json.loads(l)
        if r.get("t0") is not None:
            TRUE[(r["d"], r["m"])] = r
SETUP = {"E17": (-40, 11135, 14), "O17": (-39, 11045, 13), "O55": (-77, 13021, 51)}
for tag, (D, thD, aD) in SETUP.items():
    fn = os.path.join(O, f"line_farleft_q_{tag}_cmp.jsonl")
    if not os.path.exists(fn):
        continue
    rows = [json.loads(l) for l in open(fn)]
    st = Counter(); bad = []; fails = Counter()
    for q in rows:
        d, m = q["d"], q["m"]
        assert d == D - (q["a"] - aD)
        if not q["ok"]:
            fails[(q.get("fail"), q["b"] if q["b"] < 26 else "b>=26")] += 1
        t = TRUE.get((d, m))
        if t is None:
            st["no true record"] += 1; continue
        if q.get("t0") is None:
            st["Q no cert"] += 1; continue
        th = thD + 52 * (D - d)
        pred = th + q["t0"]
        if q["t0"] < 0:      # the run in progress at the hit continues (Q knows its start only up to phase 99)
            same = t["t0"] <= pred and list(q["drift"]) == list(t["drift"])
        else:
            same = pred == t["t0"] and list(q["drift"]) == list(t["drift"])
        key = ("ok" if q["ok"] else "notok") + ("/match" if same else "/MISMATCH")
        st[key] += 1
        if q["ok"] and not same:
            bad.append((d, m, q["a"], q["b"], pred, t["t0"], q["drift"], t["drift"]))
    print(tag, len(rows), dict(st))
    print("  fails", dict(sorted(fails.items(), key=str)))
    for x in bad[:20]:
        print("  OK-BUT-MISMATCH", x)
