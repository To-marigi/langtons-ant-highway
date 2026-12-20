import sys, os, json, functools, itertools
sys.path.insert(0, 'paper6')
import lineB_chain as L, lineB_window_check as C
L.reference = functools.lru_cache(None)(L.reference)
_lt = L.load_table; H0 = _lt(L.reference()); L.load_table = lambda ref: H0
names = [h["name"] for h in H0]; s = {h["name"]: h["s"] for h in H0}
fams = []
for h in names:
    if s[h] == 0:
        for k in (0, 5, 10, 25, 45, 70): fams.append(f"{h}:{k}")
for a, b in itertools.product(names, names):
    if (s[a] + s[b]) % 4 == 0 and s[a] != 0:
        for k in (10, 45): fams.append(f"{a}:{k},{b}:{k}")
stat = dict(total=0, hyp=0, finite=0, long_ok=0, long_bad=[])
for f in fams:
    stat["total"] += 1
    try: r = C.check(f, NCHK=None)
    except Exception as e: print("ERR", f, e); continue
    if not r.get("hypotheses"): continue
    stat["hyp"] += 1
    if not r["finite_pass_1_to_Mstar_plus_p"]: continue
    stat["finite"] += 1
    seq = [(x.split(":")[0], int(x.split(":")[1])) for x in f.split(",")]
    ref = L.reference(); _, qs, _, _, _ = C.formal(ref, H0, seq, 40)
    ok = all((lambda sk: sk["ok"] and [e["i"] for e in sk["events"]] == list(range(m)))(L.skeleton(ref, H0, qs[:m])) for m in range(1, 41))
    if ok: stat["long_ok"] += 1
    else: stat["long_bad"].append(f)
print(json.dumps(stat))
