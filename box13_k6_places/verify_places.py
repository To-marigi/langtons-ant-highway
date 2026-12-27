"""Audit check of the finished all-places census, from the raw files. usage: python -X utf8 verify_places.py WORKDIR BUSY.json OUTDIR
Writes slow_starts.jsonl (all starts with s - 103 >= 2^18), places.csv and summary.json."""
import collections, hashlib, json, math, os, sys
import numpy as np
from numba import njit, prange, set_num_threads
W, BUSY, OUT = sys.argv[1:4]; sys.path[:0] = [W]
from place_gpu import start_of
set_num_threads(max(1, os.cpu_count() // 2)); M = 13; SLOW = 1 << 18


@njit(parallel=True)
def plain(xs, ys, steps):
    """No certificate, no code of the census: last mismatch with the colour 104 steps before, drift, quiet time."""
    out = np.zeros((len(xs), 4), np.int64)
    for j in prange(len(xs)):
        g = np.zeros((2048, 2048), np.uint8); x = y = 1024; d = 0; s = 0; n = steps[j]
        ring = np.zeros(104, np.uint8); px = np.zeros(104, np.int64); py = np.zeros(104, np.int64)
        for i in range(xs.shape[1]):
            if xs[j, i] != 99: g[1024 + ys[j, i], 1024 + xs[j, i]] = 1
        for t in range(1, n + 1):
            c = g[y, x]; g[y, x] = 1 - c; d = (d + (3 if c else 1)) % 4
            if t > 104 and ring[t % 104] != c: s = t
            ring[t % 104] = c
            if d == 0: y += 1
            elif d == 1: x += 1
            elif d == 2: y -= 1
            else: x -= 1
            if not (0 < x < 2047 and 0 < y < 2047): s = -10**9; break
            if t == n: out[j, 1] = x - px[t % 104]; out[j, 2] = y - py[t % 104]
            px[t % 104] = x; py[t % 104] = y
        out[j, 0] = s - 104; out[j, 3] = n - s
    return out


placed = lambda w, h, k: w * h * math.comb(w * h, k)
f = json.load(open(f"{W}/final.json")); starts = []; S = {"final_sha256": hashlib.sha256(open(f"{W}/final.json", "rb").read()).hexdigest(), "k": []}
for k in range(7):  # the conditions, from the raw files and not from the driver's verdict
    n = f"m13_k{k}"; J = lambda p: json.load(open(f"{W}/{p}_{n}.json")); a, v, c = J("gpu"), J("cpu"), J("centre")
    s = np.load(f"{W}/sample_{n}.npy"); x = np.load(f"{W}/chunkmax_{n}.npy"); q = [json.loads(z) for z in open(f"{W}/chunks_{n}.jsonl") if z.strip()]
    total = placed(13, 13, k) - 2 * placed(12, 13, k) + placed(12, 12, k); slow = {r: t for t, r in v["slowest"]}; h = a["log2_hist"]
    ok = {"1": a["total"] == total == a["certified"] + a["edge"] + a["cap"] and a["chunks"] == -(-total >> 26) and a["cap_steps"] == 2_000_000 and {z["chunk"] for z in q} == set(range(a["chunks"])) and q[-1]["done"] == total,
          "2": sum(h.values()) == a["certified"], "3": v["stage2_input"] == a["edge"] + a["cap"] == a["n_undecided"] == 0 and not v["unresolved"],
          "4": v["sample"] == len(s) == (total - 1) // max(1, total // 50_000) + 1 == v["sample_compared"] == int((s[:, 0] == 1).sum()) and v["sample_mismatches"] == 0,
          "5": len(x) == v["chunk_maxima"] == a["chunks"] and v["chunk_maxima_mismatches"] == 0 and int(x[:, 0].max()) == a["max_transient"] == v["max_transient"],
          "6": set(a["slow"]) == set(slow) and len(slow) == v["slow_compared"] == a["n_slow"] and v["slow_mismatches"] == 0 and min(slow.values(), default=SLOW) >= SLOW
               and collections.Counter(str(t.bit_length() - 1) for t in slow.values()) == {b: z for b, z in h.items() if int(b) >= 18},
          "7": c["certified"] == c["total"] == math.comb(169, k) and a["centre_hist"] == v["centre_hist"] == c["log2_hist"] and v["max_transient"] >= c["max_transient"]
               and v["places"][84][0] == (c["max_transient"] if c["max_transient"] >= SLOW else -1),
          "8": {3: 237886 <= a["max_transient"] <= 271004, 4: a["max_transient"] >= 285907}.get(k, True)}
    r = f["runs"][k]; assert r["stage1"] == a and r["cpu"] == v and r["valid"]
    S["k"].append({"k": k, "total": total, "ok": ok, "certified": a["certified"], "edge": a["edge"], "cap": a["cap"], "stage2": v["stage2_input"], "unresolved": len(v["unresolved"]), "T": v["max_transient"] - 1,
                   "argmax": v["argmax_rank"], "seconds": a["seconds"], "sample": v["sample_compared"], "sample_bad": v["sample_mismatches"], "maxima": v["chunk_maxima"], "maxima_bad": v["chunk_maxima_mismatches"],
                   "slow": len(slow), "slow_bad": v["slow_mismatches"], "centre": c["total"], "hist": h})
    for number, t in slow.items():
        p, cells = start_of(number, 13, k); assert len(set(cells)) == k and min([p % 13] + [z % 13 for z in cells]) == 0 == min([p // 13] + [z // 13 for z in cells])
        starts.append({"k": k, "number": number, "T": t - 1, "ant": [p % 13, p // 13], "black": sorted([z % 13, z // 13] for z in cells)})
starts.sort(key=lambda r: (-r["T"], r["k"], r["number"])); N = len(starts)
xs = np.full((N, 6), 99, np.int64); ys = xs.copy()
for i, r in enumerate(starts):
    r["relative"] = sorted([x - r["ant"][0], r["ant"][1] - y] for x, y in r["black"])
    for j, (x, y) in enumerate(r["relative"]): xs[i, j], ys[i, j] = x, y
assert len({json.dumps(r["relative"]) for r in starts}) == N
o = plain(xs, ys, np.array([r["T"] + 104 + 20_000 for r in starts], np.int64))
S["plain"] = {"starts": N, "different": int(sum(o[i, 0] != r["T"] or abs(o[i, 1]) != 2 or abs(o[i, 2]) != 2 or o[i, 3] != 20_000 for i, r in enumerate(starts)))}
best = {}  # the 169 places, written another way: slide the box over the start
for i, r in enumerate(starts):
    r["shift"] = [int(o[i, 1]), int(o[i, 2])]; w = max([r["ant"][0]] + [x for x, _ in r["black"]]); h = max([r["ant"][1]] + [y for _, y in r["black"]])
    for dy in range(13 - h):
        for dx in range(13 - w): best.setdefault((r["ant"][0] + dx, r["ant"][1] + dy), []).append(r["T"])
table = [[max(best.get((c % 13, c // 13), [-2])), 0] for c in range(169)]
for c in range(169): table[c][1] = best.get((c % 13, c // 13), []).count(table[c][0])
S["places_same"] = [[t + 1, n] for t, n in table] == f["places"]; S["table"] = table; S["top"] = starts[:12]; S["attain"] = sum(r["T"] == starts[0]["T"] for r in starts)
known = {json.dumps(r["relative"]): r["T"] for r in starts}; b = json.load(open(BUSY, encoding="utf-8")); S["busy"] = []
for z in b["starts"]:
    c = z["black"] + [[0, 0]]
    if len(z["black"]) <= 6 and max(x for x, _ in c) - min(x for x, _ in c) < 13 and max(y for _, y in c) - min(y for _, y in c) < 13:
        mine = known.get(json.dumps(sorted(z["black"]))); S["busy"].append([z["steps"], len(z["black"]), z["by"], mine, "same" if mine == z["steps"] else "below 2^18" if mine is None and z["steps"] < SLOW - 1 else "DIFFERENT"])
json.dump(S, open(f"{OUT}/summary.json", "w"), indent=1)
with open(f"{OUT}/slow_starts.jsonl", "w", newline="\n") as g:
    for r in starts: g.write(json.dumps(r) + "\n")
with open(f"{OUT}/places.csv", "w", newline="\n") as g:
    g.write("column_from_west,row_from_north,T,starts\n"); [g.write(f"{c % 13},{c // 13},{t},{n}\n") for c, (t, n) in enumerate(table)]
print("conditions", [all(r["ok"].values()) for r in S["k"]], "plain", S["plain"], "places same", S["places_same"], "attain", S["attain"])
for r in S["top"]: print(r)
for z in S["busy"]: print(z)
