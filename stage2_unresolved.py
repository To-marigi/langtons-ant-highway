"""Stage 2 of PREREG_box9_k7.md (section 4.4): one CPU rerun of every start that ant_sparse.py
left unresolved (step cap or grid edge), with 50,000,000 steps on a 16,384 x 16,384 board and
the same certificate (ant_cpu.run_cells). A start that is not certified here stays UNRESOLVED:
it is counted neither as reaching nor as not reaching the highway. There is no further extension.

usage: python stage2_unresolved.py m k [tag]
Reads sparse_m{m}_k{k}{tag}.json; appends one line per start to stage2_m{m}_k{k}{tag}.jsonl
(a rerun skips finished ranks); writes stage2_m{m}_k{k}{tag}.json when all are done.
STAGE2_STEPS / STAGE2_BOARD override the limits for tests only and are recorded in the output.
"""
import json, os, sys
import numpy as np
from ant_cpu import run_cells
from ant_sparse import unrank

STEPS = int(os.environ.get("STAGE2_STEPS", 50_000_000))
BOARD = int(os.environ.get("STAGE2_BOARD", 16_384))
UCAP = 1 << 20  # length of the list kept by ant_sparse.py

if __name__ == "__main__":
    m = int(sys.argv[1]); k = int(sys.argv[2]); tag = sys.argv[3] if len(sys.argv) > 3 else ""
    one = json.load(open(f"sparse_m{m}_k{k}{tag}.json"))
    n1 = one["edge"] + one["cap"]
    base = f"stage2_m{m}_k{k}{tag}"
    if n1 > UCAP:
        print(f"{n1} unresolved starts exceed the list of {UCAP}: stage 2 is not run"); sys.exit(4)
    ranks = sorted(one["unresolved_ranks"])
    assert len(ranks) == len(set(ranks)) == n1, "unresolved list is not complete"
    done = {}
    if os.path.exists(base + ".jsonl"):
        for line in open(base + ".jsonl"):
            try:
                r = json.loads(line)
            except ValueError:
                continue  # torn last line after a kill
            if r["steps_limit"] == STEPS and r["board"] == BOARD:
                done[r["rank"]] = r
        print(f"resumed: {len(done)}/{n1} done", flush=True)
    h = m // 2
    with open(base + ".jsonl", "a") as f:
        f.write("\n" if done else "")  # separates a possible torn line
        for i, rank in enumerate(ranks):
            if rank in done:
                continue
            cells = unrank(rank, k, m * m)
            xs = np.array([p % m - h for p in cells], np.int64); ys = np.array([p // m - h for p in cells], np.int64)
            st, t, x, y, d, s = run_cells(xs, ys, h, STEPS, BOARD, 9)
            r = {"rank": rank, "cells": cells, "status": {1: "certified", 2: "edge", 3: "cap"}[st],
                 "transient": int(s - 103) if st == 1 else None, "steps": int(t), "steps_limit": STEPS, "board": BOARD}
            f.write(json.dumps(r) + "\n"); f.flush(); os.fsync(f.fileno())
            done[rank] = r
            print(f"{len(done)}/{n1} rank {rank} {r['status']}", flush=True)
    rs = [done[r] for r in ranks]
    cert = [r for r in rs if r["status"] == "certified"]
    best = max(cert, key=lambda r: (r["transient"], r["rank"]), default=None)
    out = {"m": m, "k": k, "steps_limit": STEPS, "board": BOARD, "stage1_edge": one["edge"], "stage1_cap": one["cap"],
           "input": n1, "certified": len(cert), "unresolved": n1 - len(cert),
           "unresolved_ranks": [r["rank"] for r in rs if r["status"] != "certified"], "max": best}
    json.dump(out, open(base + ".json.tmp", "w")); os.replace(base + ".json.tmp", base + ".json")
    print(json.dumps({q: out[q] for q in ("input", "certified", "unresolved")}), flush=True)
