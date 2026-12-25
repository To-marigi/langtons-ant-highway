"""Stage 2 of PREREG_box6_exit0.md (section 4.4): one CPU rerun of every start that ant_exit.py
left unresolved (step cap or grid edge), with 50,000,000 steps on a 16,384 x 16,384 board and the
same certificate (ant_exit_cpu.run_exit). A start that is not certified here stays UNRESOLVED: it
is counted neither as reaching nor as not reaching the highway. There is no further extension.

usage: python stage2_exit.py n col
Reads exit_n{n}_c{col}.json; appends one line per start to stage2_n{n}_c{col}.jsonl (a rerun skips
finished starts); writes stage2_n{n}_c{col}.json when all are done.
STAGE2_STEPS / STAGE2_BOARD override the limits for tests only and are recorded in the output.
"""
import json, os, sys
from ant_exit_cpu import run_exit

STEPS = int(os.environ.get("STAGE2_STEPS", 50_000_000))
BOARD = int(os.environ.get("STAGE2_BOARD", 16_384))
UCAP = 1 << 20  # length of the list kept by ant_exit.py

if __name__ == "__main__":
    n, col = int(sys.argv[1]), int(sys.argv[2])
    one = json.load(open(f"exit_n{n}_c{col}.json"))
    n1 = one["edge"] + one["cap"]
    base = f"stage2_n{n}_c{col}"
    if n1 > UCAP:
        print(f"{n1} unresolved starts exceed the list of {UCAP}: stage 2 is not run"); sys.exit(4)
    cfgs = sorted(one["unresolved_cfgs"])
    assert len(cfgs) == len(set(cfgs)) == n1 == one["n_unresolved"], "unresolved list is not complete"
    done = {}
    if os.path.exists(base + ".jsonl"):
        for line in open(base + ".jsonl"):
            try:
                r = json.loads(line)
            except ValueError:
                continue  # blank line, or torn last line after a kill
            if r["steps_limit"] == STEPS and r["board"] == BOARD:
                done[r["cfg"]] = r
        print(f"resumed: {len(done)}/{n1} done", flush=True)
    with open(base + ".jsonl", "a") as f:
        f.write("\n" if done else "")  # separates a possible torn line
        for cfg in cfgs:
            if cfg in done:
                continue
            st, t, x, y, d, s = run_exit(cfg, n, col, STEPS, BOARD)
            r = {"cfg": cfg, "status": {1: "certified", 2: "edge", 3: "cap"}[st],
                 "transient": int(s - 103) if st == 1 else None, "steps": int(t), "steps_limit": STEPS, "board": BOARD}
            f.write(json.dumps(r) + "\n"); f.flush(); os.fsync(f.fileno())
            done[cfg] = r
            print(f"{len(done)}/{n1} colouring {cfg} {r['status']}", flush=True)
    rs = [done[c] for c in cfgs]
    cert = [r for r in rs if r["status"] == "certified"]
    out = {"n": n, "col": col, "steps_limit": STEPS, "board": BOARD, "stage1_edge": one["edge"], "stage1_cap": one["cap"],
           "input": n1, "certified": len(cert), "unresolved": n1 - len(cert),
           "unresolved_cfgs": [r["cfg"] for r in rs if r["status"] != "certified"],
           "max": max(cert, key=lambda r: (r["transient"], r["cfg"]), default=None)}
    with open(base + ".json.tmp", "w") as f:
        json.dump(out, f); f.flush(); os.fsync(f.fileno())
    os.replace(base + ".json.tmp", base + ".json")
    print(json.dumps({q: out[q] for q in ("input", "certified", "unresolved")}), flush=True)
