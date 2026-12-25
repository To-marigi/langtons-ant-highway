"""Phase B of PREREG_box6_all.md (section 5). Uses only n = 4 and 5 and two published 6 x 6 starts.

usage: python -P phaseB_box6_all.py WORKDIR [step ...]      steps: known stay6 run4 all4 first5 run5 oliver5 stop5
known    two published 6 x 6 starts, run on the CPU, give the published numbers at the two known places
stay6    the ways inside the 6 x 6 square before the ant leaves it (no run to the highway): 2^36 starts at
         every place, and the longest stay E is small enough to make every place of the table exact
run4     the whole driver on n = 4;  all4: its table equals the results of all 16 x 65,536 starts run directly
first5   run_box6.py (the driver of the first run of column 0) on n = 5, column 0
run5     the whole driver on n = 5, also compared with first5;  oliver5: its table equals Oliver Boersma's 25 numbers, and its lists
         equal the stored results of every start from the earlier Phase B
stop5    the same run stopped by STOP in column 1, killed in column 3, continued: all results equal run5
Every finished step appends one line to results.jsonl and is skipped when the script is run again.
"""
import json, os, subprocess, sys, time
import numpy as np
from numba import njit, prange, set_num_threads

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ant_cpu import run_cells
from table_box6 import KNOWN6, OLIVER5, direct, stay

EARLIER = os.path.join(HERE, "box6_phaseB_fast")
SET4, SET5 = ("4", "52000", "64", "65536"), ("5", "200000", "256", "262144", "first5")  # n, cap, chunks per column, tail, first run


def driver(folder, setting, every, wait=True):
    p = subprocess.Popen([sys.executable, "-P", os.path.join(HERE, "run_box6_all.py"), folder, *setting],
                         env=dict(os.environ, SAMPLE_EVERY=str(every), PYTHONWARNINGS="ignore"), stdin=subprocess.DEVNULL)
    return p.wait() if wait else p


def final(folder):
    f = json.load(open(os.path.join(folder, "final.json")))
    return f, f["valid_1"] and f["valid_2"] and f["unresolved_final"] == 0


def known():
    got = {f"{x},{y}": direct(q["start"], 6, 6 * y + x) for (x, y), q in KNOWN6.items()}
    return all(got[f"{x},{y}"] == q["T"] for (x, y), q in KNOWN6.items()), got


def stay6():
    r = [stay(6, c) for c in range(6)]; met = sum(q[2] for q in r); E = max(q[1] for q in r)
    # every place of the 6 x 6 square belongs to a 5 x 5 square; so its longest delay is at least this:
    low = min(max(OLIVER5[y - j][x - i] for i in (0, 1) for j in (0, 1) if 0 <= x - i < 5 and 0 <= y - j < 5) for x in range(6) for y in range(6))
    return bool((met == 1 << 36).all()) and 230_000 + E <= min(low, 1 << 18), {
        "ends": sum(q[0] for q in r), "longest_stay_per_column": [q[1] for q in r], "smallest_bound_from_5x5": low}


def run4():
    rc = driver("n4", SET4, 101); f, ok = final("n4")
    return rc == 0 and ok, {"exit": rc, "listed": f["table"]["listed_per_column"], "longest_T": f["table"]["longest_T"]}


@njit(parallel=True)
def inside(n, ax, ay):
    N = n * n; out = np.empty(1 << N, np.int64)
    for c in prange(1 << N):
        xs = np.empty(N, np.int64); ys = np.empty(N, np.int64); m = 0
        for i in range(N):
            if c >> i & 1:
                xs[m] = i % n - ax; ys[m] = ay - i // n; m += 1
        r = run_cells(xs[:m], ys[:m], n - 1, 2_000_000, 1024, 9)
        out[c] = r[5] - 104 if r[0] == 1 else -1
    return out


def all4():
    t = final("n4")[0]["table"]; bad = 0
    for q in t["places"]:
        a = inside(4, q["x"], q["y"]); top = np.flatnonzero(a == a.max())
        bad += a.min() < 0 or (a.max(), len(top), top[-1], (a >= t["tail"]).sum()) != (q["T"], q["starts"], q["colouring"], q["tail_starts"])
    return bad == 0 and t["longest_T"] == 152597, {"starts": 16 << 16, "places_that_differ": int(bad), "longest_T": t["longest_T"]}


def first5():
    rc = subprocess.run([sys.executable, "-P", os.path.join(HERE, "run_box6.py"), "first5", "5", "0", "256"], stdin=subprocess.DEVNULL,
                        env=dict(os.environ, SAMPLE_EVERY="1003", PYTHONWARNINGS="ignore")).returncode
    f = json.load(open("first5/final.json"))
    return rc == 0 and f["valid"], {"exit": rc, "max_transient": f["max_transient"]}


def run5():
    rc = driver("n5", SET5, 1003); f, ok = final("n5")
    return rc == 0 and ok, {"exit": rc, "listed": f["table"]["listed_per_column"], "longest_T": f["table"]["longest_T"]}


def oliver5():
    f = final("n5")[0]; t = f["table"]; bad = sum(OLIVER5[q["y"]][q["x"]] != q["T"] for q in t["places"]); wrong = 0
    for col in range(5):
        s = np.load(os.path.join(EARLIER, f"sample_n5_c{col}_all.npy"), mmap_mode="r")[:, 1].astype(np.int64)
        two = {r["cfg"]: r["transient"] for r in map(json.loads, filter(str.strip, open(f"n5/stage2_n5_c{col}.jsonl")))}
        wrong += sum(s[c] != v for c, v in two.items()) + len(set(np.flatnonzero(s - 1 >= t["cap"]).tolist()) - set(two))
        cm = np.load(f"n5/chunkmax_n5_c{col}.npy"); rest = s.copy(); rest[list(two)] = 0
        wrong += int((cm[:, 0] != rest.reshape(len(cm), -1).max(1)).sum())
    return bad == 0 and wrong == 0, {"places_that_differ": int(bad), "values_that_differ_from_the_earlier_results": int(wrong)}


def lines(folder, col):
    try:
        return sum(1 for _ in open(f"{folder}/chunks_n5_c{col}.jsonl"))
    except OSError:
        return 0


def until(folder, col, k, p):
    while lines(folder, col) < k:
        if p.poll() is not None:
            raise RuntimeError("the driver ended too early")
        time.sleep(0.02)


def stop5():
    p = driver("n5stop", SET5, 1003, wait=False); until("n5stop", 1, 100, p); open("n5stop/STOP", "w").close()
    a = p.wait(60); at = [lines("n5stop", c) for c in range(5)]
    p = driver("n5stop", SET5, 1003, wait=False); until("n5stop", 3, 60, p); p.kill(); p.wait(); time.sleep(3)
    b = [lines("n5stop", c) for c in range(5)]; rc = driver("n5stop", SET5, 1003)
    f, ok = final("n5stop"); g, _ = final("n5")

    def clean(v):
        return {k: clean(w) for k, w in v.items() if k != "seconds"} if isinstance(v, dict) else [clean(w) for w in v] if isinstance(v, list) else v
    same = clean(f) == clean(g) and all(np.array_equal(np.load(f"n5/{s}_n5_c{c}.npy"), np.load(f"n5stop/{s}_n5_c{c}.npy")) for s in ("sample", "chunkmax") for c in range(5))
    return a == 0 and rc == 0 and ok and same and 100 <= at[1] < 256 and at[2] == 0 and 60 <= b[3] < 256, {
        "chunks_when_stopped": at, "chunks_when_killed": b, "everything_equal": bool(same)}


if __name__ == "__main__":
    set_num_threads(max(1, (os.cpu_count() or 2) - 2))
    work = os.path.abspath(sys.argv[1]); os.makedirs(work, exist_ok=True); os.chdir(work)
    steps = {f.__name__: f for f in (known, stay6, run4, all4, first5, run5, oliver5, stop5)}
    done = {json.loads(v)["step"] for v in open("results.jsonl")} if os.path.exists("results.jsonl") else set()
    for name in sys.argv[2:] or steps:
        if name in done:
            continue
        t = time.time(); print(time.strftime("%H:%M:%S"), "start", name, flush=True)
        ok, info = steps[name]()
        with open("results.jsonl", "a") as f:
            f.write(json.dumps({"step": name, "ok": bool(ok), "seconds": round(time.time() - t, 1), **info}) + "\n"); f.flush(); os.fsync(f.fileno())
        print(time.strftime("%H:%M:%S"), name, "OK" if ok else "FAILED", json.dumps(info), flush=True)
        if not ok:
            sys.exit(1)
    print("PHASE B DONE", flush=True)
