"""Phase B of PREREG_box6_exit0.md (section 5), done again for ant_exit_fast.py (CHANGE_box6_fast.md).

usage: python -P phaseB_box6.py WORKDIR [step ...]
steps, in this order when none is given: speed resume small ident4 all5 ident5 old
The last step is new: it compares every result with those of ant_exit.py in OLD (first Phase B).
Every finished step appends one line to results.jsonl and is skipped when the script is run again;
a GPU run that was interrupted resumes from its own checkpoint. T below is the community count
(moves made before the period begins) = s - 104 = transient - 1.
"""
import hashlib, json, os, subprocess, sys, threading, time
import numpy as np
from numba import njit, prange, set_num_threads

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ant_cpu import run_cells
from ant_exit_cpu import run_exit

CAP = 2_000_000
OLD = os.path.join(HERE, "box6_phaseB")
SHA = {"ant_exit_fast.py": "8b52237a4bb691ae470bbe11c5a9f1ef92d0c8c650d47925ac4ef3305808d606",
       "ant_exit_cpu.py": "4ab0bec01c04df1cb358728e720697263e4ed620ea7560d2965962e47c6d650e",
       "ant_cpu.py": "cb7bd273050d43cfbe857e2dada8d1b7056c6b373fe9de902f0cc0bf8f308601"}
set_num_threads(max(1, (os.cpu_count() or 2) - 2))


@njit(parallel=True)
def cpu_exit(cfgs, n, col):
    """(status, transient) of colourings of the n x n square from exit column col."""
    out = np.empty((cfgs.size, 2), np.int64)
    for i in prange(cfgs.size):
        r = run_exit(cfgs[i], n, col, CAP, 1024)
        if r[0] == 2:
            r = run_exit(cfgs[i], n, col, CAP, 8192)
        out[i, 0] = r[0]; out[i, 1] = r[5] - 103 if r[0] == 1 else r[1]
    return out


@njit
def first_exit(cfg, n, ax, ay):
    """Start inside at (ax, ay) facing north (y north). Return e = moves until the ant first stands
    outside the square, and the board turned so that it faces north above column col."""
    b = np.zeros((n, n), np.int64)
    for i in range(n * n):
        b[i // n, i % n] = (cfg >> i) & 1
    x = ax; y = ay; d = 0; e = 0
    while 0 <= x < n and 0 <= y < n:
        c = b[y, x]; b[y, x] = 1 - c
        d = (d + 3) % 4 if c else (d + 1) % 4
        x += (0, 1, 0, -1)[d]; y += (1, 0, -1, 0)[d]
        e += 1
    new = 0
    for yy in range(n):
        for xx in range(n):
            if b[yy, xx]:
                u, v = xx, yy
                for _ in range(d):      # quarter turns anticlockwise until heading d is north
                    u, v = n - 1 - v, u
                new |= 1 << (v * n + u)
    for _ in range(d):
        x, y = n - 1 - y, x
    return e, new, x, y


@njit(parallel=True)
def inside(cfgs, n, ax, ay):
    """Per colouring: status and T of the start inside, e, exit colouring, exit column, exit row."""
    out = np.empty((cfgs.size, 6), np.int64)
    for i in prange(cfgs.size):
        xs = np.empty(n * n, np.int64); ys = np.empty(n * n, np.int64); m = 0
        for j in range(n * n):
            if (cfgs[i] >> j) & 1:
                xs[m] = j % n - ax; ys[m] = ay - j // n; m += 1
        r = run_cells(xs[:m], ys[:m], n - 1, CAP, 1024, 9)
        if r[0] == 2:
            r = run_cells(xs[:m], ys[:m], n - 1, CAP, 8192, 9)
        e, new, x, y = first_exit(cfgs[i], n, ax, ay)
        out[i] = (r[0], r[5] - 104, e, new, x, y)
    return out


def gpu(n, col, nchunks, tag, stop=None, every=None, wait=True):
    env = dict(os.environ, PYTHONPATH=HERE, PYTHONIOENCODING="utf-8", PYTHONWARNINGS="ignore", OUT_TAG=tag)
    if every:
        env["SAMPLE_EVERY"] = str(every)
    a = [sys.executable, "-P", os.path.join(HERE, "ant_exit_fast.py"), str(n), str(col), str(nchunks)] + ([str(stop)] if stop else [])
    f = open(f"gpu_n{n}_c{col}{tag}.log", "a")
    p = subprocess.Popen(a, env=env, stdin=subprocess.DEVNULL, stdout=f, stderr=subprocess.STDOUT)
    if not wait:
        return p
    if p.wait():
        raise RuntimeError(f"ant_exit_fast.py failed: n={n} col={col}{tag}")
    return load(n, col, tag)


def load(n, col, tag):
    return json.load(open(f"exit_n{n}_c{col}{tag}.json")), np.load(f"sample_n{n}_c{col}{tag}.npy")


def every_start(n, col, nchunks):
    """GPU (status, transient) of all colourings (sample interval 1)."""
    if not os.path.exists(f"exit_n{n}_c{col}_all.json"):
        gpu(n, col, nchunks, "_all", every=1)
    return load(n, col, "_all")


def identity(r, table, n):
    """Exit runs against max(T - e, 0): number of starts that disagree or are not certified."""
    bad = int((r[:, 0] != 1).sum() + (r[:, 5] != n).sum())
    for col in range(n):
        q = r[r[:, 4] == col]
        g = table[col][q[:, 3]]
        bad += int(((g[:, 0] != 1) | (g[:, 1] - 1 != np.maximum(q[:, 1] - q[:, 2], 0))).sum())
    return bad


def small():
    res = {}
    for n in (3, 4):
        for col in range(n):
            o, g = every_start(n, col, 8)
            c = cpu_exit(np.arange(1 << n * n, dtype=np.int64), n, col)
            res[f"n{n}c{col}"] = {"starts": len(g), "edge": o["edge"], "cap": o["cap"], "max_T": o["max_transient"] - 1,
                                  "differences": int((g != c).any(1).sum())}
    return all(v["differences"] == 0 for v in res.values()), res


def ident4():
    table = [every_start(4, c, 8)[1] for c in range(4)]
    allc = np.arange(1 << 16, dtype=np.int64); best = -1; bad = 0; runs = 0; cols = np.zeros(4, np.int64)
    for ax in range(4):
        for ay in range(4):
            r = inside(allc, 4, ax, ay)
            best = max(best, int(r[:, 1].max())); bad += identity(r, table, 4); runs += len(r)
            cols += np.bincount(r[:, 4], minlength=4)
    return best == 152597 and bad == 0 and runs == 16 << 16, {"starts": runs, "max_T": best, "identity_failures": bad,
                                                               "starts_per_exit_column": cols.tolist()}


def all5():
    res = {}
    for col in range(5):
        o, g = every_start(5, col, 4)
        res[f"c{col}"] = {q: o[q] for q in ("total", "certified", "edge", "cap", "max_transient", "argmax_cfg", "seconds")}
        res[f"c{col}"]["hist_ok"] = sum(o["log2_hist"].values()) == o["certified"] == int((g[:, 0] == 1).sum())
    return all(v["certified"] == v["total"] == 1 << 25 and v["hist_ok"] for v in res.values()), res


def ident5():
    table = [np.load(f"sample_n5_c{c}_all.npy", mmap_mode="r") for c in range(5)]
    cf = np.random.default_rng(20261225).choice(1 << 25, 20000, replace=False).astype(np.int64)
    r = inside(cf, 5, 2, 2); bad = identity(r, table, 5)
    # Oliver Boersma's slowest 5 x 5 start (certificates/examples/box5-slowest.json, commit 48328ad)
    black = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 4), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (3, 4), (4, 0), (4, 1), (4, 2), (4, 3)]
    q = inside(np.array([sum(1 << 5 * y + x for x, y in black)], np.int64), 5, 0, 0)
    ob = identity(q, table, 5)
    return bad == 0 and ob == 0 and int(q[0, 1]) == 351374, {
        "starts": len(cf), "first_five": cf[:5].tolist(), "identity_failures": bad, "starts_per_exit_column": np.bincount(r[:, 4], minlength=5).tolist(),
        "slowest_T": int(q[0, 1]), "slowest_e": int(q[0, 2]), "slowest_exit_cfg": int(q[0, 3]), "slowest_exit_col": int(q[0, 4]),
        "slowest_exit_T_gpu": int(table[int(q[0, 4])][int(q[0, 3])][1]) - 1, "slowest_identity_failures": ob}


def lines(tag):
    try:
        return [json.loads(v) for v in open(f"chunks_n6_c0{tag}.jsonl")]
    except OSError:
        return []


def speed():
    peak = [0]; stop = threading.Event()

    def watch():
        while not stop.wait(1):
            try:
                peak[0] = max(peak[0], int(subprocess.check_output(["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"]).split()[0]))
            except (OSError, ValueError, subprocess.SubprocessError):
                pass
    threading.Thread(target=watch, daemon=True).start()
    o, _ = gpu(6, 0, 1024, "_full", stop=2); stop.set()
    s = [v["seconds"] for v in lines("_full")]
    ok = o["certified"] + o["edge"] + o["cap"] == 2 << 26 and sum(o["log2_hist"].values()) == o["certified"]
    return ok, {"starts": o["starts_done"], "edge": o["edge"], "cap": o["cap"], "chunk_seconds": [s[0], round(s[1] - s[0], 1)],
                "starts_per_second": [round((1 << 26) / s[0]), round((1 << 26) / (s[1] - s[0]))], "gpu_memory_peak_MiB": peak[0],
                "checkpoint_bytes": os.path.getsize("ckpt_exit_n6_c0_full.npz")}


def resume():
    kill_after = 0.5 * (lines("_full")[1]["seconds"] - lines("_full")[0]["seconds"])
    ck = "ckpt_exit_n6_c0_cut.npz"
    for f in (ck, "chunks_n6_c0_cut.jsonl", "exit_n6_c0_cut.json", "sample_n6_c0_cut.npy", "chunkmax_n6_c0_cut.npy"):
        if os.path.exists(f):
            os.remove(f)  # own output of an earlier, unfinished attempt at this step
    p = gpu(6, 0, 1024, "_cut", stop=2, wait=False)
    while not lines("_cut"):
        if p.poll() is not None:
            raise RuntimeError("ended before the first chunk")
        time.sleep(0.05)
    time.sleep(kill_after); killed = p.poll() is None; p.kill(); p.wait()
    with np.load(ck) as z:
        at = int(z["chunks_done"])
    a, sa = gpu(6, 0, 1024, "_cut", stop=2); b, sb = load(6, 0, "_full")
    with np.load(ck) as z, np.load("ckpt_exit_n6_c0_full.npz") as w:
        same = {k: bool(np.array_equal(np.sort(z[k]), np.sort(w[k])) if k == "unres" else np.array_equal(z[k], w[k]))
                for k in w.files if k != "elapsed"}
    same["result"] = {k: v for k, v in a.items() if k != "seconds"} == {k: v for k, v in b.items() if k != "seconds"}
    same["sample_file"] = bool(np.array_equal(sa, sb))
    same["chunk_lines"] = [{k: v for k, v in q.items() if k != "seconds"} for q in lines("_cut")] == \
                          [{k: v for k, v in q.items() if k != "seconds"} for q in lines("_full")]
    return killed and at == 1 and all(same.values()), {"killed_after_s_in_chunk_2": round(kill_after, 1), "was_running": killed,
                                                       "chunks_in_checkpoint": at, "equal": same}


def old():
    """ant_exit_fast.py against ant_exit.py: every start of n = 3, 4, 5 and the summary of the two 6 x 6 chunks."""
    res = {}; compared = 0
    for q in [f"_n{n}_c{c}_all" for n in (3, 4, 5) for c in range(n)] + ["_n6_c0_full"]:
        a, b = (json.load(open(os.path.join(d, f"exit{q}.json"))) for d in (".", OLD))
        s, z = (np.load(os.path.join(d, f"sample{q}.npy"), mmap_mode="r") for d in (".", OLD))
        u, v = (np.load(os.path.join(d, f"chunkmax{q}.npy")) for d in (".", OLD))
        fields = [k for k in b if k not in ("seconds", "spread_hist") and a[k] != b[k]]
        res[q[1:]] = {"starts": a["starts_done"], "values_compared": int((z[:, 0] > 0).sum()), "different": int((s != z).any(1).sum()),
                      "fields_that_differ": fields, "chunk_maxima_equal": bool(np.array_equal(u, v))}
        compared += res[q[1:]]["values_compared"]
    ok = all(v["different"] == 0 and not v["fields_that_differ"] and v["chunk_maxima_equal"] for v in res.values())
    return ok, {"values_compared": compared, **res}


if __name__ == "__main__":
    work = os.path.abspath(sys.argv[1])
    if os.path.normcase(work) == os.path.normcase(OLD):
        sys.exit("STOP: this folder holds the first Phase B; give a new one")
    os.makedirs(work, exist_ok=True); os.chdir(work)
    for f, h in SHA.items():
        if hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest() != h:
            sys.exit(f"STOP: hash differs: {f}")
    steps = {f.__name__: f for f in (speed, resume, small, ident4, all5, ident5, old)}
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
