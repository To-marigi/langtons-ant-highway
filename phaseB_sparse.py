"""Phase B of the sparse censuses: the pipeline on starts whose results are already known.

usage: python -P phaseB_sparse.py WORKDIR KNOWN part ...      (parts: small known5 known6 box9 lowcap stop; default all)
KNOWN is the folder with the result files of the author's earlier censuses. One line per part goes to results.jsonl.
"""
import glob, json, math, os, subprocess, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
WORK, KNOWN = map(os.path.abspath, sys.argv[1:3]); parts = sys.argv[3:] or ["small", "known5", "known6", "box9", "lowcap", "stop"]
import sparse_cpu, sparse_gpu
SUMMARY = ("total", "certified", "edge", "cap", "max_transient", "argmax_rank", "log2_hist")


def folder(name):
    p = os.path.join(WORK, name); os.makedirs(p); return p


def driver(where, *a, wait=True):
    p = subprocess.Popen([sys.executable, "-P", os.path.join(HERE, "run_sparse.py"), where, *map(str, a)])
    return p.wait() if wait else p


def js(*p):
    return json.load(open(os.path.join(*p)))


def same_as_before(where, m, k, old):
    """Every stored quantity of an earlier census: counts, longest, number of the longest, histogram, sample."""
    a, b = js(where, f"gpu_m{m}_k{k}.json"), js(old, f"sparse_m{m}_k{k}.json")
    s, t = np.load(os.path.join(where, f"sample_m{m}_k{k}.npy")), np.load(os.path.join(old, f"sample_m{m}_k{k}.npy"))
    return all(a[q] == b[q] for q in SUMMARY + ("sample_every",)) and np.array_equal(s, t[:len(s)]) and bool((t[len(s):] == -1).all())


def small():
    """Every start of 3 x 3 and of 5 x 5 with at most 5 black cells on the CPU as well; all 2^25 starts of 5 x 5 on the GPU."""
    checked = different = 0
    for m, ks in ((3, range(10)), (5, range(6))):
        for k in ks:
            _, s, _ = sparse_gpu.run(m, k, sample_every=1, log=str)
            c = sparse_cpu.cpu(np.arange(len(s)), m, k, sparse_gpu.CAP); checked += len(s); different += int((s != c).any(1).sum())
    total, best = 0, (0, 0)
    for k in range(26):
        o, _, _ = sparse_gpu.run(5, k, log=str); total += o["certified"]
        best = max(best, (o["max_transient"], sum(1 << p for p in sparse_gpu.unrank(o["argmax_rank"], k, 5))))
    e = js(KNOWN, "summary_n5.json")
    return different == 0 and total == e["certified"] == 1 << 25 and best == (e["max_transient"], e["argmax_cfg"]), {
        "all_on_cpu": checked, "different": different, "box5_certified": total, "box5_longest": best}


def known5():
    w = folder("known5"); rc = driver(w, 11, 0, 5); f = js(w, "final.json"); same = [same_as_before(w, 11, k, KNOWN) for k in range(6)]
    return rc == 0 and f["valid"] and f["halted_at_k"] is None and f["unresolved"] == 0 and all(same), {"same": same}


def known6():
    w = folder("known6"); rc = driver(w, 11, 6, 6); f = js(w, "final.json"); same = same_as_before(w, 11, 6, KNOWN)
    s = f["runs"][0]["stage1"]
    return rc == 0 and f["valid"] and f["unresolved"] == 0 and same, {"same": same, "seconds": round(s["seconds"], 1), "per_second": round(s["total"] / s["seconds"])}


def box9():
    w = folder("box9"); rc = driver(w, 9, 7, 7); f = js(w, "final.json"); same = same_as_before(w, 9, 7, os.path.join(KNOWN, "box9_k7_main"))
    s = f["runs"][0]["stage1"]
    return rc == 0 and f["valid"] and f["unresolved"] == 0 and same, {"same": same, "seconds": round(s["seconds"], 1), "per_second": round(s["total"] / s["seconds"])}


def lowcap():
    """With a cap of 40,000 steps some starts go to stage 2; the final outcome must not change."""
    w = folder("lowcap"); m, k = 9, 3; full, _, _ = sparse_gpu.run(m, k, log=str); env = dict(os.environ, TEST_CAP="40000", PYTHONPATH=HERE)
    for script in ("sparse_gpu.py", "sparse_cpu.py"):
        subprocess.run([sys.executable, "-P", os.path.join(HERE, script), str(m), str(k)], cwd=w, env=env, check=True, stdout=subprocess.DEVNULL)
    a, b = js(w, f"gpu_m{m}_k{k}.json"), js(w, f"cpu_m{m}_k{k}.json"); hist = {int(q): v for q, v in a["log2_hist"].items()}
    late = [json.loads(x)["transient"] for x in open(os.path.join(w, f"undecided_m{m}_k{k}.jsonl")) if x.strip()]
    for t in late:
        hist[t.bit_length() - 1] = hist.get(t.bit_length() - 1, 0) + 1
    ok = a["certified"] + len(late) == a["total"] and {str(q): v for q, v in hist.items()} == full["log2_hist"]
    return ok and len(late) > 100 and not b["unresolved"] and not b["sample_mismatches"] and (b["max_transient"], b["argmax_rank"]) == (full["max_transient"], full["argmax_rank"]), {
        "stage2": len(late), "longest": b["max_transient"]}


def stop():
    """9 x 9 with k = 6 (5 chunks): once in one go; once stopped by the STOP file, then ended by force, then finished."""
    def lines(w):
        p = os.path.join(w, "chunks_m9_k6.jsonl"); return sum(1 for _ in open(p)) if os.path.exists(p) else 0

    def until(w, n):
        t = time.time()
        while lines(w) < n:
            assert time.time() - t < 120; time.sleep(0.05)
    one, two = folder("stop_one"), folder("stop_two"); ok = driver(one, 9, 6, 6) == 0
    p = driver(two, 9, 6, 6, wait=False); until(two, 1); open(os.path.join(two, "STOP"), "w").close(); ok &= p.wait() == 0; at = [lines(two)]
    ok &= not os.path.exists(os.path.join(two, "final.json"))
    p = driver(two, 9, 6, 6, wait=False); until(two, at[0] + 1); p.kill(); p.wait(); time.sleep(2); at.append(lines(two)); ok &= at[1] < 5
    ok &= not os.path.exists(os.path.join(two, "final.json")) and driver(two, 9, 6, 6) == 0
    f, g = js(one, "final.json"), js(two, "final.json")
    for r in (f, g):
        r["runs"][0]["stage1"].pop("seconds")
    same = f == g and all(np.array_equal(np.load(os.path.join(one, x)), np.load(os.path.join(two, x))) for x in ("sample_m9_k6.npy", "chunkmax_m9_k6.npy"))
    return bool(ok and same and f["valid"]), {"stopped_at": at, "same": same, "longest": f["max_transient"]}


if __name__ == "__main__":
    sparse_cpu.set_num_threads(max(1, os.cpu_count() - 2)); os.makedirs(WORK, exist_ok=True); bad = 0
    for part in parts:
        t = time.time(); ok, info = globals()[part](); bad += not ok; line = json.dumps({"part": part, "ok": bool(ok), "seconds": round(time.time() - t, 1), **info})
        print(line, flush=True)
        with open(os.path.join(WORK, "results.jsonl"), "a") as f:
            f.write(line + "\n")
    print("ALL OK" if not bad else f"FAILED: {bad}"); sys.exit(bool(bad))
