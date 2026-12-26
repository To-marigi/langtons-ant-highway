"""Phase B of the all-places census: the pipeline on boxes smaller than 13 x 13.

usage: python -P phaseB_place.py WORKDIR part ...            (parts: numbers control small known lowcap stop; default all)
One line per part goes to results.jsonl.
"""
import itertools, json, math, os, random, subprocess, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
WORK = os.path.abspath(sys.argv[1]); parts = sys.argv[2:] or ["numbers", "control", "small", "known", "lowcap", "stop"]
import place_cpu, place_gpu
# Longest T of all colourings of the 5 x 5 square for every place of the ant, published by Oliver Boersma
# (langtons-ant-4x4); rows from the north, columns from the west.
BOX5 = [231811, 218568, 273821, 231824, 233236,
        273820, 233230, 233231, 231817, 233223,
        219673, 273822, 233232, 233233, 231823,
        273824, 233234, 231822, 273823, 233235,
        351374, 218071, 234449, 233237, 273825]
# Starts with nine black cells that never build a highway: box in which they stand, cells (x east, y north) from the ant.
# Bartosz Naskrecki, then two by Henrique Balieiro; proved in nasqret/langton, data/certificates/9.json, 9b.json, 9c.json.
NEVER = [(15, [(-2, 1), (2, 7), (3, 4), (3, 14), (4, 4), (4, 7), (4, 11), (5, 5), (5, 8)]),
         (13, [(-2, 1), (3, 4), (4, 4), (5, 5), (4, 7), (7, 11), (6, 11), (5, 8), (2, 7)]),
         (15, [(-2, 1), (3, 4), (4, 4), (5, 5), (4, 7), (5, 10), (5, 8), (2, 7), (5, 14)])]


def folder(name):
    p = os.path.join(WORK, name); os.makedirs(p); return p


def driver(where, *a, wait=True):
    p = subprocess.Popen([sys.executable, "-P", os.path.join(HERE, "run_place.py"), where, *map(str, a)])
    return p.wait() if wait else p


def js(*p):
    return json.load(open(os.path.join(*p)))


def placed(w, h, k):
    return w * h * math.comb(w * h, k)


def numbers():
    """The numbering meets every start once: compared with a direct list for small boxes; 13 x 13: total, and random numbers back and forth."""
    listed = 0; ok = True
    for m, k in [(1, 0), (1, 1), *((2, k) for k in range(5)), *((3, k) for k in range(5)), (4, 2), (4, 3), (5, 2), (5, 3), (7, 2), (13, 1)]:
        around = [(x, y) for x in range(1 - m, m) for y in range(1 - m, m)]; direct = set()
        for s in itertools.combinations(around, k):  # all sets that fit into some m x m box together with the ant
            if all(max(0, *c) - min(0, *c) < m for c in ([x for x, _ in s] + [0], [y for _, y in s] + [0])):
                direct.add(frozenset(s))
        n = place_gpu.tables(m, k)[1][-1]; mine = {frozenset(place_cpu.cells_of(i, m, k)) for i in range(n)}
        ok &= mine == direct and len(mine) == n; listed += n
    for k in range(7):
        n = place_gpu.tables(13, k)[1][-1]; ok &= n == placed(13, 13, k) - 2 * placed(12, 13, k) + placed(12, 12, k)
        for i in [0, n - 1] + [random.randrange(n) for _ in range(2000)]:
            place_cpu.cells_of(i, 13, k)  # stops the program when the number does not come back
    return ok, {"listed": listed}


def control():
    """Starts that never build a highway: stage 1 must leave them open, and stage 2 must not certify them."""
    r = []
    for m, black in NEVER:
        n = place_gpu.number_of_shape(black, m); o, _, _ = place_gpu.run(m, 9, ranges=[(n - 8, n + 9)], sample_every=place_gpu.tables(m, 9)[1][-1], log=str)
        r.append((n in o["undecided"], o["certified"], int(place_cpu.cpu([n], m, 9, place_cpu.STEPS, place_cpu.BOARD)[0, 0])))
    return all(q[0] and q[2] != 1 for q in r), {"open_in_stage1": [q[0] for q in r], "neighbours_certified": [q[1] for q in r], "stage2_status": [q[2] for q in r]}


def small():
    """Every start of 3 x 3, of 5 x 5 with k <= 5 and of 7 x 7 with k <= 3 on the CPU as well; all starts of 5 x 5 against the published table."""
    checked = different = 0
    for m, ks in ((3, range(10)), (5, range(6)), (7, range(4))):
        for k in ks:
            _, s, _ = place_gpu.run(m, k, sample_every=1, log=str)
            c = place_cpu.cpu(np.arange(len(s)), m, k, place_gpu.CAP); checked += len(s); different += int((s != c).any(1).sum())
    total = 0; best = [-1] * 25
    for k in range(26):
        o, _, _ = place_gpu.run(5, k, slow_from=200_000, log=str); total += o["certified"]
        t = place_cpu.cpu(o["slow"], 5, k, place_gpu.CAP)[:, 1].tolist(); best = [max(b, q[0] - 1) for b, q in zip(best, place_cpu.places(dict(zip(o["slow"], t)), 5, k))]
    return different == 0 and total == (25 << 25) - (40 << 20) + (16 << 16) and best == BOX5, {
        "all_on_cpu": checked, "different": different, "box5_certified": total, "box5_longest_by_place": best}


def known():
    """11 x 11 with k <= 5 as in the main run. Condition 7 compares the part with the ant in the centre with the finished census."""
    w = folder("known"); rc = driver(w, 11, 0, 5); f = js(w, "final.json"); s = f["runs"][5]["stage1"]
    return rc == 0 and f["valid"] and f["halted_at_k"] is None and f["unresolved"] == 0, {
        "total": f["total"], "longest": f["max_transient"], "seconds": round(s["seconds"], 1), "per_second": round(s["total"] / s["seconds"])}


def lowcap():
    """With a cap of 80,000 steps some starts go to stage 2, and "slow" means 50,000 steps here; the final outcome must not change."""
    m, k = 9, 3; r = []
    for name, more in (("cap_full", {}), ("cap_low", {"TEST_CAP": "80000"})):
        w = folder(name); env = dict(os.environ, TEST_SLOW="50000", PYTHONPATH=HERE, **more)
        for script in ("place_gpu.py", "place_cpu.py"):
            subprocess.run([sys.executable, "-P", os.path.join(HERE, script), str(m), str(k)], cwd=w, env=env, check=True, stdout=subprocess.DEVNULL)
        a, b = js(w, f"gpu_m{m}_k{k}.json"), js(w, f"cpu_m{m}_k{k}.json"); hist = {int(q): v for q, v in a["log2_hist"].items()}
        late = [json.loads(x)["transient"] for x in open(os.path.join(w, f"undecided_m{m}_k{k}.jsonl")) if x.strip()]
        for t in late:
            hist[t.bit_length() - 1] = hist.get(t.bit_length() - 1, 0) + 1
        r.append((len(late), a["n_slow"], b["unresolved"] or b["sample_mismatches"] or b["chunk_maxima_mismatches"] or b["slow_mismatches"], a["certified"] + len(late) == a["total"],
                  hist, *(b[q] for q in ("centre_hist", "max_transient", "argmax_rank", "slowest", "places"))))
    return r[0][0] == 0 and r[1][0] > 100 and r[0][1] > r[1][1] > 0 and all(not q[2] and q[3] for q in r) and r[0][4:] == r[1][4:], {
        "stage2": r[1][0], "slow_in_stage1": [r[0][1], r[1][1]], "longest": r[0][6]}


def stop():
    """11 x 11 with k = 4 (3 chunks): once in one go; once stopped by the STOP file, then ended by force, then finished."""
    def lines(w):
        p = os.path.join(w, "chunks_m11_k4.jsonl"); return sum(1 for _ in open(p)) if os.path.exists(p) else 0

    def until(w, n):
        t = time.time()
        while lines(w) < n:
            assert time.time() - t < 120; time.sleep(0.05)
    one, two = folder("stop_one"), folder("stop_two"); ok = driver(one, 11, 4, 4) == 0
    p = driver(two, 11, 4, 4, wait=False); until(two, 1); open(os.path.join(two, "STOP"), "w").close(); ok &= p.wait() == 0; at = [lines(two)]
    ok &= not os.path.exists(os.path.join(two, "final.json"))
    p = driver(two, 11, 4, 4, wait=False); until(two, at[0] + 1); p.kill(); p.wait(); time.sleep(2); at.append(lines(two)); ok &= at[1] < 3
    ok &= not os.path.exists(os.path.join(two, "final.json")) and driver(two, 11, 4, 4) == 0
    f, g = js(one, "final.json"), js(two, "final.json")
    for r in (f, g):
        r["runs"][0]["stage1"].pop("seconds")
    same = f == g and all(np.array_equal(np.load(os.path.join(one, x)), np.load(os.path.join(two, x))) for x in ("sample_m11_k4.npy", "chunkmax_m11_k4.npy"))
    return bool(ok and same and f["valid"]), {"stopped_at": at, "same": same, "longest": f["max_transient"]}


if __name__ == "__main__":
    place_cpu.set_num_threads(max(1, os.cpu_count() - 2)); os.makedirs(WORK, exist_ok=True); bad = 0
    for part in parts:
        t = time.time(); ok, info = globals()[part](); bad += not ok; line = json.dumps({"part": part, "ok": bool(ok), "seconds": round(time.time() - t, 1), **info})
        print(line, flush=True)
        with open(os.path.join(WORK, "results.jsonl"), "a") as f:
            f.write(line + "\n")
    print("ALL OK" if not bad else f"FAILED: {bad}"); sys.exit(bool(bad))
