"""Stage 1 of the sparse censuses: all colourings with exactly k black cells in the m x m box centred on the ant.

usage: python sparse_gpu.py m k            writes gpu_m{m}_k{k}.json, sample_*.npy, chunkmax_*.npy, chunks_*.jsonl, ckpt_*.npz
The ant starts in the centre (m odd), facing north. Numbers are colex ranks, cells p = 0..m*m-1 with
x = p % m - m // 2 (east) and y = m // 2 - p // m (north), exactly as in ant_sparse.py.

The kernel is that of ant_exit_fast.py (loaded from there) with three replacements, all in the lines that
set up a start: the parameters, the black cells, and the first rectangle, which is now the box. Steps,
certificate, limits and counting are the same text. The ant is started in the centre itself. No first
exit is computed, so the step count needs no correction and no two starts share a run.
The highway lemma asks only for a rectangle that contains the black cells and the start of the ant.

Rules fixed for every run: chunk = at most 2^26 numbers; sample = every max(1, total // 50,000)-th number.
A file named STOP in the working folder ends the program between two launches; the same command continues.
"""
import json, math, os, sys, time
import numpy as np
import cupy as cp
from ant_exit_fast import SRC, UCAP, replace_synced

CAP, THREADS, PERIODS = 2_000_000, 24_576, 1024


def replaced(src, pairs):
    for old, new in pairs:
        assert src.count(old) == 1, "ant_exit_fast.py is not the expected program"
        src = src.replace(old, new)
    return src


KERNEL = replaced(SRC, [
    ("const int n, const int col, const long long lo,", "const int m, const int K, const u64* binom, const long long lo,"),
    ("""            for (int i = 0; i < n * n; i++)
                if ((cfg >> i) & 1) {
                    int cx = O + (i % n) - col, cy = O + n - (i / n);
                    g[tile(cx, cy)] |= 1ull << ((cx & 7) | (cy & 7) << 3);
                }
""", """            u64 left = (u64)cfg; int q = m * m - 1;
            for (int i = K; i >= 1; i--, q--) {                      // binom[q * (K + 1) + i] = C(q, i)
                while (binom[q * (K + 1) + i] > left) q--;
                left -= binom[q * (K + 1) + i];
                int cx = O + q % m - m / 2, cy = O + q / m - m / 2;
                g[tile(cx, cy)] |= 1ull << ((cx & 7) | (cy & 7) << 3);
            }
"""),
    ("minx = O - col; maxx = O + n - 1 - col; miny = O; maxy = O + n;", "minx = miny = O - m / 2; maxx = maxy = O + m / 2;")])


def unrank(r, k, m):
    """Cells of colouring number r, largest first."""
    cells = []; p = m * m - 1
    for i in range(k, 0, -1):
        while math.comb(p, i) > r:
            p -= 1
        r -= math.comb(p, i); cells.append(p); p -= 1
    return cells


def partition(total):
    """The chunks of a complete run."""
    n = -(-total >> 26)
    return [(total * i // n, total * (i + 1) // n) for i in range(n)]


def run(m, k, name=None, cap=CAP, ranges=None, sample_every=None, log=print):
    """Run all numbers (or, for tests, the given ranges). With a name, save after every chunk and continue from there."""
    total = math.comb(m * m, k); ranges = ranges or partition(total)
    every = sample_every or max(1, total // 50_000)
    assert m % 2 and 1 <= m <= 63 and 0 <= k <= m * m and total < 1 << 62 and all(0 < b - a <= 1 << 32 for a, b in ranges)
    kern = cp.RawKernel(KERNEL, "ant")
    binom = cp.asarray(np.array([[min(math.comb(p, i), 1 << 63) for i in range(k + 1)] for p in range(m * m)], np.uint64).ravel())
    grid = cp.zeros(THREADS * 4096, cp.uint64); cur = cp.empty(THREADS, cp.int64); st = cp.zeros(THREADS * 17, cp.int32)
    agg = cp.zeros(128, cp.uint64); unres = cp.full(UCAP, -1, cp.int64); counter = cp.zeros(1, cp.uint64)
    sample = cp.full(2 * ((total - 1) // every + 1), -1, cp.int32)
    chunkmax = np.full((len(ranges), 2), -1, np.int64)  # transient, number
    params = [m, k, cap, every, len(ranges), THREADS, PERIODS]; first = 0; before = 0.0; ckpt = f"ckpt_{name}.npz"
    if name and os.path.exists(ckpt):
        with np.load(ckpt) as z:
            assert list(z["params"]) == params, "checkpoint of another run"
            agg = cp.asarray(z["agg"]); sample = cp.asarray(z["sample"]); unres[:len(z["unres"])] = cp.asarray(z["unres"])
            chunkmax[:len(z["chunkmax"])] = z["chunkmax"]; first = len(z["chunkmax"]); before = float(z["seconds"])
        log(f"continuing {name}: {first}/{len(ranges)} chunks done")
    t0 = last = time.time(); done = sum(b - a for a, b in ranges[:first])
    for i in range(first, len(ranges)):
        lo, hi = ranges[i]; done += hi - lo; counter[...] = lo; cur[...] = -1; agg[36] = 0
        while True:
            kern(((THREADS + 127) // 128,), (128,), (np.int32(m), np.int32(k), binom, np.int64(lo), np.int64(hi), np.int32(cap), np.int32(PERIODS),
                                                    np.int64(every), counter, grid, cur, st, agg, unres, np.int32(UCAP), sample, np.int32(THREADS)))
            c = int(counter.get()[0])  # waits for the kernel
            if name and os.path.exists("STOP"):
                log("stopped on request"); sys.exit(4)
            if c >= hi and int((cur >= 0).sum()) == 0:
                break
        a = agg.get(); s = before + time.time() - t0
        assert int(a[1] + a[2] + a[3]) == done, "the counts do not add up to the end of the chunk"
        if a[36]:
            chunkmax[i] = int(a[36]) >> 32, lo + (int(a[36]) & 0xffffffff)
        if name:
            replace_synced(ckpt, lambda f: np.savez(f, params=np.array(params), agg=a, unres=unres[:min(int(a[37]), UCAP)].get(),
                                                    sample=sample.get(), chunkmax=chunkmax[:i + 1], seconds=s))
            with open(f"chunks_{name}.jsonl", "a") as f:
                f.write(json.dumps({"chunk": i, "chunks": len(ranges), "done": done, "total": total, "seconds": round(s, 1), "certified": int(a[1]),
                                    "edge": int(a[2]), "cap": int(a[3]), "max": chunkmax[i].tolist()}) + "\n"); f.flush(); os.fsync(f.fileno())
        if time.time() - last > 30:
            last = time.time(); log(f"{name} {i + 1}/{len(ranges)} chunks, {s:.0f} s")
    a = agg.get(); top = max(map(tuple, chunkmax.tolist())); open_ = int(a[37])  # ties: the highest number
    out = {"m": m, "k": k, "total": total, "chunks": len(ranges), "seconds": before + time.time() - t0, "cap_steps": cap,
           "certified": int(a[1]), "edge": int(a[2]), "cap": int(a[3]), "max_transient": top[0], "argmax_rank": top[1],
           "log2_hist": {str(b): int(a[4 + b]) for b in range(32) if a[4 + b]}, "sample_every": every, "n_undecided": open_,
           "undecided": sorted(unres[:min(open_, UCAP)].get().tolist())}
    return out, sample.get().reshape(-1, 2), chunkmax


if __name__ == "__main__":
    m, k = int(sys.argv[1]), int(sys.argv[2]); name = f"m{m}_k{k}"
    out, sample, chunkmax = run(m, k, name, cap=int(os.environ.get("TEST_CAP", CAP)), log=lambda s: print(s, flush=True))
    replace_synced(f"sample_{name}.npy", lambda f: np.save(f, sample))
    replace_synced(f"chunkmax_{name}.npy", lambda f: np.save(f, chunkmax))
    replace_synced(f"gpu_{name}.json", lambda f: f.write(json.dumps(out).encode()))
