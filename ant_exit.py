"""Exhaustive GPU check of all 2^(n*n) colourings of an n x n square with the ant standing just
above column `col` of its top row, facing away from it (PREREG_box6_exit0.md, section 4.1).
Same highway certificate, step count and cap as ant_sparse.py, from which the kernel is taken.

Square: x = 0..n-1 (east), y = 0..n-1 (north). Ant: (col, n), facing north. Bit i of the number
of a colouring is cell (i % n, i // n). Inside the kernel the ant starts at the origin and y points
down, so cell (cx, cy) sits at (cx - col, n - cy). Box B = the square and the ant's start.

Aggregated on the GPU: counts per status, log2 histogram of transients, the largest transient of
every chunk with the highest number that attains it, the list of unresolved numbers, and the exact
(status, transient) of every SAMPLE-th number (for CPU checks).

usage: python ant_exit.py n col [nchunks] [stop_after_chunk]      (defaults: 1024 chunks, all)
env:   SAMPLE_EVERY (default 1000003), OUT_TAG, CRASH_AFTER_CHUNKS (tests of the resume)
Writes ckpt_exit_*.npz (atomic, after every chunk), exit_*.json, sample_*.npy, chunkmax_*.npy and
one line per chunk to chunks_*.jsonl. Running the same command again resumes from the checkpoint.
"""
import sys, os, time, json
import numpy as np
import cupy as cp

SRC = r'''
#define P 104
#define G 512
#define O 256
#define WPR (G/32)
#define WORDS (G*WPR)
extern "C" __global__ void ant(
    const int n, const int col, const long long lo, const long long total, const int cap,
    const int stepsPerLaunch, const long long sampleEvery,   // numbers lo <= cfg < total
    unsigned long long* counter, unsigned int* grid,
    long long* cur, int* st, int* ring, unsigned char* hdir, unsigned int* rbits,
    unsigned long long* agg,              // [0..3]=status counts, [4..35] log2 hist, [36]=max packed (transient, cfg - lo)
    long long* unres, int unresCap,
    int* sample, int nthreads)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= nthreads) return;
    unsigned int* g = grid + (size_t)tid * WORDS;
    int* S = st + tid * 13;
    int* R = ring + (size_t)tid * P;
    unsigned char* HD = hdir + (size_t)tid * P;
    unsigned int* RB = rbits + tid * 4;
    long long cfg = cur[tid];
    const int DX[4] = {0, 1, 0, -1};
    const int DY[4] = {-1, 0, 1, 0};
    int x = S[0], y = S[1], d = S[2], t = S[3], s = S[4];
    int minx = S[5], maxx = S[6], miny = S[7], maxy = S[8];
    int bminx = S[9], bmaxx = S[10], bminy = S[11], bmaxy = S[12];
    unsigned int rb0 = RB[0], rb1 = RB[1], rb2 = RB[2], rb3 = RB[3];
    int budget = stepsPerLaunch;
    int lastSpread = 0;
    while (budget > 0) {
        if (cfg < 0) {
            unsigned long long c = atomicAdd(counter, 1ULL);
            if ((long long)c >= total) { cfg = -2; break; }
            cfg = (long long)c;
            for (int i = 0; i < n * n; i++)
                if ((cfg >> i) & 1) {
                    int cx = O + (i % n) - col, cy = O + n - (i / n);
                    g[cy * WPR + (cx >> 5)] |= 1u << (cx & 31);
                }
            x = 0; y = 0; d = 0; t = 0; s = 0;
            minx = -col; maxx = n - 1 - col; miny = 0; maxy = n;
            bminx = minx; bmaxx = maxx; bminy = miny; bmaxy = maxy;
            rb0 = rb1 = rb2 = rb3 = 0;
        }
        int done = 0;
        int lim = budget;
        int it = 0;
        for (; it < lim; it++) {
            t++;
            int k = t % P;
            int pr = R[k];
            int pd = HD[k];
            int idx = (O + y) * WPR + ((O + x) >> 5);
            unsigned int bit = 1u << ((O + x) & 31);
            unsigned int w = g[idx];
            int c = (w & bit) ? 1 : 0;
            unsigned int kb = 1u << (k & 31);
            int ki = k >> 5;
            unsigned int old = (ki == 0 ? rb0 : ki == 1 ? rb1 : ki == 2 ? rb2 : rb3);
            int oc = (old & kb) ? 1 : 0;
            if ((t > P && c != oc) || t == P) {
                s = t; bminx = minx; bmaxx = maxx; bminy = miny; bmaxy = maxy;
            }
            unsigned int nw = c ? (old | kb) : (old & ~kb);
            if (ki == 0) rb0 = nw; else if (ki == 1) rb1 = nw; else if (ki == 2) rb2 = nw; else rb3 = nw;
            d = c ? ((d + 3) & 3) : ((d + 1) & 3);
            g[idx] = w ^ bit;
            x += DX[d]; y += DY[d];
            if (x < minx) minx = x; if (x > maxx) maxx = x;
            if (y < miny) miny = y; if (y > maxy) maxy = y;
            if (x <= -O + 2 || x >= O - 2 || y <= -O + 2 || y >= O - 2) { done = 2; break; }
            if (t > 2 * P && t - s >= P) {
                int px = (pr & 0xffff) - 32768, py = ((pr >> 16) & 0xffff) - 32768;
                int ddx = x - px, ddy = y - py;
                if (d == pd && (ddx == 2 || ddx == -2) && (ddy == 2 || ddy == -2)) {
                    int cx = 0, cy = 0;
                    if (x < bminx) cx = bminx - x; else if (x > bmaxx) cx = x - bmaxx;
                    if (y < bminy) cy = bminy - y; else if (y > bmaxy) cy = y - bmaxy;
                    int sx0 = x, sx1 = x, sy0 = y, sy1 = y;
                    for (int q = 0; q < P; q++) {
                        int qx = (R[q] & 0xffff) - 32768, qy = ((R[q] >> 16) & 0xffff) - 32768;
                        if (qx < sx0) sx0 = qx; if (qx > sx1) sx1 = qx;
                        if (qy < sy0) sy0 = qy; if (qy > sy1) sy1 = qy;
                    }
                    int spread = (sx1 - sx0 > sy1 - sy0) ? (sx1 - sx0) : (sy1 - sy0);
                    lastSpread = spread;
                    if ((cx > cy ? cx : cy) > 2 * spread + 2) { done = 1; break; }
                }
            }
            R[k] = (x + 32768) | ((y + 32768) << 16);
            HD[k] = (unsigned char)d;
            if (t >= cap) { done = 3; break; }
        }
        budget -= (it + 1);
        if (done) {
            int tr = (done == 1) ? (s - (P - 1)) : t;
            atomicAdd(&agg[done], 1ULL);
            if (done == 1) {
                int b = 0; unsigned int v = (unsigned int)(tr > 0 ? tr : 1);
                while (v >>= 1) b++;
                atomicAdd(&agg[4 + b], 1ULL);
                unsigned long long packed = ((unsigned long long)(unsigned int)tr << 32) | (unsigned long long)(cfg - lo);
                atomicMax(&agg[36], packed);
                atomicAdd(&agg[64 + (lastSpread < 63 ? lastSpread : 63)], 1ULL);
            } else {
                unsigned long long j = atomicAdd(&agg[37], 1ULL);
                if ((long long)j < unresCap) unres[j] = cfg;
            }
            if (cfg % sampleEvery == 0) {
                long long si = cfg / sampleEvery;
                sample[2 * si] = done; sample[2 * si + 1] = tr;
            }
            int x0 = O + minx - 1, x1 = O + maxx + 1, y0 = O + miny - 1, y1 = O + maxy + 1;
            if (x0 < 0) x0 = 0; if (y0 < 0) y0 = 0; if (x1 > G - 1) x1 = G - 1; if (y1 > G - 1) y1 = G - 1;
            for (int yy = y0; yy <= y1; yy++)
                for (int wx = x0 >> 5; wx <= (x1 >> 5); wx++) g[yy * WPR + wx] = 0;
            for (int i = 0; i < P; i++) { R[i] = 0; HD[i] = 0; }
            cfg = -1;
        }
    }
    cur[tid] = cfg;
    S[0] = x; S[1] = y; S[2] = d; S[3] = t; S[4] = s;
    S[5] = minx; S[6] = maxx; S[7] = miny; S[8] = maxy;
    S[9] = bminx; S[10] = bmaxx; S[11] = bminy; S[12] = bmaxy;
    RB[0] = rb0; RB[1] = rb1; RB[2] = rb2; RB[3] = rb3;
}
'''

UCAP = 1 << 20  # length of the list of unresolved numbers


def black_cells(cfg, n):
    """Black cells of colouring cfg as (x, y), y north."""
    return [(i % n, i // n) for i in range(n * n) if cfg >> i & 1]


def replace_synced(path, write):
    """Write path + '.tmp', force it to disk, then rename it over path."""
    with open(path + ".tmp", "wb") as f:
        write(f); f.flush(); os.fsync(f.fileno())
    os.replace(path + ".tmp", path)


def run(n, col, nthreads=65536, cap=2_000_000, spl=20000, sample_every=1_000_003, log=print, nchunks=1024,
        stop_after=None, ckpt=None, chunklog=None, crash_after_chunks=0):
    total = 1 << (n * n)
    assert 1 <= n <= 7 and 0 <= col < n and nchunks <= total
    bounds = [total * i // nchunks for i in range(nchunks + 1)]
    assert max(b - a for a, b in zip(bounds, bounds[1:])) <= 1 << 32, "cfg - lo must fit in 32 bits"
    end = nchunks if stop_after is None else stop_after
    kern = cp.RawKernel(SRC, 'ant')
    grid = cp.zeros(nthreads * 512 * 16, cp.uint32)
    cur = cp.full(nthreads, -1, cp.int64)
    st = cp.zeros(nthreads * 13, cp.int32)
    ring = cp.zeros(nthreads * 104, cp.int32)
    hdir = cp.zeros(nthreads * 104, cp.uint8)
    rbits = cp.zeros(nthreads * 4, cp.uint32)
    agg = cp.zeros(128, cp.uint64)
    unres = cp.full(UCAP, -1, cp.int64)
    sample = cp.full(2 * ((total - 1) // sample_every + 1), -1, cp.int32)
    counter = cp.zeros(1, cp.uint64)
    bs = 128
    nb = (nthreads + bs - 1) // bs
    params = [n, col, nthreads, cap, spl, sample_every, nchunks]
    # After each chunk all threads have drained (cur < 0 everywhere), so (agg, unres, sample, chunkmax)
    # is a complete summary of the numbers below the end of the chunk.
    chunkmax = np.full((nchunks, 2), -1, np.int64)  # transient, number; -1 if nothing certified
    first_chunk = 0; elapsed0 = 0.0
    if ckpt and os.path.exists(ckpt):
        with np.load(ckpt) as z:
            assert list(z["params"]) == params, "checkpoint params differ"
            agg = cp.asarray(z["agg"]); unres = cp.asarray(z["unres"]); sample = cp.asarray(z["sample"])
            chunkmax = z["chunkmax"].copy(); first_chunk = int(z["chunks_done"]); elapsed0 = float(z["elapsed"])
        log(f"  resumed from {ckpt}: {first_chunk}/{nchunks} chunks done")
    t0 = time.time(); last = t0; launches = 0
    for ci in range(first_chunk, end):
        lo, hi = bounds[ci], bounds[ci + 1]
        counter[...] = lo
        cur[...] = -1
        agg[36] = 0
        while True:
            kern((nb,), (bs,), (np.int32(n), np.int32(col), np.int64(lo), np.int64(hi), np.int32(cap), np.int32(spl),
                                 np.int64(sample_every), counter, grid, cur, st, ring,
                                 hdir, rbits, agg, unres, np.int32(UCAP), sample, np.int32(nthreads)))
            launches += 1
            if launches % 20 == 0:
                cp.cuda.Device().synchronize()
                c = int(counter.get()[0])
                if c >= hi and int((cur >= 0).sum()) == 0:
                    break
                if time.time() - last > 60:
                    log(f"  n={n} col={col} {min(c, hi)}/{total} ({100 * min(c, hi) / total:.2f}%) "
                        f"chunk {ci + 1}/{nchunks} {elapsed0 + time.time() - t0:.0f}s")
                    last = time.time()
        a = agg.get(); el = elapsed0 + time.time() - t0
        assert int(a[1] + a[2] + a[3]) == hi, "starts lost: counts do not add up to the end of the chunk"
        if a[36]:
            chunkmax[ci] = int(a[36]) >> 32, lo + (int(a[36]) & 0xffffffff)
        if ckpt:
            replace_synced(ckpt, lambda f: np.savez(f, params=np.array(params, np.int64), agg=a, unres=unres.get(),
                                                    sample=sample.get(), chunkmax=chunkmax, chunks_done=ci + 1, elapsed=el))
        if chunklog:
            with open(chunklog, "a") as f:
                f.write(json.dumps({"chunk": ci, "end": hi, "seconds": round(el, 1), "certified": int(a[1]), "edge": int(a[2]),
                                    "cap": int(a[3]), "chunk_max": int(chunkmax[ci, 0]), "chunk_argmax": int(chunkmax[ci, 1])}) + "\n")
                f.flush(); os.fsync(f.fileno())
        if crash_after_chunks and ci + 1 - first_chunk >= crash_after_chunks:
            os._exit(3)
    a = agg.get()
    best = max((tuple(map(int, v)) for v in chunkmax), default=(-1, -1))  # ties: the highest number
    out = {
        "n": n, "col": col, "total": total, "nchunks": nchunks, "chunks_done": max(first_chunk, end),
        "starts_done": bounds[max(first_chunk, end)], "seconds": elapsed0 + time.time() - t0,
        "cap_steps": cap, "certified": int(a[1]), "edge": int(a[2]), "cap": int(a[3]),
        "max_transient": best[0], "argmax_cfg": best[1], "argmax_cells": black_cells(best[1], n) if best[1] >= 0 else None,
        "log2_hist": {int(b): int(a[4 + b]) for b in range(32) if a[4 + b]},
        "n_unresolved": int(a[37]), "unresolved_cfgs": sorted(int(v) for v in unres.get()[:min(int(a[37]), UCAP)]),
        "sample_every": sample_every,
        "spread_hist": {int(b): int(a[64 + b]) for b in range(64) if a[64 + b]},
    }
    return out, sample.get().reshape(-1, 2), chunkmax


if __name__ == "__main__":
    n = int(sys.argv[1]); col = int(sys.argv[2])
    nchunks = int(sys.argv[3]) if len(sys.argv) > 3 else 1024
    stop = int(sys.argv[4]) if len(sys.argv) > 4 else None
    name = f"n{n}_c{col}{os.environ.get('OUT_TAG', '')}"
    out, sample, chunkmax = run(n, col, sample_every=int(os.environ.get("SAMPLE_EVERY", 1_000_003)), nchunks=nchunks,
                                stop_after=stop, log=lambda s: print(s, flush=True), ckpt=f"ckpt_exit_{name}.npz",
                                chunklog=f"chunks_{name}.jsonl", crash_after_chunks=int(os.environ.get("CRASH_AFTER_CHUNKS", "0")))
    replace_synced(f"sample_{name}.npy", lambda f: np.save(f, sample))
    replace_synced(f"chunkmax_{name}.npy", lambda f: np.save(f, chunkmax))
    replace_synced(f"exit_{name}.json", lambda f: f.write(json.dumps(out).encode()))
    print(json.dumps({q: v for q, v in out.items() if q != "unresolved_cfgs"}), flush=True)
