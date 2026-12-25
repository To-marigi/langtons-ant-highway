"""Faster version of ant_exit.py (PREREG_box6_exit0.md, section 4.1; change note CHANGE_box6_fast.md).
Exhaustive GPU check of all 2^(n*n) colourings of an n x n square with the ant standing just above
column `col` of its top row, facing away from it. Highway certificate, step count and cap as before.

Square: x = 0..n-1 (east), y = 0..n-1 (north). Ant: (col, n), facing north. Bit i of the number
of a colouring is cell (i % n, i // n). Inside the kernel the ant starts at (O, O) and Y points
down, so cell (cx, cy) sits at (O + cx - col, O + n - cy).

What differs from ant_exit.py (only how the same quantities are stored, and when they are looked at):
1. The board is kept as 8 x 8 tiles of 64 bits. The tile under the ant stays in registers and goes
   back to memory only when the ant leaves it (every 8 steps on average).
2. The last 104 readings are 4 words of 26 bits. They are compared with the readings 104 steps
   earlier after every 26 steps; the lowest differing bit gives the last mismatch s exactly.
3. The certificate is looked at when t is a multiple of 104, not after every step. So the pose 104
   steps earlier is the pose at the previous look, and no list of past poses is needed.
4. The rectangle B is saved at the end of the 26 steps that contain s. It contains the rectangle of
   the registered condition 3, so "distance > 2w + 2" from B implies the registered condition.
Hence a start counted here as reaching the highway satisfies all registered conditions, and s is the
same, because after a valid certificate no mismatch ever occurs again. The edge and the cap are also
looked at every 104 steps: a start that would be certified less than 104 steps (or, by 4., a few
periods) before the edge or the cap goes to the unresolved list, and stage 2 decides it.

Aggregated on the GPU: counts per status, log2 histogram of transients, the largest transient of
every chunk with the highest number that attains it, the list of unresolved numbers, and the exact
(status, transient) of every SAMPLE-th number (for CPU checks). For edge and cap the second number
is the step at which the start was given up.

usage: python ant_exit_fast.py n col [nchunks] [stop_after_chunk]      (defaults: 1024 chunks, all)
env:   SAMPLE_EVERY (default 1000003), OUT_TAG, CRASH_AFTER_CHUNKS (tests of the resume)
Writes ckpt_exit_*.npz (atomic, after every chunk), exit_*.json, sample_*.npy, chunkmax_*.npy and
one line per chunk to chunks_*.jsonl. Running the same command again resumes from the checkpoint.
A file named STOP in the working folder ends the program between two launches (about 0.03 s each).
"""
import sys, os, time, json
import numpy as np
import cupy as cp

SRC = r'''
typedef unsigned long long u64;
typedef unsigned int u32;
#define P 104
#define O 256                       // the board is 512 x 512, the ant starts at (O, O)
#define LIM (O - 2)                 // a start is given up when |x| or |y| reaches this
#define TILES 4096                  // 64 x 64 tiles of 8 x 8 cells
#define MIN(a, b) ((a) < (b) ? (a) : (b))
#define MAX(a, b) ((a) > (b) ? (a) : (b))

// Index of the tile with cell (X, Y). Neighbouring tiles are close in memory: 2 x 2 tiles share 32
// bytes. The index wraps around, so a start that crosses the edge before it is given up (at most 52
// cells beyond) stays inside its own board.
__device__ __forceinline__ u32 tile(int X, int Y) {
    u32 a = (X >> 3) & 63, b = (Y >> 3) & 63;
    return (b >> 2) << 8 | (a >> 2) << 4 | (b & 2) << 2 | (a & 2) << 1 | (b & 1) << 1 | (a & 1);
}

// One step: read the cell (1 = black), flip it, turn (white: right, black: left), move.
// Horizontal and vertical moves alternate, so one bit h holds the heading: after a horizontal move
// 1 = west, after a vertical move 1 = north. Q is the coordinate that changes, W = 1 for X, 0 for Y.
#define STEP(Q, qlo, qhi, W)                                                                 \
    {   u32 b = (X & 7) | (Y & 7) << 3, c = (u32)(T >> b) & 1u;                              \
        T ^= 1ull << b;                                                                      \
        r = r << 1 | c;                                                                      \
        h ^= c ^ W;                                                                          \
        Q += 1 - 2 * h;                                                                      \
        qlo = MIN(qlo, Q); qhi = MAX(qhi, Q);                                                \
        if (((Q + h) & 7) == 0) { g[at] = T; at = tile(X, Y); T = g[at]; } }  /* next tile */

extern "C" __global__ void ant(
    const int n, const int col, const long long lo, const long long total, const int cap,
    const int periods, const long long sampleEvery,          // numbers lo <= cfg < total
    u64* counter, u64* grid, long long* cur, int* st,
    u64* agg,                             // [0..3]=status counts, [4..35] log2 hist, [36]=max packed (transient, cfg - lo)
    long long* unres, const int unresCap,
    int* sample, const int nthreads)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= nthreads) return;
    u64* g = grid + (size_t)tid * TILES;
    long long cfg = cur[tid];
    #define S(i) st[(size_t)(i) * nthreads + tid]
    int X = S(0), Y = S(1), h = S(2), t = S(3), s = S(4);
    int minx = S(5), maxx = S(6), miny = S(7), maxy = S(8);          // square, start and all positions so far
    int bminx = S(9), bmaxx = S(10), bminy = S(11), bmaxy = S(12);   // the rectangle B
    u32 r0 = S(13), r1 = S(14), r2 = S(15), r3 = S(16);              // the last 104 readings, oldest part first
    u32 at = 0; u64 T = 0;                                           // tile under the ant: index and contents
    if (cfg >= 0) { at = tile(X, Y); T = g[at]; }
    for (int p = 0; p < periods; p++) {
        if (cfg < 0) {                                               // take the next number
            if (cfg == -2) break;
            u64 k = atomicAdd(counter, 1ull);
            if ((long long)k >= total) { cfg = -2; break; }
            cfg = (long long)k;
            for (int i = 0; i < n * n; i++)
                if ((cfg >> i) & 1) {
                    int cx = O + (i % n) - col, cy = O + n - (i / n);
                    g[tile(cx, cy)] |= 1ull << ((cx & 7) | (cy & 7) << 3);
                }
            X = O; Y = O; h = 1; t = 0; s = 0;
            minx = O - col; maxx = O + n - 1 - col; miny = O; maxy = O + n;
            bminx = minx; bmaxx = maxx; bminy = miny; bmaxy = maxy;
            r0 = r1 = r2 = r3 = 0;
            at = tile(X, Y); T = g[at];
        }
        // 104 steps, in 4 parts of 26
        int xr = X, yr = Y, hr = h;                                  // pose 104 steps before the next look
        int lox = X, hix = X, loy = Y, hiy = Y;                      // extent of these 104 steps
        for (int part = 0; part < 4; part++) {
            u32 r = 0;
            for (int j = 0; j < 13; j++) { STEP(X, lox, hix, 1) STEP(Y, loy, hiy, 0) }
            t += 26;
            minx = MIN(minx, lox); maxx = MAX(maxx, hix); miny = MIN(miny, loy); maxy = MAX(maxy, hiy);
            u32 diff = r ^ r0;                                       // bit i belongs to step t - i
            r0 = r1; r1 = r2; r2 = r3; r3 = r;
            if (t > P ? diff != 0 : t == P) {
                s = t > P ? t - (__ffs(diff) - 1) : P;
                bminx = minx; bmaxx = maxx; bminy = miny; bmaxy = maxy;
            }
        }
        int done = 0, w = 0;                                         // 1 = reaches the highway, 2 = edge, 3 = cap
        if (minx <= O - LIM || maxx >= O + LIM || miny <= O - LIM || maxy >= O + LIM) done = 2;
        else if (t > cap) done = 3;
        else {
            int dx = X - xr, dy = Y - yr;
            if (t > 2 * P && t - s >= P && h == hr && (dx == 2 || dx == -2) && (dy == 2 || dy == -2)) {
                int cx = MAX(MAX(bminx - X, X - bmaxx), 0), cy = MAX(MAX(bminy - Y, Y - bmaxy), 0);
                w = MAX(hix - lox, hiy - loy);                       // measured, as in ant_exit.py
                if (MAX(cx, cy) > 2 * w + 2) done = 1;
            }
            if (!done && t == cap) done = 3;
        }
        if (done) {
            int tr = done == 1 ? s - (P - 1) : t;
            atomicAdd(&agg[done], 1ull);
            if (done == 1) {
                atomicAdd(&agg[4 + 31 - __clz(tr)], 1ull);
                atomicMax(&agg[36], (u64)(u32)tr << 32 | (u64)(cfg - lo));
                atomicAdd(&agg[64 + MIN(w, 63)], 1ull);
            } else {
                u64 j = atomicAdd(&agg[37], 1ull);
                if ((long long)j < unresCap) unres[j] = cfg;
            }
            if (cfg % sampleEvery == 0) {
                long long i = cfg / sampleEvery;
                sample[2 * i] = done; sample[2 * i + 1] = tr;
            }
            // clear every tile that was touched: all of them meet the rectangle minx..maxx, miny..maxy
            int na = MIN((maxx >> 3) - (minx >> 3), 63), nb = MIN((maxy >> 3) - (miny >> 3), 63);
            for (int b = 0; b <= nb; b++)
                for (int a = 0; a <= na; a++) g[tile(minx + 8 * a, miny + 8 * b)] = 0;
            cfg = -1;
        }
    }
    if (cfg >= 0) g[at] = T;
    cur[tid] = cfg;
    S(0) = X; S(1) = Y; S(2) = h; S(3) = t; S(4) = s;
    S(5) = minx; S(6) = maxx; S(7) = miny; S(8) = maxy;
    S(9) = bminx; S(10) = bmaxx; S(11) = bminy; S(12) = bmaxy;
    S(13) = r0; S(14) = r1; S(15) = r2; S(16) = r3;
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


def run(n, col, nthreads=24576, cap=2_000_000, periods=1024, sample_every=1_000_003, log=print, nchunks=1024,
        stop_after=None, ckpt=None, chunklog=None, crash_after_chunks=0):
    total = 1 << (n * n)
    assert 1 <= n <= 7 and 0 <= col < n and nchunks <= total
    bounds = [total * i // nchunks for i in range(nchunks + 1)]
    assert max(b - a for a, b in zip(bounds, bounds[1:])) <= 1 << 32, "cfg - lo must fit in 32 bits"
    end = nchunks if stop_after is None else stop_after
    kern = cp.RawKernel(SRC, 'ant')
    grid = cp.zeros(nthreads * 4096, cp.uint64)
    cur = cp.full(nthreads, -1, cp.int64)
    st = cp.zeros(nthreads * 17, cp.int32)
    agg = cp.zeros(128, cp.uint64)
    unres = cp.full(UCAP, -1, cp.int64)
    sample = cp.full(2 * ((total - 1) // sample_every + 1), -1, cp.int32)
    counter = cp.zeros(1, cp.uint64)
    bs = 128
    nb = (nthreads + bs - 1) // bs
    params = [n, col, nthreads, cap, periods * 104, sample_every, nchunks]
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
    t0 = time.time(); last = t0
    for ci in range(first_chunk, end):
        lo, hi = bounds[ci], bounds[ci + 1]
        counter[...] = lo
        cur[...] = -1
        agg[36] = 0
        while True:
            kern((nb,), (bs,), (np.int32(n), np.int32(col), np.int64(lo), np.int64(hi), np.int32(cap), np.int32(periods),
                                 np.int64(sample_every), counter, grid, cur, st, agg, unres, np.int32(UCAP),
                                 sample, np.int32(nthreads)))
            c = int(counter.get()[0])  # waits for the kernel
            if os.path.exists("STOP"):  # asked to stop: end here, between two launches; this chunk is redone later
                log("  stopped on request"); sys.exit(4)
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
