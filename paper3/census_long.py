"""paper3 copy of ant_sparse.py (unchanged kernel) that also lists every rank with transient >= LONG_MIN.\nOriginal docstring:\nExhaustive GPU check of all configurations with exactly k black cells inside the m x m box
centred on the ant (m odd, ant facing up). Same highway certificate as ant_cpu.py.

Configurations are indexed by the combinatorial number system (colex rank) over the m*m cells,
cell p -> (p % m - m//2, p // m - m//2). Results are aggregated on the GPU:
  counts per status, log2 histogram of transients, max transient (+ its rank),
  list of unresolved ranks, and exact (status, transient) for every SAMPLE-th rank (for CPU checks).

usage: python ant_sparse.py m k [nthreads]
"""
import sys, time, json, math
import numpy as np
import cupy as cp

SRC = r'''
#define P 104
#define G 512
#define O 256
#define WPR (G/32)
#define WORDS (G*WPR)
#define KMAX 8
extern "C" __global__ void ant(
    const int m, const int K, const long long total, const int cap, const int stepsPerLaunch,
    const int clear2, const long long sampleEvery,
    const unsigned long long* binom,      // binom[p*(KMAX+1)+i] = C(p,i), p < m*m+1
    unsigned long long* counter, unsigned int* grid,
    long long* cur, int* st, int* ring, unsigned char* hdir, unsigned int* rbits,
    unsigned long long* agg,              // [0..3]=status counts, [4..35] log2 hist, [36]=max packed
    long long* unres, int unresCap,
    int* sample, int nthreads,
    long long* longr, int* longt, const int longCap, const int longMin)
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
    const int h = m / 2;
    const int N = m * m;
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
            unsigned long long r = c;
            int p = N - 1;
            for (int i = K; i >= 1; i--) {
                while (binom[p * (KMAX + 1) + i] > r) p--;
                r -= binom[p * (KMAX + 1) + i];
                int cx = O + (p % m) - h, cy = O + (p / m) - h;
                g[cy * WPR + (cx >> 5)] |= 1u << (cx & 31);
                p--;
            }
            x = 0; y = 0; d = 0; t = 0; s = 0;
            minx = -h; maxx = h; miny = -h; maxy = h;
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
                unsigned long long packed = ((unsigned long long)(unsigned int)tr << 32) | (unsigned long long)(cfg & 0xffffffffLL);
                atomicMax(&agg[36], packed);
                atomicAdd(&agg[64 + (lastSpread < 63 ? lastSpread : 63)], 1ULL);
                if (tr >= longMin) {
                    unsigned long long jl = atomicAdd(&agg[38], 1ULL);
                    if ((long long)jl < longCap) { longr[jl] = cfg; longt[jl] = tr; }
                }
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

KMAX = 8
CLEAR = 2 * 9 + 2


def binom_table(N):
    tab = np.zeros((N + 1, KMAX + 1), np.uint64)
    for p in range(N + 1):
        for i in range(KMAX + 1):
            tab[p, i] = math.comb(p, i)
    return tab


def unrank(r, k, N):
    """colex unrank -> sorted list of cell indices (same as the kernel)."""
    cells = []
    p = N - 1
    for i in range(k, 0, -1):
        while math.comb(p, i) > r:
            p -= 1
        r -= math.comb(p, i)
        cells.append(p)
        p -= 1
    return cells


def run(m, k, nthreads=65536, cap=2_000_000, spl=20000, sample_every=None, log=print, nchunks=1, ckpt=None, crash_after_chunks=0,
        long_min=131072, long_cap=200000, progress=None):
    N = m * m
    total = math.comb(N, k)
    assert total < 2**32
    if sample_every is None:
        sample_every = max(1, total // 50000)
    kern = cp.RawKernel(SRC, 'ant')
    binom = cp.asarray(binom_table(N).ravel())
    grid = cp.zeros(nthreads * 512 * 16, cp.uint32)
    cur = cp.full(nthreads, -1, cp.int64)
    st = cp.zeros(nthreads * 13, cp.int32)
    ring = cp.zeros(nthreads * 104, cp.int32)
    hdir = cp.zeros(nthreads * 104, cp.uint8)
    rbits = cp.zeros(nthreads * 4, cp.uint32)
    agg = cp.zeros(128, cp.uint64)
    UCAP = 1 << 20
    unres = cp.full(UCAP, -1, cp.int64)
    nsample = total // sample_every + 1
    sample = cp.full(2 * nsample, -1, cp.int32)
    counter = cp.zeros(1, cp.uint64)
    longr = cp.full(long_cap, -1, cp.int64); longt = cp.full(long_cap, -1, cp.int32)
    bs = 128
    nb = (nthreads + bs - 1) // bs
    # chunked execution: rank range split into nchunks; after each chunk all threads have drained
    # (cur < 0 everywhere), so (agg, unres, sample) is a complete summary of ranks < chunk end.
    bounds = [total * i // nchunks for i in range(nchunks + 1)]
    first_chunk = 0; elapsed0 = 0.0
    import os
    if ckpt and os.path.exists(ckpt):
        with np.load(ckpt) as zf:
            z = {kk: zf[kk].copy() for kk in zf.files}
        assert list(z["params"]) == [m, k, nthreads, cap, spl, sample_every, nchunks], "checkpoint params differ"
        agg = cp.asarray(z["agg"]); unres = cp.asarray(z["unres"]); sample = cp.asarray(z["sample"])
        longr = cp.asarray(z["longr"]); longt = cp.asarray(z["longt"])
        first_chunk = int(z["chunks_done"]); elapsed0 = float(z["elapsed"])
        log(f"  resumed from {ckpt}: {first_chunk}/{nchunks} chunks done")
    t0 = time.time(); last = t0; launches = 0
    for ci in range(first_chunk, nchunks):
        lo, hi = bounds[ci], bounds[ci + 1]
        counter[...] = lo
        cur[...] = -1
        while True:
            kern((nb,), (bs,), (np.int32(m), np.int32(k), np.int64(hi), np.int32(cap), np.int32(spl),
                                 np.int32(CLEAR), np.int64(sample_every), binom, counter, grid, cur, st, ring,
                                 hdir, rbits, agg, unres, np.int32(UCAP), sample, np.int32(nthreads),
                                 longr, longt, np.int32(long_cap), np.int32(long_min)))
            launches += 1
            if launches % 20 == 0:
                cp.cuda.Device().synchronize()
                c = int(counter.get()[0])
                if c >= hi and int((cur >= 0).sum()) == 0:
                    break
                if time.time() - last > 60:
                    el = elapsed0 + time.time() - t0
                    f = min(c, hi) / total
                    log(f"  m={m} k={k} {min(c,hi)}/{total} ({100*f:.2f}%) chunk {ci+1}/{nchunks} {el:.0f}s")
                    last = time.time()
        cp.cuda.Device().synchronize()
        if ckpt:
            tmp = ckpt + ".tmp.npz"
            np.savez(tmp, params=np.array([m, k, nthreads, cap, spl, sample_every, nchunks], np.int64),
                     agg=agg.get(), unres=unres.get(), sample=sample.get(), chunks_done=ci + 1,
                     longr=longr.get(), longt=longt.get(),
                     elapsed=elapsed0 + time.time() - t0)
            os.replace(tmp, ckpt)
            if progress: progress(ci + 1, nchunks, int(agg.get()[38]))
        if crash_after_chunks and ci + 1 - first_chunk >= crash_after_chunks:
            os._exit(3)
    cp.cuda.Device().synchronize()
    a = agg.get()
    nun = int(a[37])
    packed = int(a[36])
    out = {
        "m": m, "k": k, "total": total, "seconds": elapsed0 + time.time() - t0, "nchunks": nchunks,
        "certified": int(a[1]), "edge": int(a[2]), "cap": int(a[3]),
        "max_transient": packed >> 32, "argmax_rank": packed & 0xffffffff,
        "argmax_cells": unrank(packed & 0xffffffff, k, N),
        "log2_hist": {int(b): int(a[4 + b]) for b in range(32) if a[4 + b]},
        "unresolved_ranks": [int(v) for v in unres.get()[:min(nun, UCAP)]],
        "sample_every": sample_every,
        "spread_hist": {int(b): int(a[64 + b]) for b in range(64) if a[64 + b]},
        "long_min": long_min, "n_long": int(a[38]),
    }
    nl = min(int(a[38]), long_cap)
    out["_long"] = (longr.get()[:nl], longt.get()[:nl])
    return out, sample.get().reshape(-1, 2)


if __name__ == "__main__":
    import os
    m = int(sys.argv[1]); k = int(sys.argv[2]); outdir = sys.argv[3]
    nchunks = int(os.environ.get("NCHUNKS", "64")); lmin = int(os.environ.get("LONG_MIN", "131072"))
    tag = f"m{m}_k{k}_L{lmin}"
    ck = os.path.join(outdir, f"ckpt_long_{tag}.npz")
    plog = open(os.path.join(outdir, f"census_long_{tag}.progress"), "a")
    def progress(c, n, nl): plog.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} chunk {c}/{n} long {nl}\n"); plog.flush()
    out, sample = run(m, k, int(os.environ.get("NTHREADS", "65536")), log=lambda s: print(s, flush=True), nchunks=nchunks, ckpt=ck,
                      crash_after_chunks=int(os.environ.get("CRASH_AFTER_CHUNKS", "0")), long_min=lmin, progress=progress)
    lr, lt = out.pop("_long")
    np.savez(os.path.join(outdir, f"census_long_{tag}_ranks.npz"), rank=lr, T=lt)
    json.dump(out, open(os.path.join(outdir, f"census_long_{tag}.json.tmp"), "w"))
    os.replace(os.path.join(outdir, f"census_long_{tag}.json.tmp"), os.path.join(outdir, f"census_long_{tag}.json"))
    print(json.dumps({kk: v for kk, v in out.items() if kk != "unresolved_ranks"}), flush=True)
