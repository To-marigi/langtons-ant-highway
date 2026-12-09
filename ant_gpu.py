"""Exhaustive GPU verification: every initial configuration inside the n x n box centred on
the ant (ant facing up) reaches the period-104 highway, certified by the same sufficient
condition as ant_cpu.py.

Output arrays (per configuration index cfg in [0, 2^(n*n))):
  status : 1 = certified highway, 2 = hit grid edge (unresolved), 3 = step cap (unresolved)
           bits 4-5 = drift quadrant (sx<0)|(sy<0)<<1
  trans  : s - 103 (start of the periodic trace) for certified; steps done otherwise
"""
import sys, time, json
import numpy as np
import cupy as cp

SRC = r'''
#define P 104
#define G 512
#define O 256
#define WPR (G/32)
#define WORDS (G*WPR)
extern "C" __global__ void ant(
    const int n, const long long total, const int cap, const int stepsPerLaunch, const int clear2,
    unsigned long long* counter, unsigned int* grid,
    long long* cur, int* st, int* ring, unsigned char* hdir, unsigned int* rbits,
    unsigned char* status, int* trans, int nthreads)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= nthreads) return;
    unsigned int* g = grid + (size_t)tid * WORDS;
    int* S = st + tid * 12;            // x y d t s minx maxx miny maxy bminx bmaxx bminy (bmaxy in S[12]? -> use 13)
    int* R = ring + (size_t)tid * P;
    unsigned char* HD = hdir + (size_t)tid * P;
    unsigned int* RB = rbits + tid * 4;
    long long cfg = cur[tid];
    const int DX[4] = {0, 1, 0, -1};
    const int DY[4] = {-1, 0, 1, 0};
    const int h = n / 2;
    int x = S[0], y = S[1], d = S[2], t = S[3], s = S[4];
    int minx = S[5], maxx = S[6], miny = S[7], maxy = S[8];
    int bminx = S[9], bmaxx = S[10], bminy = S[11];
    int bmaxy = st[nthreads * 12 + tid];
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
                    int cx = O + (i % n) - h, cy = O + (i / n) - h;
                    g[cy * WPR + (cx >> 5)] |= 1u << (cx & 31);
                }
            x = 0; y = 0; d = 0; t = 0; s = 0;
            minx = -h; maxx = n - 1 - h; miny = -h; maxy = n - 1 - h;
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
                    if ((cx > cy ? cx : cy) > 2 * spread + 2) {
                        done = 1 | (((ddx < 0) | ((ddy < 0) << 1)) << 4);
                        break;
                    }
                }
            }
            R[k] = (x + 32768) | ((y + 32768) << 16);
            HD[k] = (unsigned char)d;
            if (t >= cap) { done = 3; break; }
        }
        budget -= (it + 1);
        if (done) {
            status[cfg] = (unsigned char)done;
            trans[cfg] = ((done & 15) == 1) ? (s - (P - 1)) : t;
            // clear visited bbox (bounds clamp)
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
    S[9] = bminx; S[10] = bmaxx; S[11] = bminy; st[nthreads * 12 + tid] = bmaxy;
    RB[0] = rb0; RB[1] = rb1; RB[2] = rb2; RB[3] = rb3;
}
'''

W = 9
CLEAR = 2 * W + 2


def run(n, nthreads=65536, cap=2_000_000, spl=20000, total=None, log=print):
    kern = cp.RawKernel(SRC, 'ant')
    total = total if total is not None else 1 << (n * n)
    WORDS = 512 * 16
    grid = cp.zeros(nthreads * WORDS, cp.uint32)
    cur = cp.full(nthreads, -1, cp.int64)
    st = cp.zeros(nthreads * 13, cp.int32)
    ring = cp.zeros(nthreads * 104, cp.int32)
    hdir = cp.zeros(nthreads * 104, cp.uint8)
    rbits = cp.zeros(nthreads * 4, cp.uint32)
    status = cp.zeros(total, cp.uint8)
    trans = cp.zeros(total, cp.int32)
    counter = cp.zeros(1, cp.uint64)
    bs = 128
    nb = (nthreads + bs - 1) // bs
    t0 = time.time(); last = t0; launches = 0
    while True:
        kern((nb,), (bs,), (np.int32(n), np.int64(total), np.int32(cap), np.int32(spl), np.int32(CLEAR),
                             counter, grid, cur, st, ring, hdir, rbits, status, trans, np.int32(nthreads)))
        launches += 1
        if launches % 20 == 0:
            cp.cuda.Device().synchronize()
            c = int(counter.get()[0])
            if c >= total and int((cur >= 0).sum()) == 0:
                break
            if time.time() - last > 30:
                log(f"  n={n} fetched {min(c,total)}/{total}  {time.time()-t0:.0f}s")
                last = time.time()
    cp.cuda.Device().synchronize()
    return status.get(), trans.get(), time.time() - t0


if __name__ == "__main__":
    n = int(sys.argv[1])
    nthreads = int(sys.argv[2]) if len(sys.argv) > 2 else 65536
    status, trans, dt = run(n, nthreads)
    np.save(f"status_n{n}.npy", status); np.save(f"trans_n{n}.npy", trans)
    base = status & 15
    cert = base == 1
    out = {
        "n": n, "total": int(status.size), "seconds": dt,
        "certified": int(cert.sum()), "edge": int((base == 2).sum()), "cap": int((base == 3).sum()),
        "unset": int((base == 0).sum()),
        "max_transient": int(trans[cert].max()), "argmax_cfg": int(np.argmax(np.where(cert, trans, -1))),
        "mean_transient": float(trans[cert].mean()),
        "drift_quadrants": np.bincount(status[cert] >> 4, minlength=4).tolist(),
    }
    print(json.dumps(out))
    json.dump(out, open(f"summary_n{n}.json", "w"))
