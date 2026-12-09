"""GPU port of period_search.py (same rules, same leaf criterion).
Prefixes of length k are enumerated on the CPU (period_search.prefixes); each GPU thread takes a
prefix from an atomic counter and runs the DFS of its subtree. Launches are capped by a per-thread
work budget (Windows watchdog); an unfinished subtree's DFS state (depth, word, choice stack) is
saved in the thread's slot and resumed in the next launch.
Differences from the CPU code that matter for review:
  * same-cell alternation is checked by scanning back for the latest earlier visit of the cell
    (instead of a last-turn grid); equivalent by definition;
  * heading q_i = H_i mod 4 (start heading N, each R/L changes both by +-1).
"""
import sys, time, json, os
import numpy as np
import cupy as cp
from period_search import prefixes

SRC = r'''
__device__ long long egcd(long long a, long long b, long long* r, long long* s) {
    long long r0=1, r1=0, s0=0, s1=1;
    while (b != 0) { long long q = a / b, t;
        t = a - q*b; a = b; b = t;
        t = r0 - q*r1; r0 = r1; r1 = t;
        t = s0 - q*s1; s0 = s1; s1 = t; }
    if (a < 0) { a = -a; r0 = -r0; s0 = -s0; }
    *r = r0; *s = s0; return a;
}
__device__ bool criterion(const signed char* w, const int* xs, const int* ys, int n, int dx, int dy) {
    long long keys[MAXN];
    long long r, s;
    long long adx = dx < 0 ? -dx : dx, ady = dy < 0 ? -dy : dy;
    long long g = egcd(adx, ady, &r, &s);
    long long ap = dx / g, bp = dy / g;
    egcd(ap, bp, &r, &s);
    for (int i = 0; i < n; i++) {
        long long k1 = bp * xs[i] - ap * ys[i];
        long long t = r * xs[i] + s * ys[i];
        long long m = ((t % g) + g) % g;
        long long a = (t - m) / g;
        long long cls = (k1 + 100000) * g + m;
        keys[i] = (cls << 28) | ((65536 - a) << 8) | i;
    }
    for (int i = 1; i < n; i++) { long long v = keys[i]; int j = i - 1;
        while (j >= 0 && keys[j] > v) { keys[j+1] = keys[j]; j--; } keys[j+1] = v; }
    long long pc = -1; int pw = 0;
    for (int j = 0; j < n; j++) {
        long long cls = keys[j] >> 28; int i = (int)(keys[j] & 255);
        if (cls != pc) { if (w[i] != 1) return false; pc = cls; }
        else if (w[i] == pw) return false;
        pw = w[i];
    }
    return true;
}
extern "C" __global__ void dfs(const signed char* pre, long long m, int k, int n, int gmin,
        int* slot_item, signed char* slot_w, signed char* slot_ch, int* slot_r,
        unsigned long long* next, unsigned long long* cnt, signed char* hitw, int hitcap,
        long long budget)
{
    const int DX[4] = {0, 1, 0, -1}, DY[4] = {1, 0, -1, 0};
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    signed char w[MAXN]; signed char ch[MAXN + 1];
    int px[MAXN + 1], py[MAXN + 1], H[MAXN + 1];
    unsigned long long nodes = 0, leaves = 0, g0 = 0, acc = 0;
    long long work = 0;
    long long item = slot_item[tid];
    int r = 0;
    if (item >= 0) {
        r = slot_r[tid];
        for (int i = 0; i < n; i++) w[i] = slot_w[(long long)tid * MAXN + i];
        for (int i = 0; i <= n; i++) ch[i] = slot_ch[(long long)tid * (MAXN + 1) + i];
    }
    while (true) {
        if (item < 0) {
            unsigned long long it = atomicAdd(next, 1ULL);
            if (it >= (unsigned long long)m) { item = -1; break; }
            item = (long long)it;
            for (int i = 0; i < k; i++) w[i] = pre[item * k + i];
            r = k; ch[k] = 0;
        }
        px[0] = 0; py[0] = 0; H[0] = 0;
        for (int i = 0; i < r; i++) {
            H[i + 1] = H[i] + w[i]; int q = H[i + 1] & 3;
            px[i + 1] = px[i] + DX[q]; py[i + 1] = py[i] + DY[q];
        }
        bool finished = false;
        while (work < budget) {
            work++;
            if (r == n) {
                int g = H[n];
                if ((g & 3) == 0 && g >= gmin && (px[n] != 0 || py[n] != 0)) {
                    leaves++; if (g == 0) g0++;
                    if (criterion(w, px, py, n, px[n], py[n])) {
                        acc++;
                        unsigned long long h = atomicAdd(&cnt[4], 1ULL);
                        if (h < (unsigned long long)hitcap)
                            for (int i = 0; i < n; i++) hitw[h * MAXN + i] = w[i];
                    }
                }
                r--; continue;
            }
            int c = ch[r];
            if (c >= 2) { if (r == k) { finished = true; break; } r--; continue; }
            ch[r] = c + 1;
            int t = (c == 0) ? 1 : -1;
            int h = H[r] + t;
            if (h < 0 || h + (n - r - 1) < gmin) continue;
            bool bad = false;
            for (int j = r - 1; j >= 0; j--)
                if (px[j] == px[r] && py[j] == py[r]) { bad = (w[j] == t); break; }
            if (bad) continue;
            w[r] = (signed char)t; H[r + 1] = h; int q = h & 3;
            px[r + 1] = px[r] + DX[q]; py[r + 1] = py[r] + DY[q];
            nodes++; r++; ch[r] = 0;
        }
        if (!finished) break;
        item = -1;
    }
    slot_item[tid] = (int)item;
    if (item >= 0) {
        slot_r[tid] = r;
        for (int i = 0; i < n; i++) slot_w[(long long)tid * MAXN + i] = w[i];
        for (int i = 0; i <= n; i++) slot_ch[(long long)tid * (MAXN + 1) + i] = ch[i];
    }
    atomicAdd(&cnt[0], nodes); atomicAdd(&cnt[1], leaves);
    atomicAdd(&cnt[2], g0); atomicAdd(&cnt[3], acc);
}
'''
_kc = {}
def get_kernel(maxn):
    if maxn not in _kc:
        _kc[maxn] = cp.RawKernel(("#define MAXN %d" % maxn) + chr(10) + SRC, 'dfs', options=('-std=c++11',))
    return _kc[maxn]



def run_prefixes(pre, k, n, gmin, nthreads=65536, budget=4000, block=128, verbose=False,
                 ckpt=None, ckpt_every=300.0):
    """ckpt: path of a checkpoint (.npz). State is saved at kernel boundaries every ckpt_every
    seconds (atomic replace) and resumed if a checkpoint with the same parameters exists.
    Env CRASH_AFTER_LAUNCHES=N kills the process abruptly after N launches (resume test)."""
    m = pre.shape[0]
    MAXN = max(64, (n + 7) // 8 * 8)
    kern = get_kernel(MAXN)
    d_pre = cp.asarray(pre.astype(np.int8))
    hitcap = 64
    meta = np.array([n, k, gmin, m, nthreads, MAXN, hitcap], np.int64)
    launches = 0; elapsed0 = 0.0
    if ckpt and os.path.exists(ckpt):
        with np.load(ckpt) as zf:
            z = {key: zf[key].copy() for key in zf.files}
        assert np.array_equal(z["meta"], meta), "checkpoint parameters differ"
        slot_item = cp.asarray(z["slot_item"]); slot_w = cp.asarray(z["slot_w"])
        slot_ch = cp.asarray(z["slot_ch"]); slot_r = cp.asarray(z["slot_r"])
        nxt = cp.asarray(z["nxt"]); cnt = cp.asarray(z["cnt"]); hitw = cp.asarray(z["hitw"])
        launches = int(z["launches"]); elapsed0 = float(z["elapsed"])
        print(f"  resumed from {ckpt}: launch {launches}, taken {int(z['nxt'][0])}/{m}", flush=True)
    else:
        slot_item = cp.full(nthreads, -1, cp.int32)
        slot_w = cp.zeros(nthreads * MAXN, cp.int8)
        slot_ch = cp.zeros(nthreads * (MAXN + 1), cp.int8)
        slot_r = cp.zeros(nthreads, cp.int32)
        nxt = cp.zeros(1, cp.uint64)
        cnt = cp.zeros(5, cp.uint64)
        hitw = cp.zeros(hitcap * MAXN, cp.int8)
    crash = int(os.environ.get("CRASH_AFTER_LAUNCHES", "0"))
    grid = nthreads // block
    t0 = time.time(); last_save = t0
    def save():
        tmp = ckpt + ".tmp.npz"
        np.savez(tmp, meta=meta, slot_item=slot_item.get(), slot_w=slot_w.get(), slot_ch=slot_ch.get(),
                 slot_r=slot_r.get(), nxt=nxt.get(), cnt=cnt.get(), hitw=hitw.get(),
                 launches=launches, elapsed=elapsed0 + time.time() - t0)
        os.replace(tmp, ckpt)
    while True:
        kern((grid,), (block,), (d_pre, np.int64(m), np.int32(k), np.int32(n), np.int32(gmin),
                                 slot_item, slot_w, slot_ch, slot_r, nxt, cnt, hitw,
                                 np.int32(hitcap), np.int64(budget)))
        cp.cuda.Device().synchronize()
        launches += 1
        if crash and launches >= crash:
            os._exit(3)
        if int(nxt[0]) >= m and int((slot_item >= 0).sum()) == 0:
            break
        if ckpt and time.time() - last_save > ckpt_every:
            save(); last_save = time.time()
        if verbose and launches % 200 == 0:
            print(f"  launch {launches}: taken {min(int(nxt[0]), m)}/{m}, active "
                  f"{int((slot_item >= 0).sum())}, {elapsed0 + time.time()-t0:.0f}s", flush=True)
    c = cnt.get()
    nh = int(c[4])
    hw = hitw.get().reshape(hitcap, MAXN)[:min(nh, hitcap), :n]
    return c, hw, launches, elapsed0 + time.time() - t0


def run_period(n, gmin=0, k=None, nthreads=65536, budget=4000, verbose=False, ckpt=None, ckpt_every=300.0):
    if k is None:
        k = max(1, min(n - 1, 20))
    t0 = time.time()
    cnt0 = np.zeros(4, np.int64)
    out = np.zeros((1 << 21, k), np.int64)
    m = prefixes(k, n, gmin, out, cnt0)
    assert m < out.shape[0]
    pre = out[:m]
    c, hw, launches, gsec = run_prefixes(pre, k, n, gmin, nthreads, budget, verbose=verbose,
                                         ckpt=ckpt, ckpt_every=ckpt_every)
    res = dict(period=n, gmin=gmin, prefix_len=k, prefixes=int(m), nodes=int(cnt0[0] + c[0]),
               leaves=int(c[1]), leaves_g0=int(c[2]), leaves_gpos=int(c[1] - c[2]),
               accepted=int(c[3]), launches=launches, seconds=round(time.time() - t0, 1), gpu_seconds_total=round(gsec, 1),
               accepted_words=["".join('R' if v == 1 else 'L' for v in a) for a in hw[:10]],
               engine="gpu")
    return res


if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    gmin = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    outf = os.environ.get("PERIOD_OUT", "period_results_gpu.jsonl")
    every = float(os.environ.get("CKPT_EVERY", "300"))
    done = set()
    if os.path.exists(outf):
        for l in open(outf):
            r = json.loads(l)
            if r["gmin"] == gmin: done.add(r["period"])
    for n in range(lo, hi + 1, 2):
        if n in done:
            print(f"period {n} already done, skipping", flush=True); continue
        ck = f"ckpt_period_n{n}_g{gmin}.npz"
        res = run_period(n, gmin, verbose=True, ckpt=ck, ckpt_every=every)
        print(json.dumps(res), flush=True)
        with open(outf, "a") as f:
            f.write(json.dumps(res) + chr(10))
        if os.path.exists(ck): os.remove(ck)
