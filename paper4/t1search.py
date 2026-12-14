"""paper4（PREREG_T1search.md）：累積の上限 T1（空白 ≤ N₀ + c·K）のストレステスト（路線1'）。
残差 r = 空白 − 4K。K は空白の終わりまでに（ランの長さによらず）初めて読んだ初期の黒の総数。
定義は finek_run.py / fragsearch.py と同じ。リポジトリの根から実行する。
  python paper4/t1search.py ref                 -> 素朴な Python との突き合わせ（20 配置）
  python paper4/t1search.py q0                  -> §2.2 Q0 の全数（finek の断片ヒストグラムとも照合）
  python paper4/t1search.py fam                 -> §2.1 F1〜F4b
  python paper4/t1search.py pop Q1|Q2           -> §2.3 / §2.4
  python paper4/t1search.py rate                -> §2.5 の単価と K_n
  python paper4/t1search.py anneal n [stopafter]
  python paper4/t1search.py judge
"""
import sys, os, time, json, glob
import numpy as np
from numba import njit, prange

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3")); sys.path.insert(0, os.path.join(ROOT, "paper4"))
from fate_confirm import tables  # noqa: E402
from avoid_bigA import LCAP, TMAX, G, NTH, ABIN, NAB, abin  # noqa: E402
from budget_run import POP, boards  # noqa: E402
import fragsearch as FS  # noqa: E402

L22 = 22; HB = 4096; NS = 4; NO = 14; NEG = -1_000_000_000
CR = int(os.environ.get("T1_CR", "4"))         # 残差の係数：4 は路線1'（PREREG_T1search.md）、5 は路線1''（PREREG_T1c5.md）
OUT = os.environ.get("T1_OUT", os.path.join(ROOT, "paper4", "out_t1search" if CR == 4 else f"out_t1c{CR}"))
CKPT = float(os.environ.get("T1_CKPT", "300"))
os.makedirs(OUT, exist_ok=True)


@njit(cache=True)
def sim(g, v, legal, tmax, hs, rb, nb, out, cr):
    """out: 0 status, 1 A, 2 到来の数, 3 断片の和の不一致, 4 最大の r, 5 その空白, 6 その K, 7 その k, 8 その A,
    9 その到来の時刻, 10 K ≤ 25 の完了した空白の最長, 11 捕獲の時刻, 12 終了の時刻, 13 K の最終値。
    rb[bin] = その区切りでの r の最大（呼び出し側で初期化）、nb[bin] = 空白の本数。"""
    o = G // 2
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0; cd = 0; lastv = 8; A = 0; cur = 0
    minx = 0; maxx = 0; miny = 0; maxy = 0
    av = 0; kk = 0; seg = 0; segsum = 0; status = 0; na = 0; bad = 0; KK = 0
    br = NEG; bg = -1; bK = -1; bk = -1; bA = -1; bt = -1; g25 = -1; tcap = -1; tend = tmax
    for t in range(tmax):
        c = g[o + y, o + x]
        if v[o + y, o + x] == 0:
            v[o + y, o + x] = 1; A += 1
            if c == 1: KK += 1                    # 未訪問のマスの黒は初期の黒
            if cur < L22:
                av += 1; seg += 1
                if c == 1:
                    kk += 1
                    hs[1 if kk == 1 else 2, seg if seg < HB else HB] += 1
                    segsum += seg; seg = 0
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
                if cur == L22:
                    hs[0 if kk == 0 else 3, seg if seg < HB else HB] += 1
                    segsum += seg
                    if segsum != av: bad += 1
                    r = av - cr * KK
                    if r > br:
                        br = r; bg = av; bK = KK; bk = kk; bA = A; bt = t
                    if KK <= 25 and av > g25: g25 = av
                    ib = abin(A)
                    if r > rb[ib]: rb[ib] = r
                    nb[ib] += 1
                    na += 1; av = 0; kk = 0; seg = 0; segsum = 0
                if cur >= LCAP:
                    status = 1; tcap = t; tend = t; break
            else:
                lastv = t; cur = 0
        x += DX[d]; y += DY[d]
        if x < minx: minx = x
        if x > maxx: maxx = x
        if y < miny: miny = y
        if y > maxy: maxy = y
        if abs(x) > o - 200 or abs(y) > o - 200:
            status = -1; tend = t; break
    out[0] = status; out[1] = A; out[2] = na; out[3] = bad; out[4] = br; out[5] = bg; out[6] = bK; out[7] = bk
    out[8] = bA; out[9] = bt; out[10] = g25; out[11] = tcap; out[12] = tend; out[13] = KK
    for yy in range(miny, maxy + 1):
        for xx in range(minx, maxx + 1):
            g[o + yy, o + xx] = 0; v[o + yy, o + xx] = 0


@njit(cache=True)
def run_cells(cx, cy, lo, hi, legal, tmax, g, v, hs, rb, nb, out, cr):
    o = G // 2
    for q in range(lo, hi):
        if abs(cx[q]) < o and abs(cy[q]) < o: g[o + cy[q], o + cx[q]] = 1
    sim(g, v, legal, tmax, hs, rb, nb, out, cr)
    for q in range(lo, hi):
        if abs(cx[q]) < o and abs(cy[q]) < o: g[o + cy[q], o + cx[q]] = 0


@njit(cache=True)
def run_board(b, legal, tmax, g, v, hs, rb, nb, out, cr):
    o = G // 2; n = b.shape[0]; h0 = n // 2
    for i in range(n):
        for j in range(n):
            g[o + i - h0, o + j - h0] = b[i, j]
    sim(g, v, legal, tmax, hs, rb, nb, out, cr)
    for i in range(n):
        for j in range(n):
            g[o + i - h0, o + j - h0] = 0


@njit(parallel=True, cache=True)
def batch_cells(cx, cy, off, legal, tmax, hs, rb, nb, out, cr):
    N = off.size - 1
    for th in prange(NTH):
        g = np.zeros((G, G), np.uint8); v = np.zeros((G, G), np.uint8)
        for i in range(th, N, NTH):
            run_cells(cx, cy, off[i], off[i + 1], legal, tmax, g, v, hs[th], rb[th], nb[th], out[i], cr)


@njit(parallel=True, cache=True)
def batch_boards(B, legal, tmax, hs, rb, nb, out, cr):
    for th in prange(NTH):
        g = np.zeros((G, G), np.uint8); v = np.zeros((G, G), np.uint8)
        for i in range(th, B.shape[0], NTH):
            run_board(B[i], legal, tmax, g, v, hs[th], rb[th], nb[th], out[i], cr)


def _bufs(N):
    return (np.zeros((NTH, NS, HB + 1), np.int64), np.full((NTH, NAB), NEG, np.int64), np.zeros((NTH, NAB), np.int64),
            np.zeros((N, NO), np.int64))


def eval_cells(cells, legal, tmax=TMAX):
    off = np.zeros(len(cells) + 1, np.int64); off[1:] = np.cumsum([len(c) for c in cells])
    cat = np.concatenate([np.asarray(c, np.int64).reshape(-1, 2) for c in cells])
    hs, rb, nb, out = _bufs(len(cells))
    batch_cells(np.ascontiguousarray(cat[:, 0]), np.ascontiguousarray(cat[:, 1]), off, legal, tmax, hs, rb, nb, out, CR)
    return hs.sum(0), rb.max(0), nb.sum(0), out


def eval_boards(B, legal, tmax=TMAX):
    hs, rb, nb, out = _bufs(B.shape[0])
    batch_boards(B, legal, tmax, hs, rb, nb, out, CR)
    return hs.sum(0), rb.max(0), nb.sum(0), out


def atomic_savez(path, **kw):
    tmp = path + ".tmp.npz"; np.savez_compressed(tmp, **kw); os.replace(tmp, path)


def log(name, s):
    with open(os.path.join(OUT, name), "a", encoding="utf-8") as f: f.write(s + "\n")
    print(s, flush=True)


# ---------------------------------------------------------------- 素朴な Python
def naive(cells, legal, tmax, cr=None):
    cr = CR if cr is None else cr
    col = {(int(x), int(y)): 1 for x, y in cells}
    x = y = d = 0; turns = []; lastv = 8; cur = 0; vis = set(); av = 0; kk = 0; KK = 0
    best = (NEG, -1, -1, -1, -1); g25 = -1; status = 0; na = 0
    for t in range(tmax):
        c = col.get((x, y), 0)
        if (x, y) not in vis:
            vis.add((x, y))
            if c == 1: KK += 1
            if cur < L22:
                av += 1
                if c == 1: kk += 1
        turns.append(1 if c == 0 else 0)
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4
        col[(x, y)] = 1 - c
        if t >= 9:
            w = 0
            for b in turns[-10:]: w = (w << 1) | b
            if legal[w]:
                cur = t - lastv
                if cur == L22:
                    r = av - cr * KK
                    if r > best[0]: best = (r, av, KK, kk, t)
                    if KK <= 25: g25 = max(g25, av)
                    na += 1; av = 0; kk = 0
                if cur >= LCAP: status = 1; break
            else:
                lastv = t; cur = 0
        x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
        if abs(x) > G // 2 - 200 or abs(y) > G // 2 - 200: status = -1; break
    return (status, na) + best + (g25, KK)


def ref():
    legal = tables()[0]; rng = np.random.default_rng(20261441)
    cells = [FS.board_cells(FS.q0_board(c)) for c in rng.integers(0, 1 << 25, 10)]
    cells += [FS.fam_cells("F1", 16, 1, 2, -1)[0], FS.fam_cells("F1", 32, 0, 1, 0)[0], FS.fam_cells("F2", 8, 1, -1, 0, 2)[0],
              FS.fam_cells("F2", 16, 0, 1, 2, 2)[0], FS.fam_cells("F3", 8, 0, 0, 0, 0)[0], FS.fam_cells("F3", 16, 4, -2, -1, 0)[0]]
    cells += [FS.board_cells(b) for b in (np.random.default_rng(20261442).random((4, 21, 21)) < 0.5).astype(np.uint8)]
    tm = 3_000_000
    hs, rb, nb, out = eval_cells(cells, legal, tm)
    for i, c in enumerate(cells):
        nv = naive(c, legal, tm)
        got = (int(out[i, 0]), int(out[i, 2]), int(out[i, 4]), int(out[i, 5]), int(out[i, 6]), int(out[i, 7]),
               int(out[i, 9]), int(out[i, 10]), int(out[i, 13]))
        assert got == nv, (i, got, nv)
    assert int(out[:, 3].sum()) == 0
    print("reference check: 20 configurations agree (status, arrivals, max r, its gap/K/k/time, longest gap with K<=25, final K)")
    print("max r:", out[:, 4].tolist())


# ---------------------------------------------------------------- §2.2 Q0
def q0():
    legal = tables()[0]
    for k in range(32):
        f = os.path.join(OUT, f"q0_{k}.npz")
        if os.path.exists(f): continue
        t0 = time.time(); c = np.arange(k * FS.CH0, (k + 1) * FS.CH0, dtype=np.int64)
        B = ((c[:, None] >> np.arange(25)[None, :]) & 1).astype(np.uint8).reshape(-1, 5, 5)
        hs, rb, nb, out = eval_boards(B, legal)
        atomic_savez(f, hs=hs, rb=rb, nb=nb, out=out)
        log("run.log", f"Q0 chunk {k}: {time.time() - t0:.0f}s edge {int((out[:, 0] == -1).sum())} tmax {int((out[:, 0] == 0).sum())} "
                       f"mismatch {int(out[:, 3].sum())} max r {int(out[:, 4].max())} max g25 {int(out[:, 10].max())}")
    zs = [np.load(os.path.join(OUT, f"q0_{k}.npz")) for k in range(32)]
    hs = sum(z["hs"] for z in zs)
    fz = [np.load(os.path.join(FS.FINEK, f"finek_Q0_{k}.npz")) for k in range(32)]
    same = np.array_equal(hs, sum(z["hs"] for z in fz))
    log("run.log", f"Q0 fragment histograms identical to finek: {same}")


# ---------------------------------------------------------------- §2.1 族
FAMS = ("F1", "F2", "F3", "F4a", "F4b") if CR == 4 else ("F1", "F2", "F3", "F4a", "F4b", "F5", "F6", "F7", "F8")


def _rot(c, k):
    x, y = c[:, 0], c[:, 1]
    for _ in range(k): x, y = -y, x
    return np.stack([x, y], 1)


def fam_list(fname, m):
    """PREREG_T1c5.md §2.2 の新しい族（F5〜F8）。F1〜F4b は fragsearch.py と同じ。"""
    U1 = FS.U1; i = np.arange(m)
    if fname == "F5":
        return [FS.fam_cells("F2", m, iu, a, b, s) for iu in range(4) for a, b in FS.OFFS for s in (5, 6, 7, 8)]
    if fname == "F6":
        return [(np.stack([a + i * q * U1[iu][0], b + i * q * U1[iu][1]], 1), (iu, a, b, q))
                for iu in range(4) for a, b in FS.OFFS for q in (2, 3, 4)]
    if fname == "F7":
        res = []
        seeds = FS.q0_seeds()[:20]
        for iu in range(4):
            for a, b in FS.OFFS:
                ln = FS.line(m, a, b, U1[iu]); tip = np.array([a + m * U1[iu][0], b + m * U1[iu][1]])
                for si, c in enumerate(seeds):
                    sd = FS.board_cells(FS.q0_board(c)) + tip
                    res.append((np.unique(np.concatenate([ln, sd]), axis=0), (iu, a, b, si)))
        return res
    if fname == "F8":
        res = []
        for s_ in (1, 2, 3, 4):
            base = np.concatenate([np.stack([0 * i, i], 1), np.stack([0 * i + s_ + 1, i], 1),
                                   np.stack([np.arange(1, s_ + 1), np.full(s_, m - 1)], 1)])
            for k in range(4):
                rc = _rot(base, k)
                for a, b in FS.OFFS:
                    res.append((rc + np.array([a, b]), (k, a, b, s_)))
        return res
    return FS.fam_list(fname, m)


def fam():
    legal = tables()[0]
    for fname in FAMS:
        for m in FS.MS:
            f = os.path.join(OUT, f"fam_{fname}_{m}.npz")
            if os.path.exists(f): continue
            t0 = time.time(); L = fam_list(fname, m)
            hs, rb, nb, out = eval_cells([c for c, _ in L], legal)
            atomic_savez(f, out=out, params=np.array([list(p) for _, p in L], np.int64))
            i = int(np.argmax(out[:, 4]))
            log("run.log", f"{fname} m={m}: {time.time() - t0:.0f}s edge {int((out[:, 0] == -1).sum())} "
                           f"max r {int(out[i, 4])} (gap {int(out[i, 5])}, K {int(out[i, 6])}) max g25 {int(out[:, 10].max())}")


# ---------------------------------------------------------------- §2.3 / §2.4
def pop(name):
    legal = tables()[0]; Lb, rho, seed, n, ch = POP[name]
    for k in range((n + ch - 1) // ch):
        f = os.path.join(OUT, f"{name}_{k}.npz")
        if os.path.exists(f): continue
        t0 = time.time(); hs, rb, nb, out = eval_boards(boards(name, k), legal)
        atomic_savez(f, hs=hs, rb=rb, nb=nb, out=out)
        log("run.log", f"{name} chunk {k}: {time.time() - t0:.0f}s edge {int((out[:, 0] == -1).sum())} "
                       f"tmax {int((out[:, 0] == 0).sum())} max r {int(out[:, 4].max())} max g25 {int(out[:, 10].max())}")


# ---------------------------------------------------------------- §2.5 局所探索
NSZ = [7, 9, 11, 15]; NRUN = 200; CAP = 256; T0 = 8.0; T1 = 0.5
KMAX = 100_000 if CR == 4 else 1_000_000       # PREREG_T1c5.md §2.4
RATE_EVALS = 100 if CR == 4 else 2000          # 単価の計測のバッチの長さ
SEED_RUN = 20261450 if CR == 4 else 20261550; SEED_START = 20261440 if CR == 4 else 20261540


@njit(parallel=True, cache=True)
def anneal(Bc, fc, Bb, fb, ob, step, rng, imp_B, imp_f, imp_s, imp_o, imp_n, K, nmax, legal, tmax, cr):
    R = Bc.shape[0]; n = Bc.shape[1]
    for r in prange(R):
        g = np.zeros((G, G), np.uint8); v = np.zeros((G, G), np.uint8)
        hs = np.zeros((NS, HB + 1), np.int64); rb = np.full(NAB, NEG, np.int64); nb = np.zeros(NAB, np.int64)
        out = np.zeros(NO, np.int64)
        s = rng[r]
        for e in range(nmax):
            if step[r] >= K: break
            T = T0 * (T1 / T0) ** (step[r] / max(K - 1, 1))
            s = FS.xs64(s); idx = int(s % np.uint64(n * n)); i = idx // n; j = idx % n
            Bc[r, i, j] = 1 - Bc[r, i, j]
            run_board(Bc[r], legal, tmax, g, v, hs, rb, nb, out, cr)
            fn = out[4]; dlt = fn - fc[r]
            s = FS.xs64(s); u = (s >> np.uint64(11)) * (1.0 / 9007199254740992.0)
            if dlt >= 0 or u < np.exp(max(dlt / T, -700.0)):
                fc[r] = fn
                if fn > fb[r]:
                    fb[r] = fn; Bb[r, :, :] = Bc[r, :, :]; ob[r, :] = out[:]
                    if imp_n[r] < CAP:
                        q = imp_n[r]
                        imp_B[r, q, :, :] = Bc[r, :, :]; imp_f[r, q] = fn; imp_s[r, q] = step[r]; imp_o[r, q, :] = out[:]
                    imp_n[r] += 1
            else:
                Bc[r, i, j] = 1 - Bc[r, i, j]
            step[r] += 1
        rng[r] = s


def starts(n):
    S = np.zeros((NRUN, n, n), np.uint8); h = n // 2
    for si, c in enumerate(FS.q0_seeds()):
        S[si, h - 2:h + 3, h - 2:h + 3] = FS.q0_board(c)
    S[100:] = (np.random.default_rng(SEED_START + n).random((100, n, n)) < 0.5).astype(np.uint8)
    return S


def init_state(S, legal, ids, n):
    R = len(ids); Bc = S[ids].copy(); hs, rb, nb, out = eval_boards(Bc, legal)
    return dict(Bc=Bc, fc=out[:, 4].copy(), Bb=Bc.copy(), fb=out[:, 4].copy(), ob=out.copy(),
                step=np.zeros(R, np.int64), rng=np.array([SEED_RUN + 1000 * n + i for i in ids], np.uint64),
                imp_B=np.zeros((R, CAP, n, n), np.uint8), imp_f=np.full((R, CAP), NEG, np.int64),
                imp_s=np.full((R, CAP), -1, np.int64), imp_o=np.zeros((R, CAP, NO), np.int64), imp_n=np.zeros(R, np.int64),
                ids=np.array(ids, np.int64))


def _call(st, K, nmax, legal):
    anneal(st["Bc"], st["fc"], st["Bb"], st["fb"], st["ob"], st["step"], st["rng"], st["imp_B"], st["imp_f"],
           st["imp_s"], st["imp_o"], st["imp_n"], K, nmax, legal, TMAX, CR)


def rate():
    legal = tables()[0]; res = {}
    for n in NSZ:
        S = starts(n)
        st = init_state(S, legal, [0], n); _call(st, 3, 3, legal)        # コンパイル（計測に入れない）
        st = init_state(S, legal, list(range(12)), n)
        t0 = time.time(); _call(st, RATE_EVALS, RATE_EVALS, legal); dt = time.time() - t0
        r_n = 12 * RATE_EVALS / dt; K = int(min(KMAX, (3600 * r_n) // NRUN))
        res[str(n)] = {"evals": 12 * RATE_EVALS, "seconds": round(dt, 3), "r_n": round(r_n, 1), "K_n": K}
        log("anneal.log", f"rate n={n}: 12 runs x {RATE_EVALS} evals in {dt:.2f}s, r_n={r_n:.1f}/s, K_n={K}")
    json.dump(res, open(os.path.join(OUT, "rate.json"), "w", encoding="utf-8"), indent=1)


def anneal_n(n, stopafter=None):
    legal = tables()[0]; K = json.load(open(os.path.join(OUT, "rate.json"), encoding="utf-8"))[str(n)]["K_n"]
    S = starts(n); bud = os.path.join(OUT, f"anneal_{n}_budget.json")
    used = json.load(open(bud))["used"] if os.path.exists(bud) else 0.0
    t_start = time.time()
    for bi in range((NRUN + NTH - 1) // NTH):
        ids = list(range(bi * NTH, min((bi + 1) * NTH, NRUN)))
        fdone = os.path.join(OUT, f"anneal_{n}_b{bi}.npz"); fck = os.path.join(OUT, f"anneal_{n}_b{bi}.ckpt.npz")
        if os.path.exists(fdone): continue
        if used >= 3600:
            log("anneal.log", f"n={n} batch {bi}: budget exhausted, runs {ids[0]}..{ids[-1]} not run"); continue
        if os.path.exists(fck):
            with np.load(fck) as z:                      # Windows では開いたままだと上書きできない
                st = {k: z[k].copy() for k in z.files}
            log("anneal.log", f"n={n} batch {bi}: resumed from checkpoint at steps {st['step'].min()}..{st['step'].max()}")
        else:
            st = init_state(S, legal, ids, n)
        last = time.time()
        while st["step"].min() < K:
            if used >= 3600:
                log("anneal.log", f"n={n} batch {bi}: budget exhausted mid-batch at steps {st['step'].min()}..{st['step'].max()}")
                break
            t0 = time.time(); _call(st, K, 200, legal); used += time.time() - t0
            json.dump({"used": used}, open(bud + ".tmp", "w")); os.replace(bud + ".tmp", bud)
            if time.time() - last >= CKPT:
                atomic_savez(fck, **st); last = time.time()
                log("anneal.log", f"n={n} batch {bi}: checkpoint steps {st['step'].min()}..{st['step'].max()} "
                                  f"best r {int(st['fb'].max())} used {used:.0f}s")
            if stopafter and time.time() - t_start >= stopafter:
                atomic_savez(fck, **st); log("anneal.log", f"n={n}: stopped on request (test)"); return
        atomic_savez(fdone, **st)
        if os.path.exists(fck): os.remove(fck)
        log("anneal.log", f"n={n} batch {bi} done: steps {st['step'].min()}..{st['step'].max()} best r {st['fb'].tolist()} used {used:.0f}s")


# ---------------------------------------------------------------- 判定
def judge(final=False):
    res = {}
    zs = [np.load(os.path.join(OUT, f"q0_{k}.npz")) for k in range(32)]; qo = np.concatenate([z["out"] for z in zs])
    i = int(np.argmax(qo[:, 4]))
    res["Q0"] = {"max_r": int(qo[i, 4]), "gap": int(qo[i, 5]), "K": int(qo[i, 6]), "config": i, "max_g25": int(qo[:, 10].max()),
                 "edge": int((qo[:, 0] == -1).sum()), "tmax": int((qo[:, 0] == 0).sum())}
    fams = {}; Aflag = False; g25max = int(qo[:, 10].max()); g25src = "Q0"
    for fname in ("F1", "F2", "F3", "F4a", "F4b"):
        by = {}
        for m in FS.MS:
            z = np.load(os.path.join(OUT, f"fam_{fname}_{m}.npz")); o = z["out"]; j = int(np.argmax(o[:, 4]))
            by[m] = {"r": int(o[j, 4]), "gap": int(o[j, 5]), "K": int(o[j, 6]), "params": z["params"][j].tolist(),
                     "max_g25": int(o[:, 10].max()), "edge": int((o[:, 0] == -1).sum())}
            if int(o[:, 10].max()) > g25max: g25max = int(o[:, 10].max()); g25src = f"{fname} m={m}"
        seq = [by[m]["r"] for m in (16, 32, 64, 128, 256)]
        a = all(seq[k] < seq[k + 1] for k in range(4)) and (by[256]["r"] - by[32]["r"] >= by[256]["K"] - by[32]["K"])
        Aflag |= a
        fams[fname] = {"by_m": {str(m): v for m, v in by.items()}, "A_prime": bool(a)}
    res["families"] = fams
    popr = {}
    for name in ("Q1", "Q2"):
        fl = sorted(glob.glob(os.path.join(OUT, f"{name}_*.npz")))
        if not fl: continue
        zs = [np.load(f) for f in fl]; o = np.concatenate([z["out"] for z in zs])
        rb = np.max([z["rb"] for z in zs], 0); nb = np.sum([z["nb"] for z in zs], 0)
        j = int(np.argmax(o[:, 4]))
        popr[name] = {"chunks": len(fl), "max_r": int(o[j, 4]), "gap": int(o[j, 5]), "K": int(o[j, 6]),
                      "max_g25": int(o[:, 10].max()), "edge": int((o[:, 0] == -1).sum()), "tmax": int((o[:, 0] == 0).sum()),
                      "r_by_Abin": rb.tolist(), "n_by_Abin": nb.tolist(), "ABIN": ABIN.tolist()}
        if int(o[:, 10].max()) > g25max: g25max = int(o[:, 10].max()); g25src = name
    res["populations"] = popr
    B2 = False
    if "Q1" in popr:
        ok = [i for i in range(NAB) if popr["Q1"]["n_by_Abin"][i] >= 100]
        if len(ok) >= 3:
            last3 = [popr["Q1"]["r_by_Abin"][i] for i in ok[-3:]]; first = popr["Q1"]["r_by_Abin"][ok[0]]
            B2 = all(last3[k] < last3[k + 1] for k in range(2)) and last3[-1] >= 2 * first   # 事前登録 §3 の文言どおり
            res["B2_detail"] = {"bins_used": ok, "last3": last3, "first": first}
    an = {}
    for n in NSZ:
        fl = [f for f in sorted(glob.glob(os.path.join(OUT, f"anneal_{n}_b*.npz"))) if not f.endswith(".ckpt.npz")]
        if not fl: continue
        best = []; g = []
        for f in fl:
            z = np.load(f); best += z["fb"].tolist(); g += z["ob"][:, 10].tolist()
            for r in range(len(z["ids"])):
                k = min(int(z["imp_n"][r]), CAP)
                if k: g += z["imp_o"][r, :k, 10].tolist()
        an[str(n)] = {"runs": len(best), "max_r": int(max(best)), "max_g25": int(max(g))}
        if int(max(g)) > g25max: g25max = int(max(g)); g25src = f"anneal{n}"
    res["anneal"] = an
    B1 = g25max > 544
    res["B1"] = {"max_gap_with_K_le_25": g25max, "source": g25src, "flag": bool(B1)}
    res["A_prime"] = bool(Aflag); res["B2"] = bool(B2)
    allr = [res["Q0"]["max_r"]] + [v["r"] for f in fams.values() for v in f["by_m"].values()] + \
           [p["max_r"] for p in popr.values()] + [v["max_r"] for v in an.values()]
    res["max_r_overall"] = int(max(allr))
    res["verdict"] = "A'" if Aflag else ("B'" if (B1 or B2) else "C'")
    json.dump(res, open(os.path.join(OUT, "judge.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps({k: res[k] for k in ("verdict", "A_prime", "B1", "B2", "max_r_overall")}, ensure_ascii=False))
    print("Q0", res["Q0"]); [print(f, {m: (v["r"], v["gap"], v["K"]) for m, v in d["by_m"].items()}, d["A_prime"]) for f, d in fams.items()]
    for k, p in popr.items(): print(k, {x: p[x] for x in ("max_r", "gap", "K", "max_g25", "edge", "tmax")}, "r_by_Abin", p["r_by_Abin"], "n", p["n_by_Abin"])
    print("anneal", an)


# ---------------------------------------------------------------- 判定（路線1''、配置を固定した族）
MJ = (16, 32, 64, 128, 256)


def judge5():
    res = {"CR": CR}
    zs = [np.load(os.path.join(OUT, f"q0_{k}.npz")) for k in range(32)]; qo = np.concatenate([z["out"] for z in zs])
    i = int(np.argmax(qo[:, 4]))
    res["Q0"] = {"max_r": int(qo[i, 4]), "gap": int(qo[i, 5]), "K": int(qo[i, 6]), "config": i, "max_g25": int(qo[:, 10].max()),
                 "edge": int((qo[:, 0] == -1).sum()), "tmax": int((qo[:, 0] == 0).sum())}
    g25max = int(qo[:, 10].max()); g25src = "Q0"; stop = []; Aflag = []; fams = {}
    for fname in FAMS:
        Z = {m: np.load(os.path.join(OUT, f"fam_{fname}_{m}.npz")) for m in FS.MS}
        for m in FS.MS:
            if int(Z[m]["out"][:, 10].max()) > g25max: g25max = int(Z[m]["out"][:, 10].max()); g25src = f"{fname} m={m}"
        P = Z[256]["params"]
        assert all(np.array_equal(Z[m]["params"], P) for m in MJ)
        r = np.stack([Z[m]["out"][:, 4] for m in MJ], 1); K = np.stack([Z[m]["out"][:, 6] for m in MJ], 1)
        G = np.stack([Z[m]["out"][:, 5] for m in MJ], 1); E = np.stack([Z[m]["out"][:, 0] == -1 for m in MJ], 1)
        inc = np.all(r[:, 1:] > r[:, :-1], 1); a6 = inc & (r[:, 4] - r[:, 1] >= K[:, 4] - K[:, 1])
        dK = K[:, 4] - K[:, 3]
        slope = np.where(dK > 0, (G[:, 4] - G[:, 3]) / np.maximum(dK, 1), np.nan)
        j = int(np.nanargmax(slope)) if np.any(~np.isnan(slope)) else 0
        fams[fname] = {"configs": int(len(P)), "slope_gt5_stop": int(inc.sum()), "A2": int(a6.sum()),
                       "max_r_256": int(r[:, 4].max()), "max_r_any": int(r.max()),
                       "max_slope_128_256": float(np.nan_to_num(slope[j])), "max_slope_params": P[j].tolist(),
                       "max_slope_rows": {"gap": G[j].tolist(), "K": K[j].tolist(), "r": r[j].tolist()},
                       "edge_configs_by_m": {str(m): int((Z[m]["out"][:, 0] == -1).sum()) for m in FS.MS},
                       "stop_examples": [{"params": P[q].tolist(), "r": r[q].tolist(), "K": K[q].tolist(), "gap": G[q].tolist(),
                                          "edge": E[q].tolist()} for q in np.nonzero(inc)[0][:10]]}
        if inc.any(): stop.append(fname)
        if a6.any(): Aflag.append(fname)
    res["families"] = fams
    an = {}
    for n in NSZ:
        fl = [f for f in sorted(glob.glob(os.path.join(OUT, f"anneal_{n}_b*.npz"))) if not f.endswith(".ckpt.npz")]
        if not fl: continue
        best = []; g = []
        for f in fl:
            z = np.load(f); best += z["fb"].tolist(); g += z["ob"][:, 10].tolist()
            for q in range(len(z["ids"])):
                k = min(int(z["imp_n"][q]), CAP)
                if k: g += z["imp_o"][q, :k, 10].tolist()
        an[str(n)] = {"runs": len(best), "max_r": int(max(best)), "max_g25": int(max(g))}
        if int(max(g)) > g25max: g25max = int(max(g)); g25src = f"anneal{n}"
    res["anneal"] = an
    res["B2"] = {"max_gap_with_K_le_25": g25max, "source": g25src, "flag": bool(g25max > 544)}
    res["stop_slope_gt5"] = stop; res["A2_families"] = Aflag
    allr = [res["Q0"]["max_r"]] + [v["max_r_any"] for v in fams.values()] + [v["max_r"] for v in an.values()]
    res["max_r_overall"] = int(max(allr))
    res["verdict"] = "A''" if Aflag else ("stop (slope>5, preliminary)" if stop else ("B''" if res["B2"]["flag"] else "C''"))
    json.dump(res, open(os.path.join(OUT, "judge.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps({k: res[k] for k in ("verdict", "stop_slope_gt5", "A2_families", "B2", "max_r_overall")}, ensure_ascii=False))
    print("Q0", res["Q0"])
    for f, d in fams.items():
        print(f, {k: d[k] for k in ("configs", "slope_gt5_stop", "A2", "max_r_256", "max_r_any", "max_slope_128_256", "max_slope_params")},
              "edge", d["edge_configs_by_m"])
    print("anneal", an)


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "ref": ref()
    elif c == "q0": q0()
    elif c == "fam": fam()
    elif c == "pop": pop(sys.argv[2])
    elif c == "rate": rate()
    elif c == "anneal": anneal_n(int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else None)
    elif c == "judge": judge() if CR == 4 else judge5()
