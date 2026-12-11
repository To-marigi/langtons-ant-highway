"""Exploratory (not preregistered): time reversal of Langton's ant and the Ke language.

(1) Time reversal. Forward step: at cell c with heading d, read colour, turn (white R, black L), flip c, move.
    Claim: reversing the state (heading d -> d + 2) and running Langton's ant in the "move first" phase
    (move, read, turn white R / black L, flip) retraces the orbit exactly, and the reversed letters are the
    complements of the forward letters in reverse order (reverse-complement, rc). Checked on s5 orbits.
(2) Is the language closed under rc? L10 (legal 10-windows of W, Ke's language), and the periodic words W, T, U.
(3) The entrance lists G and B under rc (does an entrance map to an entrance?).
"""
import numpy as np
from numba import njit
from ke_lemmas import W_, T_, U_
from ke_cert import standard_word, code
from fate_confirm import tables


def rc(s): return "".join("L" if ch == "R" else "R" for ch in reversed(s))


def cyc(a, b): return len(a) == len(b) and a in b + b


@njit(cache=True)
def fwd_bwd(cfg, n, G):
    o = G // 2; g = np.zeros((G, G), np.uint8)
    for i in range(25):
        if (cfg >> i) & 1: g[o + i // 5 - 2, o + i % 5 - 2] = 1
    g0 = g.copy()
    DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
    x = 0; y = 0; d = 0
    lf = np.zeros(n, np.int8); lb = np.zeros(n, np.int8)
    for t in range(n):                                   # forward
        c = g[o + y, o + x]; lf[t] = 1 if c == 0 else 0
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        g[o + y, o + x] = 1 - c; x += DX[d]; y += DY[d]
        if abs(x) > o - 2 or abs(y) > o - 2: return -1, lf, lb
    e = (d + 2) & 3                                      # reversed state
    for t in range(n):                                   # Langton's ant, move-first phase
        x += DX[e]; y += DY[e]
        c = g[o + y, o + x]; lb[t] = 1 if c == 0 else 0
        e = (e + 1) & 3 if c == 0 else (e + 3) & 3
        g[o + y, o + x] = 1 - c
    ok = 1 if (x == 0 and y == 0 and e == 2 and (g == g0).all()) else 0
    return ok, lf, lb


def main():
    T = np.load("trans_n5.npy").astype(np.int64)
    cf = np.random.default_rng(11).choice(T.size, 200000, replace=False)[:2000]
    bad_rest = bad_rc = 0
    for c in cf:
        n = int(T[c]) + 300
        ok, lf, lb = fwd_bwd(int(c), n, 2048)
        if ok != 1: bad_rest += 1
        if not np.array_equal(lb, 1 - lf[::-1]): bad_rc += 1
    print(f"(1) time reversal on {cf.size} s5 orbits (T + 300 steps): not restored {bad_rest}, letters not rc {bad_rc}")
    Wl = "".join("R" if t == 1 else "L" for t in standard_word()[-104:])
    print(f"(2) W is a cyclic phase of the simulated word: {cyc(W_, Wl)}")
    for nm, w in (("W", W_), ("T", T_), ("U", U_)):
        print(f"    rc({nm}) cyclic phase of {nm}: {cyc(rc(w), w)}; of W/T/U:",
              [k for k, v in (("W", W_), ("T", T_), ("U", U_)) if cyc(rc(w), v)])
    legal, good, bad, known = tables()
    L10 = {i for i in range(1024) if legal[i]}
    def rcc(cde, n):
        s = format(cde, f"0{n}b").replace("1", "R").replace("0", "L"); r = rc(s)
        return int(r.replace("R", "1").replace("L", "0"), 2)
    print(f"    L10: {len(L10)} windows; closed under rc: {all(rcc(c, 10) in L10 for c in L10)}; "
          f"rc-image inside L10: {sum(rcc(c, 10) in L10 for c in L10)}")
    G = set(good.tolist()); B = set(bad.tolist()); K = set(known.tolist())
    for nm, S in (("G", G), ("B", B)):
        img = [rcc(c, 30) for c in S]
        print(f"(3) rc of the {len(S)} {nm} entrances: in G {sum(i in G for i in img)}, in B {sum(i in B for i in img)}, "
              f"in the 54 known {sum(i in K for i in img)}")


if __name__ == "__main__":
    main()
