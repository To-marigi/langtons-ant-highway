import sys, os
ROOT = sys.argv[1]; os.environ["T2S_OUT"] = sys.argv[2]
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3")); sys.path.insert(0, os.path.join(ROOT, "paper4"))
import numpy as np
import t2spread as TS
from fate_confirm import tables
legal = tables()[0]
pts = [(-399, -372), (-600, -579), (-200, -217)]
for j in [0, 1, 4]:
    cells = np.array([(px - 20*j, -(py - 20*j)) for px, py in pts], np.int64)
    a = 167037 + 4160*j; L = 22603 + 2752*j; nb = 2752*(j+8)
    # 違法窓を窓の開始時刻で数える（こちらの座標、y 反転）
    col = {(int(c[0]), int(c[1])): 1 for c in cells}
    x = y = d = 0; cd = 0; cnt = 0; maxrun = 0; lastv = None
    for t in range(a + L + 20):
        c = col.get((x, y), 0)
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        col[(x, y)] = 1 - c
        if t >= 9 and not legal[cd]:
            if a <= t - 9 < a + nb: cnt += 1
        x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
    print("j", j, "defects with start in [a,a+2752(j+8)) =", cnt, "expected", 1324*(j+8))
    if j <= 1:
        eps, V, open_ = TS.naive(cells, 192623 + 6912*j + 2000)
        print("  naive episodes (s,e,ty,V,A,N,RS,RB):", eps[-1], "| wave", (a, a+L), "inside:", eps[-1][0] <= a and a+L <= eps[-1][1])
