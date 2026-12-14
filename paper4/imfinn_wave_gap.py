"""imfinn の 3 黒の族（positive_speed/WAVE.md）を、paper4 の空白の定義で測る（確認用、非公開の走り書き）。
座標は imfinn のまま（東 +x、北 +y、アリは原点で北向き、白で右折）。読みの窓の表は fate_confirm.tables()。
使い方: python wave_gap.py <fragment worktree root> j [j ...]
"""
import sys, os
ROOT = sys.argv[1]
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3")); sys.path.insert(0, os.path.join(ROOT, "paper4"))
from fate_confirm import tables  # noqa: E402

legal = tables()[0]
L22 = 22
DX = (0, 1, 0, -1); DY = (1, 0, -1, 0)   # N E S W（北 = +y）


def run(j):
    pts = [(-399, -372), (-600, -579), (-200, -217)]
    col = {(px - 20 * j, py - 20 * j): 1 for px, py in pts}
    a = 167037 + 4160 * j; L = 22603 + 2752 * j; T = 229376 + 6912 * j
    tmax = T + 104 * 200
    x = y = d = 0; cd = 0; lastv = 8; cur = 0; vis = set(); av = 0; gaps = []; V = 0
    pos_a = None; maxrun_wave = 0; Vwave = 0
    for t in range(tmax):
        if t == a: pos_a = (x, y, d)
        c = col.get((x, y), 0)
        if (x, y) not in vis:
            vis.add((x, y))
            if cur < L22: av += 1
        cd = ((cd << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        col[(x, y)] = 1 - c
        if t >= 9:
            if legal[cd]:
                cur = t - lastv
                if cur == L22:
                    gaps.append((av, t)); av = 0
            else:
                lastv = t; cur = 0; V += 1
                if a + 9 <= t < a + L: Vwave += 1
            if a + 9 <= t < a + L: maxrun_wave = max(maxrun_wave, cur)
        x += DX[d]; y += DY[d]
    ongoing = av
    big = max(gaps) if gaps else None
    return dict(j=j, a=a, pos_a=pos_a, V=V, Vwave=Vwave, maxrun_in_wave=maxrun_wave,
                n_arrivals=len(gaps), max_gap=big, ongoing_at_end=ongoing, final_cur=cur)


for j in map(int, sys.argv[2:]):
    print(run(j), flush=True)
