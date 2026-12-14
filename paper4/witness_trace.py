"""paper4：(A) の族の候補の証人をたどる（記述のための事後の集計。判定には使わない）。
素朴な Python で軌道を走らせ、初期の黒を読んだ時刻、最長の空白の範囲、その間の位置を出す。
  python paper4/witness_trace.py           （リポジトリの根から）
"""
import sys, os, json
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3")); sys.path.insert(0, os.path.join(ROOT, "paper4"))
from fragsearch import fam_cells, L22, LCAP, OUT  # noqa: E402
from fate_confirm import tables  # noqa: E402


def trace(cells, legal, tmax=2_000_000):
    col = {(int(x), int(y)): 1 for x, y in cells}; init = set(col)
    x = y = d = 0; turns = []; lastv = 8; cur = 0; vis = set(); av = 0; reads = []; gaps = []; gstart = 0; path = []
    for t in range(tmax):
        c = col.get((x, y), 0)
        if (x, y) not in vis:
            vis.add((x, y))
            if (x, y) in init: reads.append((t, cur))
            if cur < L22: av += 1
        path.append((t, x, y, cur))
        turns.append(1 if c == 0 else 0); d = (d + 1) % 4 if c == 0 else (d + 3) % 4; col[(x, y)] = 1 - c
        if t >= 9:
            w = 0
            for b in turns[-10:]: w = (w << 1) | b
            if legal[w]:
                cur = t - lastv
                if cur == L22: gaps.append((gstart, t, av)); av = 0; gstart = t + 1
                if cur >= LCAP: break
            else:
                lastv = t; cur = 0
        x += (0, 1, 0, -1)[d]; y += (-1, 0, 1, 0)[d]
    return reads, gaps, path


def main():
    legal = tables()[0]; res = {}
    for fam, par in (("F1", (1, 2, -1)), ("F3", (4, -2, -1, 0))):
        for m in (16, 32, 64, 128, 256):
            cells, _ = fam_cells(fam, m, *par)
            reads, gaps, path = trace(cells, legal)
            t0, t1, a = max(gaps, key=lambda q: q[2])
            seg = [p for p in path if t0 <= p[0] <= t1]
            xs = [p[1] for p in seg]; ys = [p[2] for p in seg]
            r = {"blacks": len(cells), "read": len(reads), "read_during_run_ge22": sum(1 for q in reads if q[1] >= L22),
                 "first_read_t": reads[0][0] if reads else None, "last_read_t": reads[-1][0] if reads else None,
                 "longest_gap": a, "gap_t": [t0, t1], "gap_x": [min(xs), max(xs)], "gap_y": [min(ys), max(ys)],
                 "reads_inside_gap": sum(1 for q in reads if t0 <= q[0] <= t1)}
            res[f"{fam} {list(par)} m={m}"] = r
            print(fam, par, m, r, flush=True)
    json.dump(res, open(os.path.join(OUT, "witness_trace.json"), "w", encoding="utf-8"), indent=1)


if __name__ == "__main__":
    main()
