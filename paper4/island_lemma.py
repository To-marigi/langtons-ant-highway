"""paper4 糸2：ハイウェイ持続の補題の有限の確かめ（island-lemma-notes.md）。
全部白の軌道の遠いハイウェイの区間から、周期語 w（104 手）と、同じマスを続けて訪れる間隔の最大 M0 を出す。
  python paper4/island_lemma.py
"""
import sys, json
DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)


def blank(T):
    col = {}; x = y = d = 0; turns = []; pos = []; last = {}; gaps = []
    for t in range(T):
        c = col.get((x, y), 0)
        pos.append((x, y))
        gaps.append(t - last[(x, y)] if (x, y) in last else -1)   # この手で読むマスの、前回の訪問からの間隔（初訪問は −1）
        last[(x, y)] = t
        turns.append(1 if c == 0 else 0)                         # 1 = 右（白を読んだ）、0 = 左（黒を読んだ）
        d = (d + 1) % 4 if c == 0 else (d + 3) % 4
        col[(x, y)] = 1 - c
        x += DX[d]; y += DY[d]
    return turns, pos, gaps, col


def main():
    T = 60000
    turns, pos, gaps, col = blank(T)
    P = 104; t0 = 30000
    # 1. 周期：t ≥ 11000 で曲がり方が周期 104、位置は 104 手で (−2, +2)
    per = all(turns[t] == turns[t + P] for t in range(11000, T - P))
    drift = all((pos[t + P][0] - pos[t][0], pos[t + P][1] - pos[t][1]) == (-2, 2) for t in range(11000, T - P))
    # 2. 遠い区間 [t0, T) で、読むマスは「直前に訪れたマス（間隔 ≤ M0）」か「初訪問」のどちらか。M0 = 間隔の最大
    seg = gaps[t0:T]
    M0 = max(g for g in seg if g >= 0)
    # 前回の訪問が過渡（t < 11000）だった読みは無いこと（遠い区間が純粋なハイウェイであること）
    from_transient = sum(1 for t in range(t0, T) if gaps[t] >= 0 and t - gaps[t] < 11000)
    # 位相ごとの間隔の最大（周期で同じであること）
    byph = [max(gaps[t] for t in range(t0 + ph, T, P)) for ph in range(P)]
    stable = all(max(gaps[t] for t in range(t0 + ph, t0 + ph + 20 * P, P)) == byph[ph] for ph in range(P))
    first_white = all(turns[t] == 1 for t in range(t0, T) if gaps[t] < 0)   # 初訪問のマスは白（右に曲がる）
    w = "".join("R" if turns[t] else "L" for t in range(t0, t0 + P))
    res = {"period_104": per, "drift": drift, "M0": M0, "reads_from_transient": from_transient,
           "M0_by_phase_stable": stable, "first_visits_white": first_white, "word_from_t0": w,
           "new_cells_per_period": sum(1 for t in range(t0, t0 + P) if gaps[t] < 0)}
    # 3. 窓 M の中で曲がり方が一致すれば、窓の中で訪れたマスの今の色は曲がり方から決まる（最後に読んだ色の反対）—
    #    全部白の軌道で、t ≥ t0 の各手について「窓の中の最後の訪問の曲がり方」から色を復元し、実際の色と一致するか
    ok = True; M = M0
    for t in range(t0, t0 + 3 * P):
        c = (pos[t])
        lastin = [s for s in range(t - M, t) if pos[s] == c]
        if lastin:
            s = lastin[-1]; color_now = 1 - (0 if turns[s] == 1 else 1)   # 白を読んだ（右）→ 黒に変わった
            ok &= (color_now == (0 if turns[t] == 1 else 1))
        else:
            ok &= gaps[t] < 0                                              # 窓の外 ⇒ 初訪問
    res["window_color_rule_and_outside_is_fresh"] = ok
    # 4. w は原始的（周期 104 より小さい周期を持たない）で、長さ 116 の因子は位相を一つに決める
    W = [turns[t0 + i] for i in range(P)]
    res["primitive"] = all(any(W[i] != W[(i + k) % P] for i in range(P)) for k in range(1, P))
    facs = {}
    for ph in range(P):
        key = tuple(W[(ph - 116 + i) % P] for i in range(116)); facs.setdefault(key, []).append(ph)
    res["len116_factor_unique_phase"] = all(len(v) == 1 for v in facs.values())
    # 5. w の 10 連の窓（巡回）はすべて表 ℒ₁₀ で合法（cd は新しい手が最下位ビット、1 = 白を読んだ）
    import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from fate_confirm import tables
    legal = tables()[0]
    allleg = True; nwin = set()
    for ph in range(P):
        cd = 0
        for i in range(10): cd = ((cd << 1) | W[(ph + i) % P]) & 1023
        allleg &= bool(legal[cd]); nwin.add(cd)
    res["all_windows_of_w_legal"] = allleg; res["distinct_windows_of_w"] = len(nwin); res["legal_table_size"] = int(sum(1 for c in range(1024) if legal[c]))
    print(json.dumps(res, ensure_ascii=False, indent=1))
    return res


if __name__ == "__main__":
    main()
