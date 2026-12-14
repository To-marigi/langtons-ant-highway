"""paper4：族ごとの比「最長の断片 ÷ その断片の終わりまでに読んだ初期の黒の総数」（事後の集計）。
各 (族, m) の最長の断片を出した配置を、素朴な Python で走らせ直して数える。
  python paper4/ratio_trace.py        （リポジトリの根から）
"""
import sys, os, json
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3")); sys.path.insert(0, os.path.join(ROOT, "paper4"))
from fragsearch import fam_cells, tile, board_cells, q0_board, OUT  # noqa: E402
from witness_trace import trace  # noqa: E402
from fate_confirm import tables  # noqa: E402


def cells_of(fam, m, par):
    if fam in ("F4a", "F4b"):
        si, c, iu, D = par; return tile(board_cells(q0_board(c)), m, iu, D)
    return fam_cells(fam, m, *par)[0]


def main():
    legal = tables()[0]; res = {}
    for fam in ("F1", "F2", "F3", "F4a", "F4b"):
        for m in (16, 32, 64, 128, 256):
            z = np.load(os.path.join(OUT, f"fam_{fam}_{m}.npz")); o = z["out"]; i = int(np.argmax(o[:, 5]))
            par = z["params"][i].tolist(); L = int(o[i, 5]); t1 = int(o[i, 10])
            reads, gaps, path = trace(cells_of(fam, m, par), legal, tmax=t1 + 2)
            K = sum(1 for r in reads if r[0] <= t1)
            res[f"{fam} m={m}"] = {"params": par, "longest": L, "k_in_gap": int(o[i, 7]), "blacks_read_before": K,
                                   "ratio": round(L / K, 3) if K else None}
            print(fam, m, res[f"{fam} m={m}"], flush=True)
    json.dump(res, open(os.path.join(OUT, "ratio_trace.json"), "w", encoding="utf-8"), indent=1)


if __name__ == "__main__":
    main()
