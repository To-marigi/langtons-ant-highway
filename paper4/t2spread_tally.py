"""PREREG_T2spread.md の結果の集計（計算の後、out_t2spread/ の保存から）。リポジトリの根から実行する。
  python paper4/t2spread_tally.py  -> out_t2spread/tally.json
1. 判定の段で、A_max・N_max・V_max・G_max が4段とも同じ配置の数（族ごと）。
2. R_self・R_band の最大の段ごとの値（§3 の記録）。
3. KX の全 151 段、HW の3配置の全 32 段の値。
4. SA のふるい（497,784 配置）全体の最大と、選ばれなかった配置の最大。
5. 路線6（out_t2reflect/screen_*）との全数の照合：R6_64・R6_128・SA のふるい・SA_64・SA_128 の状態・V・G_max・G_post。
6. きっかけの出どころ（b1debris と同じ分け方：きっかけのマスを最後に訪れた手が、どの出来事の中か、どの脚の中か）。
"""
import sys, os, json, itertools
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "paper4"))
import t2spread as S  # noqa: E402
import t2search as T  # noqa: E402
O = S.OUT; RR = os.path.join(ROOT, "paper4", "out_t2reflect")
TY = {0: "S", 1: "I", 2: "D"}


def ld(tag):
    z = np.load(os.path.join(O, f"{tag}.npz")); return {k: z[k] for k in z.files}


def q(Z, col, src="S"):
    return np.stack([z[src][:, col] for z in Z], 1)


def src_tally(Z, acc):
    for z in Z:
        if "EP" not in z: continue
        EP, Sx = z["EP"], z["S"]
        for i in range(len(Sx)):
            ne = min(int(Sx[i, S.S_NE]), S.NE)
            for e in range(1, ne):
                ty = int(EP[i, e, S.E_TY]); key = TY[ty]
                if ty == 2:
                    lv = int(EP[i, e, S.E_LV]); where = "leg"
                    for k in range(e):
                        if EP[i, k, S.E_S] <= lv <= EP[i, k, S.E_E]: where = TY[int(EP[i, k, S.E_TY])] + "-ep"; break
                    key = "D<-" + where
                acc[key] = acc.get(key, 0) + 1


def main():
    res = {}
    fams = {"HW": [f"HW_{j}" for j in S.HWJJ], "R6": [f"R6_{j}" for j in S.R6JJ], "SA": [f"SA_{j}" for j in S.SA_J], "KX": [f"KX_{n}" for n in S.KXJJ]}
    src = {}
    for fam, tags in fams.items():
        Z = [ld(t) for t in tags]
        A, N, V, RS, RB = (q(Z, c) for c in (S.S_AM, S.S_NM, S.S_VM, S.S_RSM, S.S_RBM)); G = q(Z, T.F_GMAX, "o2"); Gt = q(Z, T.F_SIGMA, "o2")
        const = np.ones(len(A), bool)
        for M in (A, N, V, G): const &= np.all(M == M[:, :1], 1)
        res[fam] = dict(configs=len(A), all4_const=int(const.sum()), changed=np.nonzero(~const)[0].tolist()[:20],
                        per_stage_max={k: M.max(0).tolist() for k, M in (("A", A), ("N", N), ("V", V), ("G", G), ("R_self", RS), ("R_band", RB))},
                        edge=int(sum((z["o2"][:, 0] == -1).sum() for z in Z)))
        src_tally(Z, src)
    # KX 全段、HW の3配置の全段
    Z = [ld(f"KX_{n}") for n in S.KX_N]
    res["KX_all"] = {k: sorted(set(int(v) for v in q(Z, c, s)[0])) for k, c, s in (("A", S.S_AM, "S"), ("N", S.S_NM, "S"), ("V", S.S_VM, "S"), ("G", T.F_GMAX, "o2"), ("Vtot", T.F_V, "o2"), ("R_self", S.S_RSM, "S"), ("R_band", S.S_RBM, "S"))}
    src_tally(Z, src)
    Z = [ld(f"HW3_{j}") for j in S.HW3_J]; res["HW3"] = {}
    for k, i in enumerate(S.HW3):
        d = {}
        for nm, c, s in (("A", S.S_AM, "S"), ("N", S.S_NM, "S"), ("V", S.S_VM, "S"), ("G", T.F_GMAX, "o2")):
            v = q(Z, c, s)[k]; ch = [S.HW3_J[m] for m in range(1, len(v)) if v[m] != v[m - 1]]
            d[nm] = dict(values_j16_32_48_64=v[:4].tolist(), last=int(v[-1]), changes_at_j=ch)
        res["HW3"][str(i)] = d
    src_tally(Z, src)
    for fam in ("HW",): src_tally([ld(f"HW_{j}") for j in (16, 32)], src)
    src_tally([ld("R6_32")], src)
    res["trigger_source_all_saved_orbits"] = src
    # SA のふるい
    z = ld(f"SA_screen_j{S.SA_SCREEN}"); sel = ld("SA_select")["sel"]; Sx, o2 = z["S"], z["o2"]
    uns = np.ones(len(Sx), bool); uns[sel] = False
    mx = lambda m: {k: int(v) for k, v in (("A", Sx[m, S.S_AM].max()), ("N", Sx[m, S.S_NM].max()), ("V", Sx[m, S.S_VM].max()), ("G", o2[m, T.F_GMAX].max()), ("R_self", Sx[m, S.S_RSM].max()), ("R_band", Sx[m, S.S_RBM].max()))}
    allm = np.ones(len(Sx), bool); selm = ~uns
    res["SA_screen"] = dict(n=len(Sx), Rband_ge1=int((Sx[:, S.S_RBM] >= 1).sum()), max_all=mx(allm), max_selected=mx(selm), max_unselected=mx(uns),
                            edge=int((o2[:, 0] == -1).sum()), sel_Rband_range=[int(Sx[sel, S.S_RBM].min()), int(Sx[sel, S.S_RBM].max())])
    # 路線6との全数の照合
    cols = (T.F_STATUS, T.F_V, T.F_GMAX, T.F_GPOST); cmp = {}
    def ref(b, j): return np.load(os.path.join(RR, f"screen_b{b}_j{j}.npz"))["out"]
    for j in (64, 128):
        r = np.concatenate([ref(1, j), ref(2, j)]); m = ld(f"R6_{j}")["o2"]
        cmp[f"R6_{j}"] = dict(n=len(m), mismatches=int(sum((m[:, c] != r[:, c]).sum() for c in cols)))
    r3 = {j: np.concatenate([ref(1, j), ref(2, j), ref(3, j)]) for j in (64, 128)}
    m = o2; cmp["SA_screen_j128"] = dict(n=len(m), mismatches=int(sum((m[:, c] != r3[128][:, c]).sum() for c in cols)))
    for j in (64, 128):
        m = ld(f"SA_{j}")["o2"]; cmp[f"SA_{j}"] = dict(n=len(m), mismatches=int(sum((m[:, c] != r3[j][sel, c]).sum() for c in cols)))
    res["route6_full"] = cmp
    with open(os.path.join(O, "tally.json"), "w", encoding="utf-8") as f: json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
