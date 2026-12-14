"""paper4（PREREG_rerun_stop.md）：直した止める規則（PREREG_T2search2.md）で、過去の最大値を測り直す。
対象は Q0（2^25）と路線1''の F1〜F8。前回の値は out_t1c5/。リポジトリの根から実行する。
  python paper4/rerun_stop.py check    -> §4 のコードの確認
  python paper4/rerun_stop.py run      -> Q0（2^18 ずつ 128 塊）と F1〜F8（（族, m）ごと）。塊ごとに原子的に保存し、再開できる
  python paper4/rerun_stop.py report   -> §3 の報告
"""
import sys, os, time, json
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.environ.get("RS_OUT", os.path.join(ROOT, "paper4", "out_rerun_stop"))
os.environ["T2_OUT"] = OUT; os.environ["T2_STOP"] = "edge"
sys.path.insert(0, os.path.join(ROOT, "paper4"))
import t2search as T  # noqa: E402
import t1search as T1  # noqa: E402
import fragsearch as FS  # noqa: E402
from fate_confirm import tables  # noqa: E402

OLD = os.path.join(ROOT, "paper4", "out_t1c5")
QCH = int(os.environ.get("RS_QCH", str(1 << 18)))      # Q0 の塊の大きさ
QN = (1 << 25) if "RS_QN" not in os.environ else int(os.environ["RS_QN"])   # Q0 の配置の数（試験用に小さくできる）
KILLAFTER = int(os.environ.get("RS_KILLAFTER", "0")); KILL = [0]
FAMS = ("F1", "F2", "F3", "F4a", "F4b", "F5", "F6", "F7", "F8")
MJ = [16, 32, 64, 128, 256]
os.makedirs(OUT, exist_ok=True)


def log(s): T.log("run.log", s)


def eval_q0(codes, legal):
    out = np.zeros((codes.size, T.NO), np.int64)
    T.batch_q0(np.ascontiguousarray(codes, np.int64), legal, T.TMAX, out, False)
    return out


def old_q0(lo, hi):
    res = []; k0 = lo >> 20; k1 = (hi - 1) >> 20
    for k in range(k0, k1 + 1):
        with np.load(os.path.join(OLD, f"q0_{k}.npz")) as z: o = z["out"]
        a = max(lo, k << 20) - (k << 20); b = min(hi, (k + 1) << 20) - (k << 20)
        res.append(o[a:b])
    return np.concatenate(res)


def consistency(new, old):
    """新しい値 ≥ 前回の値（r₅ の最大は欄4、g25 は欄10。前回 −1 の g25 は比べない）。破れた数を返す。"""
    v1 = int((new[:, T.F_R5] < old[:, 4]).sum())
    m = old[:, 10] >= 0
    v2 = int((new[m, T.F_G25] < old[m, 10]).sum())
    return v1 + v2


def _bump():
    KILL[0] += 1
    if KILLAFTER and KILL[0] >= KILLAFTER:
        log(f"試験：塊を {KILL[0]} 個保存したところで強制終了"); os._exit(3)


def _summ(o):
    return (f"確定 {int((o[:, 0] == 2).sum())} 端(未確定) {int((o[:, 0] == -1).sum())} tmax {int((o[:, 0] == 0).sum())} "
            f"r5 最大 {int(o[:, T.F_R5].max())} g25 最大 {int(o[:, T.F_G25].max())} 前端 最大 {int(o[:, T.F_DEB].max())}")


def run():
    legal = tables()[0]
    nq = (QN + QCH - 1) // QCH
    for u in range(nq):
        f = os.path.join(OUT, f"q0_{u}.npz")
        if os.path.exists(f): continue
        lo, hi = u * QCH, min(QN, (u + 1) * QCH); t0 = time.time()
        out = eval_q0(np.arange(lo, hi, dtype=np.int64), legal)
        viol = consistency(out, old_q0(lo, hi))
        T.atomic_savez(f, out=out)
        log(f"Q0 塊 {u + 1}/{nq}（{lo}〜{hi - 1}）: {time.time() - t0:.1f}s {_summ(out)} 整合の違反 {viol}")
        if viol: log("新しい値 < 前回の値：コードの誤りとして止める（§3）"); sys.exit(1)
        _bump()
    if "RS_QN" in os.environ: return          # 試験では Q0 だけ
    for fam in FAMS:
        for m in FS.MS:
            f = os.path.join(OUT, f"fam_{fam}_{m}.npz")
            if os.path.exists(f): continue
            t0 = time.time(); L = T1.fam_list(fam, m)
            mx = max(int(np.abs(c).max()) for c, _ in L if len(c))
            if mx >= T.EDGE:
                if not os.path.exists(os.path.join(OUT, f"skip_{fam}_{m}.flag")):
                    log(f"{fam} m={m}: 黒が端 {T.EDGE} 以上（最大 {mx}）。盤面 {T.G2} に置けないので飛ばす（RESULT で開示）")
                    open(os.path.join(OUT, f"skip_{fam}_{m}.flag"), "w").close()
                continue
            out = T.eval2([c for c, _ in L], legal, T.TMAX)
            with np.load(os.path.join(OLD, f"fam_{fam}_{m}.npz")) as z: old = z["out"]
            viol = consistency(out, old)
            T.atomic_savez(f, out=out, params=np.array([list(p) for _, p in L], np.int64))
            log(f"{fam} m={m}: {len(L)} 配置 {time.time() - t0:.1f}s {_summ(out)} 整合の違反 {viol}")
            if viol: log("新しい値 < 前回の値：コードの誤りとして止める（§3）"); sys.exit(1)
            _bump()
    open(os.path.join(OUT, "run_done.flag"), "w").close()


def check():
    legal = tables()[0]; res = {}
    ok_t2 = T.check()                           # PREREG_T2search2.md の確認（欄を足した後も通ること）
    res["t2search_check"] = ok_t2
    rng = np.random.default_rng(20261580)
    codes = rng.choice(1 << 25, 10, replace=False).astype(np.int64)
    codes[0] = int(FS.q0_seeds()[0])            # Q0 の最長の証人を1つ入れる
    oq = eval_q0(codes, legal); bad = 0
    for c, o in zip(codes, oq):
        nv = T.naive2(FS.board_cells(FS.q0_board(int(c))), legal, 400_000)
        if not np.array_equal(nv, o): bad += 1; log(f"不一致 Q0 {c}: {o.tolist()} vs {nv.tolist()}")
    cf = []
    for fam in ("F1", "F3", "F4a", "F4b", "F5", "F6", "F7", "F8", "F2", "F6"):
        L = T1.fam_list(fam, 16); cf.append((fam, L[int(rng.integers(len(L)))][0]))
    of = T.eval2([c for _, c in cf], legal, 400_000)
    for (fam, c), o in zip(cf, of):
        nv = T.naive2(c, legal, 400_000)
        if not np.array_equal(nv, o): bad += 1; log(f"不一致 {fam}: {o.tolist()} vs {nv.tolist()}")
    res["naive"] = {"configs": 20, "mismatch": bad, "statuses": oq[:, 0].tolist() + of[:, 0].tolist(),
                    "deb": oq[:, T.F_DEB].tolist() + of[:, T.F_DEB].tolist()}
    log(f"素朴な Python との突き合わせ（足した欄を含む）：20 配置、不一致 {bad}、状態 {res['naive']['statuses']}")
    # Q0 の先頭 2^16 配置で、新しい値 ≥ 前回の値
    out = eval_q0(np.arange(0, 1 << 16, dtype=np.int64), legal)
    viol = consistency(out, old_q0(0, 1 << 16))
    res["q0_head_consistency_violations"] = viol
    log(f"Q0 の先頭 65,536 配置の整合の検査：違反 {viol}；{_summ(out)}")
    okall = ok_t2 and bad == 0 and viol == 0
    json.dump(res, open(os.path.join(OUT, "check_rerun.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    log(f"測り直しの確認の結果：{'すべて合格' if okall else '不合格あり'}")
    return okall


def _judge5(r, K, G):
    inc = np.all(r[:, 1:] > r[:, :-1], 1); a6 = inc & (r[:, 4] - r[:, 1] >= K[:, 4] - K[:, 1])
    dK = K[:, 4] - K[:, 3]
    slope = np.where(dK > 0, (G[:, 4] - G[:, 3]) / np.maximum(dK, 1), np.nan)
    return inc, a6, slope


def report():
    res = {}
    # (R1) Q0（塊ごとに読んで足し合わせる。2^25 × 31 欄をまとめて読むとメモリが足りない）
    nq = (QN + QCH - 1) // QCH
    acc = {"g25n": -1, "g25o": -1, "r5n": T.NEGB, "r5o": T.NEGB, "upr": 0, "upg": 0, "uprm": 0, "upgm": 0, "gmax": -1,
           "st2": 0, "stm1": 0, "st0": 0, "debmax": T.NEGB, "deb0": 0, "deb10": 0, "ex": None}
    for u in range(nq):
        lo, hi = u * QCH, min(QN, (u + 1) * QCH)
        with np.load(os.path.join(OUT, f"q0_{u}.npz")) as z: new = z["out"]
        old = old_q0(lo, hi)
        dr = new[:, T.F_R5] - old[:, 4]; up_r = dr > 0
        mg = old[:, 10] >= 0; dg = np.where(mg, new[:, T.F_G25] - old[:, 10], 0); up_g = dg > 0
        acc["g25n"] = max(acc["g25n"], int(new[:, T.F_G25].max())); acc["g25o"] = max(acc["g25o"], int(old[:, 10].max()))
        acc["r5n"] = max(acc["r5n"], int(new[:, T.F_R5].max())); acc["r5o"] = max(acc["r5o"], int(old[:, 4].max()))
        acc["upr"] += int(up_r.sum()); acc["upg"] += int(up_g.sum())
        if up_r.any():
            i = int(np.argmax(dr))
            if int(dr[i]) > acc["uprm"]:
                acc["uprm"] = int(dr[i]); acc["ex"] = {"code": lo + i, "old_r5": int(old[i, 4]), "new_r5": int(new[i, T.F_R5]),
                                                     "gap": int(new[i, T.F_R5G]), "K": int(new[i, T.F_R5K]), "status": int(new[i, 0])}
        if up_g.any(): acc["upgm"] = max(acc["upgm"], int(dg.max()))
        acc["gmax"] = max(acc["gmax"], int(new[:, T.F_GMAX].max()))
        acc["st2"] += int((new[:, 0] == 2).sum()); acc["stm1"] += int((new[:, 0] == -1).sum()); acc["st0"] += int((new[:, 0] == 0).sum())
        acc["debmax"] = max(acc["debmax"], int(new[:, T.F_DEB].max()))
        acc["deb0"] += int((new[:, T.F_DEB] > 0).sum()); acc["deb10"] += int((new[:, T.F_DEB] > 10).sum())
        del new, old
    res["Q0"] = {"g25_max_new": acc["g25n"], "g25_max_old": acc["g25o"], "r5_max_new": acc["r5n"], "r5_max_old": acc["r5o"],
                 "r5_up_configs": acc["upr"], "g25_up_configs": acc["upg"], "r5_up_max": acc["uprm"], "g25_up_max": acc["upgm"],
                 "G_max_max": acc["gmax"],
                 "status": {"confirmed": acc["st2"], "edge_unconfirmed": acc["stm1"], "tmax": acc["st0"]},
                 "debris_front": {"max": acc["debmax"], "gt0": acc["deb0"], "gt10": acc["deb10"]}}
    if acc["ex"] is not None: res["Q0"]["r5_up_example"] = acc["ex"]
    # (R2) F1〜F8
    oldj = json.load(open(os.path.join(OLD, "judge.json"), encoding="utf-8"))["families"]
    res["families"] = {}
    for fam in FAMS:
        N = {}; O = {}; miss = [m for m in FS.MS if not os.path.exists(os.path.join(OUT, f"fam_{fam}_{m}.npz"))]
        if miss:
            for m in FS.MS:
                if m in miss: continue
                with np.load(os.path.join(OUT, f"fam_{fam}_{m}.npz")) as z: N[m] = z["out"]
                with np.load(os.path.join(OLD, f"fam_{fam}_{m}.npz")) as z: O[m] = z["out"]
            alln = np.concatenate([N[m] for m in N]); allo = np.concatenate([O[m] for m in O])
            res["families"][fam] = {"missing_m": miss, "judge5": "出せない（m = 16〜256 の段が欠ける）",
                "r5_max_new": int(alln[:, T.F_R5].max()), "r5_max_old": int(allo[:, 4].max()),
                "g25_max_new": int(alln[:, T.F_G25].max()), "g25_max_old": int(allo[:, 10].max()),
                "r5_up_configs": int((alln[:, T.F_R5] > allo[:, 4]).sum()), "runs": int(len(alln)),
                "status": {"confirmed": int((alln[:, 0] == 2).sum()), "edge_unconfirmed": int((alln[:, 0] == -1).sum()),
                           "tmax": int((alln[:, 0] == 0).sum())},
                "edge_unconfirmed_by_m": {str(m): int((N[m][:, 0] == -1).sum()) for m in N},
                "debris_front": {"max": int(alln[:, T.F_DEB].max()), "gt0": int((alln[:, T.F_DEB] > 0).sum())}}
            continue
        for m in FS.MS:
            with np.load(os.path.join(OUT, f"fam_{fam}_{m}.npz")) as z: N[m] = z["out"]
            with np.load(os.path.join(OLD, f"fam_{fam}_{m}.npz")) as z: O[m] = z["out"]
        alln = np.concatenate([N[m] for m in FS.MS]); allo = np.concatenate([O[m] for m in FS.MS])
        r = np.stack([N[m][:, T.F_R5] for m in MJ], 1); K = np.stack([N[m][:, T.F_R5K] for m in MJ], 1)
        G = np.stack([N[m][:, T.F_R5G] for m in MJ], 1)
        inc, a6, slope = _judge5(r, K, G)
        ro = np.stack([O[m][:, 4] for m in MJ], 1); Ko = np.stack([O[m][:, 6] for m in MJ], 1); Go = np.stack([O[m][:, 5] for m in MJ], 1)
        inco, a6o, slopeo = _judge5(ro, Ko, Go)
        res["families"][fam] = {
            "r5_max_new": int(alln[:, T.F_R5].max()), "r5_max_old": int(allo[:, 4].max()),
            "g25_max_new": int(alln[:, T.F_G25].max()), "g25_max_old": int(allo[:, 10].max()),
            "r5_up_configs": int((alln[:, T.F_R5] > allo[:, 4]).sum()), "runs": int(len(alln)),
            "stop_new": int(inc.sum()), "A2_new": int(a6.sum()), "stop_old_recomputed": int(inco.sum()), "A2_old_recomputed": int(a6o.sum()),
            "stop_old_judge": oldj[fam]["slope_gt5_stop"], "A2_old_judge": oldj[fam]["A2"],
            "max_slope_new": float(np.nanmax(slope)) if np.any(~np.isnan(slope)) else None,
            "max_slope_old": float(np.nanmax(slopeo)) if np.any(~np.isnan(slopeo)) else None,
            "same_stop_set": bool(np.array_equal(inc, inco)),
            "edge_unconfirmed_by_m": {str(m): int((N[m][:, 0] == -1).sum()) for m in FS.MS},
            "old_edge_by_m": {str(m): int((O[m][:, 0] == -1).sum()) for m in FS.MS},
            "status": {"confirmed": int((alln[:, 0] == 2).sum()), "edge_unconfirmed": int((alln[:, 0] == -1).sum()),
                       "tmax": int((alln[:, 0] == 0).sum())},
            "debris_front": {"max": int(alln[:, T.F_DEB].max()), "gt0": int((alln[:, T.F_DEB] > 0).sum()),
                             "gt10": int((alln[:, T.F_DEB] > 10).sum())}}
    json.dump(res, open(os.path.join(OUT, "report.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "check": sys.exit(0 if check() else 1)
    elif c == "run": run()
    elif c == "report": report()
