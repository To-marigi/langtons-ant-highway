"""paper4: generic finite checks for capture theorems of vertical line families (generalises dash_capture_proof.py).

Family C(m): initial black cells B(m); the ant starts at (0,0) facing north. Inserting two rows below a row Y
inside the pattern maps C(m) to C(m + step) (step = 2 for a solid line, 1 for the dashed line).
  vline:d   solid vertical line x = d, cells (d, y), y = -1..m-2          (step 2; F1 is d = 2)
  dash      dashed line x = -1, cells (-1, 2 + 2i), i < m                 (step 1; Theorem 4)

For one class (family, residue of m mod step... i.e. m0, m0 + step, ...) the checker proves capture for all m >= m0 in
the class by lemma I induction, plus direct certificates for every smaller m of the class:
  A  stages: maximal stretches with pos(t+P) = pos(t) + (0, +-2), same heading, P <= PMAX, >= 3 periods.
  B  lemma I (a): every step outside the stages, up to the end of the certificate period, reads rows outside the band.
  C  lemma I (c): for each stage, one period crossing Y satisfies lemma S (i), (iii) and the front rays avoid R.
  D  lemma I (b): at each stage start, the band is Delta-periodic (Delta = (0, 2)) on the whole x-range of the orbit.
  E  highway certificate (lemma S with J = infinity) on one 104-step period, 10 periods after the capture run starts:
     (i), (iii), all windows legal, Phi unvisited white non-initial-black, rays clear past every visited cell, every
     unread initial black and R.
  F  transfer of E to all m >= m0: every cell E looks at lies on one side of the band, and no ray cell with
     x inside the x-range of the orbit (+-1) enters the band or the far side.
Direct certificates (E) are checked for every m of the class from the smallest to m0 + 10*step.
Usage (repository root): python paper4/line_capture_proof.py vline:2 0      (family, residue)
                         python paper4/line_capture_proof.py all [list]     (vline:-60..60 or the given families,
                                                                             both residues; resumable JSONL)
                         python paper4/line_capture_proof.py far_right      (lemma R for d >= 30)
A legal run of 2000 is only a proxy for capture; when the certificate fails on it, the next run is tried.
Append mode: when m -> m + step only adds cells the orbit never reads and no certificate ray meets, the class is
proved without stages (t0 independent of m).
"""
import sys, os, json
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3")); sys.path.insert(0, os.path.join(ROOT, "paper4"))
from fragsearch import OUT  # noqa: E402
from fate_confirm import tables  # noqa: E402

DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
PMAX = 120
CERT_OFFSET = 10 * 104
M_TRY_MAX = 160
BAND_MIN = 12


def family(name):
    if name == "dash":
        return (lambda m: {(-1, 2 + 2 * i) for i in range(m)}), 1
    if name.startswith("vline:"):
        d = int(name.split(":")[1])
        return (lambda m: {(d, y) for y in range(-1, m - 1)}), 2
    raise ValueError(name)


def simulate(B, legal, want=(), run_len=2000, tmax=3_000_000, t_after=0):
    """rec[t] = (x, y, d, win_before, phase_before, color, legal_after). snaps[t] = state before the move at t.
    Returns at the first legal run of run_len that starts at or after t_after (its start is the third value)."""
    col = {z: 1 for z in B}; vis = set(); unread = set(B)
    x = y = d = 0; win = 0; lastv = 8; t = 0; rec = []; snaps = {}; want = set(want); cur = 0
    last_want = max(want, default=-1)
    while True:
        if t in want:
            snaps[t] = (dict(col), set(vis), set(unread), (x, y, d, win, min(t - lastv, 99)))
        c = col.get((x, y), 0); ph = min(t - lastv, 99); wb = win
        vis.add((x, y)); unread.discard((x, y))
        win = ((win << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        col[(x, y)] = 1 - c
        lg = True
        if t >= 9:
            if legal[win]:
                cur = t - lastv
            else:
                lastv = t; cur = 0; lg = False
        rec.append((x, y, d, wb, ph, c, lg))
        x += DX[d]; y += DY[d]; t += 1
        if cur >= run_len and t > last_want + 1 and lastv + 1 >= t_after:
            return rec, snaps, lastv + 1
        if t > tmax:
            raise RuntimeError("no capture run within tmax")


def state(snap, z):
    col, vis, unread, _ = snap
    return (col.get(z, 0), z in vis, z in unread)


def stages(rec, t_end):
    T = min(t_end, len(rec))
    found = []
    for P in range(1, PMAX + 1):
        t = 0
        while t < T - P:
            a, b = rec[t], rec[t + P]
            if b[0] == a[0] and abs(b[1] - a[1]) == 2 and b[2] == a[2]:
                dy = b[1] - a[1]; e = t
                while e < T - P and rec[e + P][0] == rec[e][0] and rec[e + P][1] - rec[e][1] == dy and rec[e + P][2] == rec[e][2]:
                    e += 1
                if e - t >= 3 * P:
                    found.append((P, dy, t, (e - t) // P))
                t = e + 1
            else:
                t += 1
    # keep non-overlapping stretches, longest first
    found.sort(key=lambda s: -s[0] * s[3])
    chosen = []; used = []
    for P, dy, a, n in found:
        e = a + n * P
        if all(e <= u0 or a >= u1 for u0, u1 in used):
            chosen.append((P, dy, a, n)); used.append((a, e))
    return sorted(chosen, key=lambda s: s[2])


def lemma_s_period(rec, snaps, a, P, rays=False):
    p = (rec[a + P][0] - rec[a][0], rec[a + P][1] - rec[a][1])
    R = {(rec[t][0], rec[t][1]) for t in range(a, a + P)}
    sa, sb = snaps[a], snaps[a + P]
    out = {"a": a, "P": P, "p": p, "R": len(R),
           "i": all(state(sb, (zx + p[0], zy + p[1])) == state(sa, (zx, zy)) for zx, zy in R),
           "iii": sa[3][2:] == sb[3][2:],
           "all_windows_legal": all(rec[t][6] for t in range(a, a + P))}
    if rays:
        Phi = {(zx + p[0], zy + p[1]) for zx, zy in R} - R
        col, vis, unread, _ = sa
        s = (p[0] // 2, p[1] // 2)
        known = set(vis) | set(unread) | set(col) | R
        far = max(s[0] * zx + s[1] * zy for zx, zy in known)
        blank = (0, False, False)
        ok = True; used = set(R) | {(zx + p[0], zy + p[1]) for zx, zy in R} | set(Phi); ray_cells = []
        for f in Phi:
            if state(sa, f) != blank:
                ok = False
            j = 1
            while True:
                z = (f[0] + j * p[0], f[1] + j * p[1]); used.add(z); ray_cells.append(z)
                if z in R or state(sa, z) != blank:
                    ok = False; break
                if s[0] * z[0] + s[1] * z[1] > far + 2:
                    break
                j += 1
        out.update({"Phi": len(Phi), "Phi_and_rays_clear": ok, "used": used, "ray_dir": p,
                    "core": set(R) | {(zx + p[0], zy + p[1]) for zx, zy in R} | set(Phi), "Phi_cells": sorted(Phi)})
        out["ok"] = out["i"] and out["iii"] and out["all_windows_legal"] and ok and abs(p[0]) == 2 and abs(p[1]) == 2
    return out


def certificate(B, legal, offsets=(10, 20, 40)):
    """Highway certificate on one 104-step period [a, a+104), a = t0 + k*104 + phase. The shape of one period's
    footprint depends on where the period starts (some phases leave holes along the drift, so that Phi would contain
    cells already visited); every phase 0..103 is tried for each k, the first that satisfies the corollary is used.
    A legal run of 2000 is only a proxy: a highway can later run into the line and break (found for d = -36, -35,
    -20, 17, 20). If no period of the run passes, the next run starting after it is tried (up to 4 times)."""
    last = None; t_after = 0; rec = snaps = None
    for retry in range(5):
        try:
            rec, _, t0 = simulate(B, legal, t_after=t_after, tmax=3_000_000 if retry == 0 else t_after + 600_000)
        except RuntimeError:
            break
        for k in offsets:
            base = t0 + k * 104
            rec, snaps, t0b = simulate(B, legal, want=set(range(base, base + 208)), t_after=t0)
            if t0b != t0:
                break         # the run starting at t0 breaks before this period: it was only a proxy, retry later
            for ph in range(104):
                a = base + ph
                c = lemma_s_period(rec, snaps, a, 104, rays=True)
                c["t0"] = t0; c["p0"] = rec[t0][:2]; c["unread_at_cert"] = len(snaps[a][2])
                c["offset_periods"] = k; c["phase"] = ph; c["proxy_retries"] = retry
                last = c
                if c["ok"]:
                    return c, rec, snaps
        t_after = t0 + 1
    return last, rec, snaps


def certificate_snap(B, legal, a, t_after=0):
    return simulate(B, legal, want=(a,), t_after=t_after)[1][a]


def append_mode(B, B_of, m0, legal, rec, cert, a_cert):
    """Families where the step m -> m + step only adds black cells the orbit never reads (before the end of the
    certificate period) and the certificate's rays never meet: then the orbit, t0 and the certificate are the same for
    every m >= m0 of the class. Checked: (1) B(m0 + step) - B(m0) and every later addition lie in one ray of cells
    (x = const, y increasing by 1) beyond every cell read up to a_cert + 104; (2) no Phi ray f + j p, j >= 1, meets that
    column at or beyond the first added row."""
    B2 = B_of(m0 + family_step_of(B, B_of, m0))
    added = sorted(set(B2) - set(B))
    xs = {z[0] for z in added}
    if len(xs) != 1:
        return False, {"why": "additions not in one column"}
    xc = xs.pop(); y_first = min(z[1] for z in added)
    read_col = [rec[t][1] for t in range(0, a_cert + 104) if rec[t][0] == xc]
    if read_col and max(read_col) >= y_first:
        return False, {"why": "orbit reads the column at or beyond the added rows", "max_row_read": max(read_col),
                       "y_first": y_first}
    px, py = cert["p"]
    for f in cert["Phi_cells"]:
        if px != 0 and (xc - f[0]) % px == 0:
            j = (xc - f[0]) // px
            if j >= 1 and f[1] + j * py >= y_first:
                return False, {"why": "a certificate ray meets the added column"}
    return True, {"m0": m0, "mode": "append", "t0": cert["t0"], "p0": cert["p0"], "drift": cert["p"],
                  "stages": [], "crossing_stages": [], "P_cross": 0, "column": xc, "y_first_added": y_first,
                  "max_row_read_in_column": max(read_col) if read_col else None,
                  "unread_at_cert": cert["unread_at_cert"], "proxy_retries": cert.get("proxy_retries")}


def family_step_of(B, B_of, m0):
    return STEP


def try_base(B_of, m0, legal):
    """Checks A-F at base m0. Returns (ok, report)."""
    B = B_of(m0)
    cert, _, _ = certificate(B, legal)
    if not cert["ok"]:
        return False, {"m0": m0, "fail": "certificate"}
    t0 = cert["t0"]
    a_cert = cert["a"]           # lemma I (a) is needed only up to the end of the certificate period
    rec, _, _ = simulate(B, legal, want=(a_cert + 104,), t_after=t0)
    ok_app, rep_app = append_mode(B, B_of, m0, legal, rec, cert, a_cert)
    if ok_app:
        return True, rep_app
    segs = stages(rec, t0)
    if not segs:
        return False, {"m0": m0, "fail": "no stages", "append": rep_app}
    covered = set()
    for P, dy, a, n in segs:
        covered.update(range(a, a + n * P))
    outside_rows = sorted({rec[t][1] for t in range(0, a_cert + 104) if t not in covered})
    ys_line = sorted(z[1] for z in B)
    # free rows inside the pattern
    gaps = []
    prev = None
    for y in outside_rows:
        if prev is not None and y - prev > 1:
            gaps.append((prev + 1, y - 1))
        prev = y
    gaps = [(g0 + 3, g1 - 3) for g0, g1 in gaps if g1 - g0 - 6 >= BAND_MIN]
    gaps = [(g0, g1) for g0, g1 in gaps if g0 > ys_line[0] + 2 and g1 < ys_line[-1] - 2]
    if not gaps:
        return False, {"m0": m0, "fail": "no free band", "outside_rows": [outside_rows[0], outside_rows[-1]]}
    yb0, yb1 = max(gaps, key=lambda g: g[1] - g[0])
    Y = (yb0 + yb1) // 2
    # one period of each stage that crosses Y; every stage must cross the band
    mids = []
    for P, dy, a, n in segs:
        rows = [rec[t][1] for t in range(a, a + n * P)]        # every row the stage reads, not only period starts
        if min(rows) > yb1 or max(rows) < yb0:
            continue          # stage reads no band row: it is not stretched by the insertion (still allowed)
        if not (min(rows) < yb0 and max(rows) > yb1):
            return False, {"m0": m0, "fail": "stage enters the band without crossing it"}
        j = min(range(n), key=lambda j: abs(rec[a + j * P][1] - Y))
        if j == 0 or j >= n - 1:
            return False, {"m0": m0, "fail": "stage crossing Y at its edge"}
        mids.append((P, dy, a + j * P, n))
    P_cross = sum(P for P, *_ in mids)
    want = {a for *_, a, _ in mids} | {a + P for P, _, a, _ in mids} | {a for _, _, a, _ in segs}
    rec2, snaps, _ = simulate(B, legal, want=want, t_after=t0)
    C = []
    for P, dy, a, n in mids:
        q = lemma_s_period(rec2, snaps, a, P)
        R = {(rec2[t][0], rec2[t][1]) for t in range(a, a + P)}
        Phi = {(zx, zy + dy) for zx, zy in R} - R
        q["front_rays_avoid_R"] = all((fx, fy + i * dy) not in R for fx, fy in Phi for i in range(1, 2 * (yb1 - yb0) + 400))
        q["R_rows"] = [min(z[1] for z in R), max(z[1] for z in R)]
        q["R_inside_band"] = yb0 <= q["R_rows"][0] and q["R_rows"][1] <= yb1
        C.append(q)
    C_ok = all(q["i"] and q["iii"] and q["front_rays_avoid_R"] and q["R_inside_band"] for q in C) and len(C) > 0
    xs_all = [r[0] for r in rec[:a_cert + 104]]
    xlo, xhi = min(xs_all) - 3, max(xs_all) + 3
    D = []
    for P, dy, a, n in segs:
        sa = snaps[a]
        bad = sum(1 for x in range(xlo, xhi + 1) for y in range(yb0, yb1 - 1) if state(sa, (x, y)) != state(sa, (x, y + 2)))
        D.append({"a": a, "violations": bad})
    D_ok = all(q["violations"] == 0 for q in D)
    # F: transfer of the certificate to every m = m0 + k*step. The certificate's own cells (R, R+p, Phi) must lie on one
    # side of the band (that side is identical or shifted as a whole by lemma I). Cells on the other side, and in the
    # band, move relative to the certificate as m grows, so each infinite ray f + j p must stay out of their x-range
    # [X0 - 1, X1 + 1] whenever it is in a row of the band or the other side.
    snapc = certificate_snap(B, legal, a_cert, t_after=t0)
    vis_c, unread_c = snapc[1], snapc[2]
    core = cert["core"]; cy = [z[1] for z in core]
    side = "above" if max(cy) < yb0 else ("below" if min(cy) > yb1 else None)
    F_ok = side is not None; F_detail = {}
    if F_ok:
        # band rows (periodic contents, stretched with m) and far rows (beyond the band) get separate x ranges
        def far_row(y):          # beyond the band, on the side opposite to the certificate
            return y > yb1 if side == "above" else y < yb0
        def band_row(y):
            return yb0 <= y <= yb1
        cells = vis_c | unread_c
        xb = [z[0] for z in cells if band_row(z[1])]; xo = [z[0] for z in cells if far_row(z[1])]
        Xb = (min(xb) - 1, max(xb) + 1) if xb else None
        Xo = (min(xo) - 1, max(xo) + 1) if xo else None
        X0 = min(v[0] for v in (Xb, Xo) if v); X1 = max(v[1] for v in (Xb, Xo) if v)
        px, py = cert["p"]
        def in_other_rows(y):
            return y >= yb0 if side == "above" else y <= yb1
        def clear(x, rng, px):
            # x moves monotonically by px per period from here on: the ray never meets rng
            return rng is None or (px > 0 and x > rng[1]) or (px < 0 and x < rng[0])
        for f in cert["Phi_cells"]:
            toward = (py > 0) if side == "above" else (py < 0)
            if toward:
                j = 1
                while not band_row(f[1] + j * py):
                    j += 1
                    assert j < 10 ** 6
                if not clear(f[0] + j * px, Xb, px):
                    F_ok = False
                while not far_row(f[1] + j * py):
                    j += 1
                    assert j < 10 ** 6
                if not clear(f[0] + j * px, Xo, px):   # entry x grows with m (more band rows), so base m0 is the worst
                    F_ok = False
            else:
                j = 1
                while in_other_rows(f[1] + j * py):
                    if X0 <= f[0] + j * px <= X1:
                        F_ok = False
                    j += 1
        F_detail = {"band_x_range": Xb, "far_x_range": Xo, "drift": [px, py]}
    rep = {"m0": m0, "t0": t0, "p0": cert["p0"], "drift": cert["p"], "stages": [(P, dy, n) for P, dy, _, n in segs],
           "band": [yb0, yb1], "Y": Y, "C": [{k: v for k, v in q.items()} for q in C], "C_ok": C_ok,
           "D_ok": D_ok, "D": D, "F_side": side, "F_ok": F_ok, "F_detail": F_detail, "cert_core_rows": [min(cy), max(cy)],
           "unread_at_cert": cert["unread_at_cert"], "P_cross": P_cross,
           "crossing_stages": [(P, dy, n) for P, dy, _, n in mids]}
    return C_ok and D_ok and F_ok, rep


def prove_class(name, residue, legal):
    global STEP
    B_of, step = family(name)
    STEP = step
    ms = [m for m in range(1, M_TRY_MAX + 1) if m % step == residue % step]
    base = None; tried = []
    for m0 in ms:
        if m0 < 8:
            continue
        ok, rep = try_base(B_of, m0, legal)
        print("  base", name, m0, ok, rep.get("fail"), flush=True)
        tried.append({k: rep.get(k) for k in ("m0", "fail", "C_ok", "D_ok", "F_ok")})
        if ok:
            base = rep; break
    if base is None:
        return {"family": name, "residue": residue, "proved": False, "tried": tried[-5:]}
    m0 = base["m0"]
    direct = {}
    for m in ms:
        if m > m0 + 10 * step:
            break
        c, _, _ = certificate(B_of(m), legal)
        direct[m] = {"ok": c["ok"], "t0": c["t0"], "p0": c["p0"], "drift": c["p"], "unread": c["unread_at_cert"],
                     "proxy_retries": c.get("proxy_retries"),
                     "offset_periods": c["offset_periods"], "phase": c["phase"]}
    direct_ok = all(v["ok"] for v in direct.values())
    # prediction test (not part of the proof; checks the induction against direct runs far beyond m0):
    # lemma I says each +step adds one period to every crossing stage, so t0(m0 + k*step) = t0(m0) + k*P_cross,
    # p0 moves by the same vector each step, and the drift is unchanged; the certificate must hold directly.
    t0b, p0b = base["t0"], base["p0"]; p0n = direct[m0 + step]["p0"]
    dp = (p0n[0] - p0b[0], p0n[1] - p0b[1])
    pred = {}
    for k in (1, 30, 100):
        m = m0 + k * step
        c, _, _ = certificate(B_of(m), legal)
        pred[m] = {"cert_ok": c["ok"], "t0_ok": c["t0"] == t0b + k * base["P_cross"],
                   "p0_ok": tuple(c["p0"]) == (p0b[0] + k * dp[0], p0b[1] + k * dp[1]),
                   "drift_ok": tuple(c["p"]) == tuple(base["drift"]), "t0": c["t0"]}
    pred_ok = all(all(v[x] for x in ("cert_ok", "t0_ok", "p0_ok", "drift_ok")) for v in pred.values())
    base.pop("C", None)
    return {"family": name, "residue": residue, "proved": direct_ok, "base": base, "direct_ok": direct_ok,
            "direct_fail": [m for m, v in direct.items() if not v["ok"]], "direct": direct, "bases_tried": len(tried),
            "prediction_ok": pred_ok, "prediction": pred, "dp0_per_step": dp}


def far_right(legal):
    """Lemma R (d >= 30): on the blank plane the orbit up to the end of the certificate period stays in x <= 29, the
    certificate holds, and every Phi ray starts at x < 30 and moves with px < 0. So for d >= 30 and every m the orbit
    never reads the line, equals the blank-plane orbit, and the same certificate holds (line cells are never on a ray)."""
    c, rec, sn = certificate(set(), legal)
    a = c["a"]
    xmax_orbit = max(rec[t][0] for t in range(a + 104))
    xmax_core = max(z[0] for z in c["core"])
    phi_xmax = max(f[0] for f in c["Phi_cells"])
    ok = c["ok"] and xmax_orbit <= 29 and xmax_core <= 29 and phi_xmax <= 29 and c["p"][0] < 0
    return {"ok": ok, "t0": c["t0"], "p0": c["p0"], "drift": c["p"], "a": a, "xmax_orbit": xmax_orbit,
            "xmax_core": xmax_core, "phi_xmax": phi_xmax}


def main():
    legal = tables()[0]
    if sys.argv[1] == "far_right":
        print(json.dumps(far_right(legal), default=str))
        return
    if sys.argv[1] == "all":
        tag = ("_" + sys.argv[2].replace(":", "").replace(",", "_").replace("-", "m")) if len(sys.argv) > 2 else ""
        outf = os.path.join(OUT, "line_capture_proof%s.jsonl" % tag)
        done = set()
        if os.path.exists(outf):
            for line in open(outf, encoding="utf-8"):
                r = json.loads(line); done.add((r["family"], r["residue"]))
        jobs = [(f"vline:{d}", r) for d in range(-60, 61) for r in (0, 1)]
        if len(sys.argv) > 2:
            jobs = [j for j in jobs if j[0] in sys.argv[2].split(",")]
        with open(outf, "a", encoding="utf-8") as f:
            for name, r in jobs:
                if (name, r) in done:
                    continue
                res = prove_class(name, r, legal)
                f.write(json.dumps(res, default=str) + "\n"); f.flush(); os.fsync(f.fileno())
                print(name, r, res["proved"], (res.get("base") or {}).get("m0"), res.get("prediction_ok"), flush=True)
    else:
        res = prove_class(sys.argv[1], int(sys.argv[2]), legal)
        print(json.dumps(res, default=str))


if __name__ == "__main__":
    main()
