"""paper5 material (placed in paper4/ like line_capture_proof.py): Q-version checker for the far-left vertical line
L(d, m), d << 0 (notes: paper4/line-farleft-notes.md, lemmas U, U', T).

Stage 1: the premises of lemma U computed from the blank orbit, and lemma T checked for single reduced
configurations Q_X(a, b). Stage 2: lemma I^2 (two bands, all a >= a0, b >= b0 of a parity class at once) checked at
a base Q(a0, b0) (try_base2), with a smallest-base search (search2), a prediction test and a cross-check against the
true line (true_check). Stage 3: the one-band edge families for b < b0 (try_base1, edges) and lemma N for b <= -1
(never_read). The finite d are in line_farleft_finite.py, the coverage check in line_farleft_cover.py.

Blank orbit: the earliest highway certificate a* (lemma_s_period with rays, phases from t0 on), the cells visited
before a* + 104 (x range, max row), the base column D of the class (the largest D of the given parity with
D + X <= xmin - 1, i.e. (U1)), t_hit(D), the trail F in the half-plane x <= D + X at t_hit(D) (relative to the hit
cell, colour; every cell of F is visited), the ant state s at t_hit(D) before reading the hit cell (heading on arrival,
window of the previous 10 reads, phase = min(t - last violation, 99)), Y_out(D) and Y_hat(D) = max(Y_out(D), ymax - h(D)).
Lemma U carries F, s to every d <= D of the same parity; a = -d - 26 + (hit row offset), computed here as h(d) + 1
with h(d) = h(D) + (D - d).

Q_X(a, b): the line (0, r), r = -a .. b - 1 (black, unread) + F + white; ant at the origin in state s. Legality is
checked from the first step (the real clock is far past 9). The capture run is found as in line_capture_proof
(first legal run of 2000, retried after a break); the certificate is the EARLIEST passing 104-step period from the
start of the run (k = 0, 1, 2, ... periods, all 104 phases), so that its footprint is as far left as possible.
Lemma T conditions:
  T2  the Q orbit stays in x <= X up to the end of the certificate period;
  T3  the certificate holds in Q (lemma_s_period with rays against Q's own cells) and Phi lies in x <= X;
  T4  (a) drift x < 0, or (b) drift y > 0 and every Phi row > Y_hat(D); drift (2, -2) is not covered.
Usage (repository root):
  python paper4/line_farleft_q.py setup E|O X                    blank-orbit premises
  python paper4/line_farleft_q.py one E|O X a b                  one Q(a, b), full report
  python paper4/line_farleft_q.py batch E|O X a0 a1 b0 b1 [tag]  resumable JSONL in out_fragsearch/
  python paper4/line_farleft_q.py base2 E|O X a0 b0              lemma I^2 at one base + prediction + true line
  python paper4/line_farleft_q.py edges E|O X b_lo b_hi step a_lo a_max [tag]
                                    edge families b < b0 (upper band only), resumable JSONL
  python paper4/line_farleft_q.py never_read                     lemma N (b <= -1: the line is never read)
  python paper4/line_farleft_q.py search2 E|O X bpar a_start b_start b_max
                                    smallest base of the class with b = bpar mod 2 (raise b0 at a_start, then
                                    lower a0); resumable JSONL in out_fragsearch/
Lemma I^2 checks at the base (try_base2): lemma T at the base; stages; bands U (above F, inside the line) and W (below
F and the origin, inside the line), rows at distance >= 3 from every row read outside the stages, width >= 12; per
band: stage classification, C, D; (I^2-3) crossing stages of one band read no row of the other; (I^2-4) the
certificate core in one of the three regions; (I^2-5) ray transfer per band (item F of line_capture_proof); T4 for
all (i, j): (T4-a) or the core not above U.
"""
import sys, os, json
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper4"))
import line_capture_proof as L  # noqa: E402
from fragsearch import OUT  # noqa: E402
from fate_confirm import tables  # noqa: E402

DX = L.DX; DY = L.DY
P = 104


def blank_setup(legal, parity, X):
    """parity: 'E' (even d) or 'O' (odd d)."""
    rec0, _, t0 = L.simulate(set(), legal)
    a_star = None
    for k in range(0, 5):
        base = t0 + k * P
        rec, snaps, _ = L.simulate(set(), legal, want=set(range(base, base + 2 * P)), t_after=0)
        for ph in range(P):
            c = L.lemma_s_period(rec, snaps, base + ph, P, rays=True)
            if c["ok"]:
                a_star = base + ph; cert = c; break
        if a_star is not None:
            break
    assert a_star is not None
    early = [(rec[t][0], rec[t][1]) for t in range(a_star + P)]
    xmin = min(z[0] for z in early); ymax = max(z[1] for z in early)
    D = xmin - 1 - X
    if (D % 2 == 0) != (parity == "E"):
        D -= 1
    assert D + X <= xmin - 1                                   # (U1) for D (and so for every d <= D)
    # first visit of column D: the blank orbit after a* is periodic, so it is reached; run far enough
    rec, _, _ = L.simulate(set(), legal, run_len=4000 + 104 * (-D))
    th = next(t for t, q in enumerate(rec) if q[0] == D)
    rec, snaps, _ = L.simulate(set(), legal, want=(th,), run_len=4000 + 104 * (-D))
    col, vis, unread, (x, y, h, win, ph) = snaps[th]
    assert (x, y) == (rec[th][0], rec[th][1]) and x == D
    hy = y
    F = sorted(((zx - D, zy - hy), col.get((zx, zy), 0)) for (zx, zy) in vis if zx - D <= X)
    yout = max(zy - hy for (zx, zy) in vis if zx - D > X)
    yhat = max(yout, ymax - hy)
    return {"parity": parity, "X": X, "t0": t0, "a_star": a_star, "a_star_phase": a_star - t0,
            "a_star_drift": list(cert["p"]), "early_x": [xmin, max(z[0] for z in early)],
            "early_ymax": ymax, "D": D, "t_hit_D": th, "h_D": hy, "a_D": hy + 1,
            "F": F, "F_n": len(F), "F_rows": [min(z[1] for z, _ in F), max(z[1] for z, _ in F)],
            "F_x": [min(z[0] for z, _ in F), max(z[0] for z, _ in F)],
            "s": [h, win, ph], "Y_out_D": yout, "Y_hat_D": yhat}


def q_simulate(Q0, vis0, unread0, s, legal, want=(), run_len=2000, tmax=600_000, t_after=-10 ** 9):
    """L.simulate for a reduced configuration: the ant starts at the origin in state s = (heading, window, phase);
    legality is checked from step 0. Same record format as L.simulate. The run in progress at the hit (its start
    is before step 0, at -phase + 1 or earlier) counts: when Q never violates, the capture run is that one (t0 < 0)."""
    col = dict(Q0); vis = set(vis0); unread = set(unread0)
    x = y = 0; d, win, ph0 = s; lastv = -ph0; t = 0; rec = []; snaps = {}; want = set(want)
    cur = t - lastv; last_want = max(want, default=-1)
    while True:
        if t in want:
            snaps[t] = (dict(col), set(vis), set(unread), (x, y, d, win, min(t - lastv, 99)))
        c = col.get((x, y), 0); ph = min(t - lastv, 99); wb = win
        vis.add((x, y)); unread.discard((x, y))
        win = ((win << 1) | (1 if c == 0 else 0)) & 1023
        d = (d + 1) & 3 if c == 0 else (d + 3) & 3
        col[(x, y)] = 1 - c
        lg = True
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


def q_config(setup, a, b):
    Q0 = {z: c for z, c in setup["F"]}
    vis0 = set(Q0)
    line = {(0, r) for r in range(-a, b)}
    assert not (line & vis0)
    for z in line:
        Q0[z] = 1
    return Q0, vis0, set(line)


def q_certificate(setup, a, b, legal, kmax=40):
    """Earliest passing period of the capture run (k = 0.. kmax periods after its start, all phases)."""
    Q0, vis0, un0 = q_config(setup, a, b)
    s = tuple(setup["s"]); t_after = -10 ** 9; last = None
    for retry in range(5):
        try:
            rec, _, t0 = q_simulate(Q0, vis0, un0, s, legal, t_after=t_after)
        except RuntimeError:
            break
        for k0 in range(0, kmax, 4):
            base = max(t0, 0) + k0 * P
            rec, snaps, t0b = q_simulate(Q0, vis0, un0, s, legal, want=set(range(base, base + 5 * P)), t_after=t0)
            if t0b != t0:
                break
            for a_ in range(base, base + 4 * P):
                c = L.lemma_s_period(rec, snaps, a_, P, rays=True)
                if c["ok"]:
                    c.update({"t0": t0, "a": a_, "k": (a_ - max(t0, 0)) // P, "phase": (a_ - max(t0, 0)) % P,
                              "proxy_retries": retry})
                    return c, rec
                last = c
        t_after = t0 + 1
    return None, None


def check_q(setup, a, b, legal):
    assert a >= setup["a_D"] and (a - setup["a_D"]) % 2 == 0, "a must come from a column d <= D of the class"
    X = setup["X"]; Yh = setup["Y_hat_D"]
    r = {"a": a, "b": b, "X": X, "parity": setup["parity"]}
    c, rec = q_certificate(setup, a, b, legal)
    if c is None:
        r.update({"ok": False, "fail": "no certificate in Q"}); return r
    T_end = c["a"] + P
    xs = [rec[t][0] for t in range(T_end)]
    px, py = c["p"]
    Phi = c["Phi_cells"]
    T2 = max(xs) <= X
    T3 = c["ok"] and max(fx for fx, _ in Phi) <= X
    T4a = px < 0
    T4b = py > 0 and min(fy for _, fy in Phi) > Yh
    r.update({"t0": c["t0"], "a_cert": c["a"], "k": c["k"], "phase": c["phase"], "proxy_retries": c["proxy_retries"],
              "drift": [px, py], "p0": list(rec[c["t0"]][:2]) if c["t0"] >= 0 else None,
              "xmax_before_cert": max(xs[:c["a"]]) if c["a"] else None, "xmax_to_end": max(xs),
              "Phi_x": [min(fx for fx, _ in Phi), max(fx for fx, _ in Phi)],
              "Phi_rows": [min(fy for _, fy in Phi), max(fy for _, fy in Phi)],
              "T2": T2, "T3": T3, "T4a": T4a, "T4b": T4b,
              "ok": T2 and T3 and (T4a or T4b)})
    if not r["ok"]:
        r["fail"] = "T2" if not T2 else ("T3" if not T3 else "T4 (drift %s)" % ([px, py],))
    return r


BAND_MIN = L.BAND_MIN


def _free_band(outside_rows, lo, hi):
    """Longest run of rows in [lo, hi] at distance >= 3 from every row read outside the stages; None if shorter
    than BAND_MIN."""
    bad = set()
    for y in outside_rows:
        bad.update(range(y - 3, y + 4))
    best = None; run0 = None
    for y in range(lo, hi + 2):
        if y <= hi and y not in bad:
            if run0 is None:
                run0 = y
        elif run0 is not None:
            if best is None or y - 1 - run0 > best[1] - best[0]:
                best = (run0, y - 1)
            run0 = None
    if best is None or best[1] - best[0] < BAND_MIN:
        return None
    return best


def _band_checks(name, band, segs, rec2, snaps, xlo, xhi, other_band):
    """Lemma I checks for one band: classify stages, C (one mid period per crossing stage), D (band periodicity
    at every stage start), and (I^2-3) crossing stages read no row of the other band."""
    yb0, yb1 = band; Y = (yb0 + yb1) // 2
    mids = []
    for P_, dy, a, n in segs:
        rows = [rec2[t][1] for t in range(a, a + n * P_)]
        if min(rows) > yb1 or max(rows) < yb0:
            continue
        if not (min(rows) < yb0 and max(rows) > yb1):
            return None, {"fail": f"{name}: stage enters the band without crossing it", "stage": (P_, dy, a, n)}
        if other_band and not (min(rows) > other_band[1] or max(rows) < other_band[0]):
            return None, {"fail": f"{name}: crossing stage reads the other band", "stage": (P_, dy, a, n)}
        j = min(range(n), key=lambda j: abs(rec2[a + j * P_][1] - Y))
        if j == 0 or j >= n - 1:
            return None, {"fail": f"{name}: stage crossing Y at its edge"}
        mids.append((P_, dy, a + j * P_, n))
    C = []
    for P_, dy, a, n in mids:
        q = L.lemma_s_period(rec2, snaps, a, P_)
        R = {(rec2[t][0], rec2[t][1]) for t in range(a, a + P_)}
        Phi = {(zx, zy + dy) for zx, zy in R} - R
        q["front_rays_avoid_R"] = all((fx, fy + i * dy) not in R for fx, fy in Phi
                                      for i in range(1, 2 * (yb1 - yb0) + 400))
        q["R_rows"] = [min(z[1] for z in R), max(z[1] for z in R)]
        q["R_inside_band"] = yb0 <= q["R_rows"][0] and q["R_rows"][1] <= yb1
        C.append({k: v for k, v in q.items()})
    C_ok = all(q["i"] and q["iii"] and q["front_rays_avoid_R"] and q["R_inside_band"] for q in C)
    D = []
    for P_, dy, a, n in segs:
        sa = snaps[a]
        bad = sum(1 for x in range(xlo, xhi + 1) for y in range(yb0, yb1 - 1)
                  if L.state(sa, (x, y)) != L.state(sa, (x, y + 2)))
        D.append({"a": a, "violations": bad})
    D_ok = all(q["violations"] == 0 for q in D)
    rep = {"band": [yb0, yb1], "Y": Y, "crossing_stages": [(P_, dy, n) for P_, dy, _, n in mids],
           "P_cross": sum(P_ for P_, *_ in mids), "C": C, "C_ok": C_ok, "D_ok": D_ok,
           "D_violations": sum(q["violations"] for q in D)}
    return C_ok and D_ok, rep


def _ray_transfer(band, side, cert, cells):
    """Item F of line_capture_proof for one band (the certificate core lies on `side` of the band)."""
    yb0, yb1 = band
    def far_row(y):
        return y > yb1 if side == "above" else y < yb0
    def band_row(y):
        return yb0 <= y <= yb1
    xb = [z[0] for z in cells if band_row(z[1])]; xo = [z[0] for z in cells if far_row(z[1])]
    Xb = (min(xb) - 1, max(xb) + 1) if xb else None
    Xo = (min(xo) - 1, max(xo) + 1) if xo else None
    rngs = [v for v in (Xb, Xo) if v]
    X0 = min(v[0] for v in rngs) if rngs else None; X1 = max(v[1] for v in rngs) if rngs else None
    px, py = cert["p"]
    def clear(x, rng):
        return rng is None or (px > 0 and x > rng[1]) or (px < 0 and x < rng[0])
    ok = True
    for f in cert["Phi_cells"]:
        toward = (py > 0) if side == "above" else (py < 0)
        if toward:
            j = 1
            while not band_row(f[1] + j * py):
                j += 1
                assert j < 10 ** 6
            if not clear(f[0] + j * px, Xb):
                ok = False
            while not far_row(f[1] + j * py):
                j += 1
                assert j < 10 ** 6
            if not clear(f[0] + j * px, Xo):
                ok = False
        elif X0 is not None:
            # moving away from the band: the ray only meets rows on the core's own side, which do not move relative
            # to the core; nothing to check beyond the core's side (cells there are fixed and checked by T3)
            pass
    return ok, {"band_x_range": Xb, "far_x_range": Xo}


def try_base2(setup, a0, b0, legal):
    """Lemma I^2 checks at the base Q(a0, b0): two bands U (above F, inside the line) and W (below F and the
    origin, inside the line). Returns (ok, report)."""
    F_top = setup["F_rows"][0]; F_bot = max(setup["F_rows"][1], 0)
    r = {"a0": a0, "b0": b0, "parity": setup["parity"], "X": setup["X"]}
    base = check_q(setup, a0, b0, legal)
    r["base"] = base
    if not base["ok"]:
        r.update({"ok": False, "fail": "lemma T at the base: " + base.get("fail", "")}); return False, r
    t0 = base["t0"]; a_cert = base["a_cert"]; T_end = a_cert + P
    if t0 <= 0:
        r.update({"ok": False, "fail": "capture run starts before the hit (no stages)"}); return False, r
    Q0, vis0, un0 = q_config(setup, a0, b0); s = tuple(setup["s"])
    rec, _, _ = q_simulate(Q0, vis0, un0, s, legal, want=(T_end,), t_after=t0)
    segs = L.stages(rec, t0)
    covered = set()
    for P_, dy, a, n in segs:
        covered.update(range(a, a + n * P_))
    outside_rows = sorted({rec[t][1] for t in range(T_end) if t not in covered})
    U = _free_band(outside_rows, -a0 + 3, F_top - 3)
    W = _free_band(outside_rows, F_bot + 3, b0 - 1 - 3)
    r.update({"stages": [(P_, dy, n) for P_, dy, _, n in segs], "U": U, "W": W,
              "outside_rows": [outside_rows[0], outside_rows[-1]] if outside_rows else None})
    if U is None or W is None:
        r.update({"ok": False, "fail": "no free band " + ("U" if U is None else "W")}); return False, r
    want = {a for _, _, a, _ in segs}
    for P_, dy, a, n in segs:
        want.update(a + j * P_ for j in range(n + 1))
    rec2, snaps, _ = q_simulate(Q0, vis0, un0, s, legal, want=want, t_after=t0)
    xs_all = [q[0] for q in rec2[:T_end]]
    xlo, xhi = min(xs_all) - 3, max(xs_all) + 3
    okU, repU = _band_checks("U", U, segs, rec2, snaps, xlo, xhi, W)
    okW, repW = _band_checks("W", W, segs, rec2, snaps, xlo, xhi, U)
    r.update({"band_U": repU, "band_W": repW})
    if okU is None or okW is None:
        r.update({"ok": False, "fail": (repU if okU is None else repW)["fail"]}); return False, r
    # certificate transfer (I^2-4, I^2-5)
    c, _ = q_certificate(setup, a0, b0, legal)
    assert c["a"] == a_cert
    core_rows = [z[1] for z in c["core"]]
    region = ("above U" if max(core_rows) < U[0] else
              "between" if min(core_rows) > U[1] and max(core_rows) < W[0] else
              "below W" if min(core_rows) > W[1] else None)
    r["core_region"] = region; r["core_rows"] = [min(core_rows), max(core_rows)]
    if region is None:
        r.update({"ok": False, "fail": "certificate core meets a band"}); return False, r
    snapc = q_simulate(Q0, vis0, un0, s, legal, want=(a_cert,), t_after=t0)[1][a_cert]
    cells = snapc[1] | snapc[2]
    sideU = "above" if region == "above U" else "below"
    sideW = "below" if region == "below W" else "above"
    fU, dU = _ray_transfer(U, sideU, c, cells)
    fW, dW = _ray_transfer(W, sideW, c, cells)
    # T4 for every (i, j): (T4-a) is invariant; (T4-b) holds if the core does not move up (region not "above U")
    T4_all = base["T4a"] or region != "above U"
    r.update({"F_U": fU, "F_W": fW, "F_detail": {"U": dU, "W": dW}, "T4_all": T4_all,
              "P_U": repU["P_cross"], "P_W": repW["P_cross"], "t0": t0})
    r["ok"] = okU and okW and fU and fW and T4_all
    if not r["ok"]:
        r["fail"] = ", ".join(k for k, v in (("U", okU), ("W", okW), ("F_U", fU), ("F_W", fW), ("T4", T4_all)) if not v)
    return r["ok"], r


def predict_test(setup, rep, legal, ijs=((1, 0), (0, 1), (1, 1), (3, 2), (2, 5), (10, 10))):
    """t0(a0 + 2i, b0 + 2j) = t0 + i P_U + j P_W, by direct Q runs (not part of the proof)."""
    out = []
    for i, j in ijs:
        q = check_q(setup, rep["a0"] + 2 * i, rep["b0"] + 2 * j, legal)
        pred = rep["t0"] + i * rep["P_U"] + j * rep["P_W"]
        out.append({"i": i, "j": j, "t0": q.get("t0"), "pred": pred, "ok_T": q["ok"], "match": q.get("t0") == pred})
    return out


def true_check(setup, a, b, t0_Q, drift_Q, legal):
    """The true line L(d, m) (d = d_of(a), m = a + b) with line_capture_proof.certificate: capture time and drift
    must be t_hit(d) + t0_Q and drift_Q (not part of the proof; a cross-check of the reduction)."""
    d = d_of(setup, a); m = a + b
    B = {(d, y) for y in range(-1, m - 1)}
    c, _, _ = L.certificate(B, legal)
    th = setup["t_hit_D"] + 52 * (setup["D"] - d)
    return {"d": d, "m": m, "true_ok": bool(c and c["ok"]), "true_t0": c["t0"] if c else None,
            "pred_t0": th + t0_Q, "true_drift": list(c["p"]) if c else None,
            "match": bool(c) and c["t0"] == th + t0_Q and list(c["p"]) == list(drift_Q)}


def search2(S, bpar, a_start, b_start, b_max, outf, legal):
    """Smallest base: phase 1 raises b0 at a0 = a_start; phase 2 lowers a0 at that b0. Resumable JSONL."""
    done = {}
    if os.path.exists(outf):
        with open(outf, "rb") as f:
            raw = f.read()
        keep = raw[:raw.rfind(b"\n") + 1]
        if len(keep) != len(raw):
            with open(outf, "wb") as f:
                f.write(keep); f.flush(); os.fsync(f.fileno())
        for line in keep.decode("utf-8").splitlines():
            q = json.loads(line); done[(q["a0"], q["b0"])] = q
    f = open(outf, "a", encoding="utf-8")
    def attempt(a0, b0):
        if (a0, b0) not in done:
            ok, rep = try_base2(S, a0, b0, legal)
            slim = {k: rep.get(k) for k in ("a0", "b0", "ok", "fail", "U", "W", "core_region", "P_U", "P_W", "t0")}
            f.write(json.dumps(slim) + "\n"); f.flush(); os.fsync(f.fileno())
            done[(a0, b0)] = slim
            print(slim, flush=True)
        return done[(a0, b0)]["ok"]
    b0 = b_start
    if b0 % 2 != bpar:
        b0 += 1
    while b0 <= b_max and not attempt(a_start, b0):
        b0 += 2
    if b0 > b_max:
        return None
    a0 = a_start
    for a in range(S["a_D"] + ((a_start - S["a_D"]) % 2), a_start, 2):
        if attempt(a, b0):
            a0 = a; break
    return a0, b0



def never_read(legal):
    """Lemma N (b <= -1): the blank orbit visits a column d <= -22 only at rows c - d, c in C(d mod 2), where C(e) is the
    set of x + y over the positions of one certificate period [a*, a* + 104) with x = e (mod 2). Reason: for t >= a* the
    orbit satisfies pos(t + 104) = pos(t) + (-2, 2) (lemma S-infinity at a*), every position of the period has x >= d,
    and every position before a* has x > d; so a visit to column d is pos(s) + k(-2, 2) with x(s) - 2k = d, at row
    y(s) + x(s) - d. With h(d) = -d - 27 (the first visit) and min C = -28, the topmost visited row is h(d) - 1:
    L(d, m) never reads its line iff m - 2 < h(d) - 1, i.e. b = m - 1 - h(d) <= -1. Then the orbit equals the blank
    orbit forever, which is the highway from t0 = 9985 on."""
    rec0, _, t0 = L.simulate(set(), legal)
    a = None
    for k in range(0, 5):
        base = t0 + k * P
        rec, snaps, _ = L.simulate(set(), legal, want=set(range(base, base + 2 * P)), t_after=0)
        for ph in range(P):
            c = L.lemma_s_period(rec, snaps, base + ph, P, rays=True)
            if c["ok"]:
                a = base + ph; break
        if a is not None:
            break
    per = [(rec[t][0], rec[t][1]) for t in range(a, a + P)]
    before = [rec[t][0] for t in range(a)]
    C = {e: sorted({x + y for x, y in per if (x - e) % 2 == 0}) for e in (0, 1)}
    # first visit of column d: the visit times are s + 104 (x(s) - d) / 2 over the period positions s with x(s) = d
    # (mod 2); the earliest is the one minimising s + 52 x(s), a fixed s* per parity, at row x(s*) + y(s*) - d
    first_c = {}
    for e in (0, 1):
        cand = [(t + 52 * rec[t][0], rec[t][0] + rec[t][1]) for t in range(a, a + P) if (rec[t][0] - e) % 2 == 0]
        best = min(c[0] for c in cand)
        first_c[e] = sorted({c[1] for c in cand if c[0] == best})
    xmin_per = min(x for x, _ in per); xmin_before = min(before)
    # first visit of column d (for the h(d) formula), checked on d = -22 .. -200 by direct simulation
    recL, _, _ = L.simulate(set(), legal, run_len=4000 + 104 * 100)
    first = {}
    for t, q in enumerate(recL):
        if q[0] not in first:
            first[q[0]] = q[1]
    h_ok = all(first[d] == -d - 27 for d in range(-22, -201, -1))
    rows_ok = all(min(r[1] for r in recL if r[0] == d) == -d - 28 for d in range(-22, -150, -1))
    return {"a_star": a, "t0": t0, "xmin_period": xmin_per, "xmin_before_a_star": xmin_before,
            "Cmin": {e: C[e][0] for e in C}, "Cmax": {e: C[e][-1] for e in C}, "first_visit_c": first_c,
            "h_formula_ok_d_-22_-200": h_ok, "top_row_is_h_minus_1_d_-22_-149": rows_ok,
            "ok": xmin_per >= -21 and xmin_before >= -21 and C[0][0] == -28 and C[1][0] == -28
                  and first_c == {0: [-27], 1: [-27]} and h_ok}


def try_base1(setup, a0, b, legal):
    """One-band version of lemma I^2 (lemma I in the upper band U only) for the edge family Q(a, b), a >= a0, b fixed:
    lemma T at the base, stages, band U above F inside the line, stage classification, C, D, certificate core above
    or below U, ray transfer for U, T4 for every a ((T4-a) or the core not above U)."""
    assert a0 >= setup["a_D"] and (a0 - setup["a_D"]) % 2 == 0
    F_top = setup["F_rows"][0]
    r = {"a0": a0, "b": b, "parity": setup["parity"], "X": setup["X"]}
    base = check_q(setup, a0, b, legal)
    r["base"] = {k: base.get(k) for k in ("ok", "fail", "t0", "drift", "T4a", "T4b")}
    if not base["ok"]:
        r.update({"ok": False, "fail": "lemma T at the base: " + base.get("fail", "")}); return False, r
    t0 = base["t0"]; a_cert = base["a_cert"]; T_end = a_cert + P
    Q0, vis0, un0 = q_config(setup, a0, b); s = tuple(setup["s"])
    if t0 > 0:
        rec, _, _ = q_simulate(Q0, vis0, un0, s, legal, want=(T_end,), t_after=t0)
        segs = L.stages(rec, t0)
    else:
        rec, _, _ = q_simulate(Q0, vis0, un0, s, legal, want=(T_end,))
        segs = []
    covered = set()
    for P_, dy, a, n in segs:
        covered.update(range(a, a + n * P_))
    outside_rows = sorted({rec[t][1] for t in range(T_end) if t not in covered})
    U = _free_band(outside_rows, -a0 + 3, F_top - 3)
    r.update({"stages": [(P_, dy, n) for P_, dy, _, n in segs], "U": U})
    if U is None:
        r.update({"ok": False, "fail": "no free band U"}); return False, r
    want = {a for _, _, a, _ in segs}
    for P_, dy, a, n in segs:
        want.update(a + j * P_ for j in range(n + 1))
    rec2, snaps, _ = q_simulate(Q0, vis0, un0, s, legal, want=want, t_after=t0 if t0 > 0 else -10 ** 9)
    xs_all = [q[0] for q in rec2[:T_end]]
    xlo, xhi = min(xs_all) - 3, max(xs_all) + 3
    okU, repU = _band_checks("U", U, segs, rec2, snaps, xlo, xhi, None)
    r["band_U"] = {k: v for k, v in repU.items() if k != "C"}
    if okU is None:
        r.update({"ok": False, "fail": repU["fail"]}); return False, r
    c, _ = q_certificate(setup, a0, b, legal)
    assert c["a"] == a_cert
    core_rows = [z[1] for z in c["core"]]
    region = "above U" if max(core_rows) < U[0] else ("below U" if min(core_rows) > U[1] else None)
    r["core_region"] = region; r["core_rows"] = [min(core_rows), max(core_rows)]
    if region is None:
        r.update({"ok": False, "fail": "certificate core meets the band"}); return False, r
    snapc = q_simulate(Q0, vis0, un0, s, legal, want=(a_cert,), t_after=t0 if t0 > 0 else -10 ** 9)[1][a_cert]
    fU, dU = _ray_transfer(U, "above" if region == "above U" else "below", c, snapc[1] | snapc[2])
    T4_all = base["T4a"] or region != "above U"
    r.update({"F_U": fU, "F_detail": dU, "T4_all": T4_all, "P_U": repU["P_cross"], "t0": t0})
    r["ok"] = okU and fU and T4_all
    if not r["ok"]:
        r["fail"] = ", ".join(k for k, v in (("U", okU), ("F_U", fU), ("T4", T4_all)) if not v)
    return r["ok"], r


def edges(S, b_list, a_lo, a_max, outf, legal):
    """Edge families b < b0: for each b, the smallest a0(b) >= a_lo (same parity as a_D) where try_base1 passes
    (all a >= a0(b)); for a_lo <= a < a0(b) the single pairs are checked with lemma T (check_q). One JSON line per b,
    resumable. A prediction test t0(a0(b) + 2i, b) = t0 + i P_U is run for i = 1, 5."""
    done = set()
    if os.path.exists(outf):
        with open(outf, "rb") as f:
            raw = f.read()
        keep = raw[:raw.rfind(b"\n") + 1]
        if len(keep) != len(raw):
            with open(outf, "wb") as f:
                f.write(keep); f.flush(); os.fsync(f.fileno())
        for line in keep.decode("utf-8").splitlines():
            done.add(json.loads(line)["b"])
    if (a_lo - S["a_D"]) % 2:
        a_lo += 1
    with open(outf, "a", encoding="utf-8") as f:
        for b in b_list:
            if b in done:
                continue
            rec = {"b": b, "parity": S["parity"], "X": S["X"], "a_lo": a_lo}
            a0b = None; fails = []
            for a in range(a_lo, a_max + 1, 2):
                ok, rep = try_base1(S, a, b, legal)
                if ok:
                    a0b = a; rec["base"] = {k: rep.get(k) for k in ("U", "core_region", "P_U", "t0", "stages")}
                    rec["base"]["drift"] = rep["base"]["drift"]
                    break
                fails.append((a, rep.get("fail")))
            rec["a0b"] = a0b; rec["base_fails"] = fails[-6:]
            singles = []
            for a in range(a_lo, a0b if a0b is not None else a_max + 1, 2):
                q = check_q(S, a, b, legal)
                singles.append({"a": a, "d": d_of(S, a), "ok": q["ok"], "fail": q.get("fail")})
            rec["singles"] = singles
            if a0b is not None:
                pr = []
                for i in (1, 5):
                    q = check_q(S, a0b + 2 * i, b, legal)
                    pr.append({"i": i, "t0": q.get("t0"), "pred": rec["base"]["t0"] + i * rec["base"]["P_U"],
                               "ok_T": q["ok"]})
                rec["prediction"] = pr
                rec["prediction_ok"] = all(x["t0"] == x["pred"] and x["ok_T"] for x in pr)
            rec["ok"] = a0b is not None and all(x["ok"] for x in singles) and rec.get("prediction_ok", False)
            f.write(json.dumps(rec, default=str) + "\n"); f.flush(); os.fsync(f.fileno())
            print(b, a0b, rec["ok"], [x["a"] for x in singles if not x["ok"]], rec.get("prediction_ok"), flush=True)

def d_of(setup, a):
    """column d whose hit gives this a (lemma U: h(d) = h(D) + (D - d))."""
    return setup["D"] - (a - setup["a_D"])


def main():
    legal = tables()[0]
    cmd = sys.argv[1]
    if cmd == "never_read":
        print(json.dumps(never_read(legal), indent=1)); return
    parity = sys.argv[2]; X = int(sys.argv[3])
    S = blank_setup(legal, parity, X)
    if cmd == "setup":
        print(json.dumps({k: v for k, v in S.items() if k != "F"}, indent=1)); return
    if cmd == "one":
        a, b = int(sys.argv[4]), int(sys.argv[5])
        r = check_q(S, a, b, legal); r["d"] = d_of(S, a); r["m"] = a + b
        print(json.dumps(r, indent=1)); return
    if cmd == "base2":
        a0, b0 = int(sys.argv[4]), int(sys.argv[5])
        ok, rep = try_base2(S, a0, b0, legal)
        if ok:
            rep["prediction"] = predict_test(S, rep, legal)
            rep["true_L"] = []
            for i, j in ((0, 0), (1, 2), (3, 1)):
                q = check_q(S, a0 + 2 * i, b0 + 2 * j, legal)
                rep["true_L"].append(dict(true_check(S, a0 + 2 * i, b0 + 2 * j, q["t0"], q["drift"], legal), i=i, j=j))
        print(json.dumps(rep, indent=1, default=str)); return
    if cmd == "search2":
        bpar, a_start, b_start, b_max = (int(v) for v in sys.argv[4:8])
        outf = os.path.join(OUT, f"line_farleft_q_{parity}{X}_search2_b{bpar}.jsonl")
        print(json.dumps({"base": search2(S, bpar, a_start, b_start, b_max, outf, legal)})); return
    if cmd == "edges":
        b_lo, b_hi, step, a_lo, a_max = (int(v) for v in sys.argv[4:9])
        tag = sys.argv[9] if len(sys.argv) > 9 else "edges"
        outf = os.path.join(OUT, f"line_farleft_q_{parity}{X}_{tag}.jsonl")
        edges(S, list(range(b_lo, b_hi + 1, step)), a_lo, a_max, outf, legal); return
    if cmd == "batch":
        a0, a1, b0, b1 = (int(v) for v in sys.argv[4:8])
        tag = sys.argv[8] if len(sys.argv) > 8 else "batch"
        outf = os.path.join(OUT, f"line_farleft_q_{parity}{X}_{tag}.jsonl")
        done = set()
        if os.path.exists(outf):
            with open(outf, "rb") as f:
                raw = f.read()
            keep = raw[:raw.rfind(b"\n") + 1]          # a torn last line from a kill is cut off; that pair is redone
            if len(keep) != len(raw):
                with open(outf, "wb") as f:
                    f.write(keep); f.flush(); os.fsync(f.fileno())
            for line in keep.decode("utf-8").splitlines():
                q = json.loads(line); done.add((q["a"], q["b"]))
        with open(outf, "a", encoding="utf-8") as f:
            for a in range(a0, a1 + 1):
                if a < S["a_D"] or (a - S["a_D"]) % 2:
                    continue
                for b in range(b0, b1 + 1):
                    if (a, b) in done:
                        continue
                    r = check_q(S, a, b, legal); r["d"] = d_of(S, a); r["m"] = a + b
                    f.write(json.dumps(r) + "\n"); f.flush(); os.fsync(f.fileno())
                    print(a, b, r["ok"], r.get("fail", ""), r.get("drift"), r.get("t0"), flush=True)
        return
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
