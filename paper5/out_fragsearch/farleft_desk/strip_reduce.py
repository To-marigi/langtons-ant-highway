"""Strip reduction for the far-left line L(d, m).
At the first read of a line cell (t_hit, hit cell (d, hy)) the state restricted to the half-plane x - d <= XR is
  line cells (relative column 0, rows -a .. b-1 with a = hy + 1, b = m - 1 - hy)  +  a fixed trail fragment F
  + the ant (at the hit cell, heading h, window win, phase t - lastv).
Checks, per (d, m):
  (1) F, h, win, phase are the same for every d of a parity class (relative to the hit cell);
  (2) the true orbit from t_hit stays in x - d <= XR up to T_end (end of the certificate period, true capture);
  (3) the reduced configuration Q(a, b) (only line + F, everything else white), run from the same ant state,
      reproduces the true orbit (positions and legality, translated) on [t_hit, T_end].
Usage: python strip_reduce.py OUT.jsonl d1,d2,... m1,m2,...      (resumable)"""
import sys, os, json
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")); sys.path.insert(0, os.path.join(ROOT, "paper5"))
sys.path.insert(0, ROOT); sys.path.insert(0, ROOT + "/paper4")
_argv = list(sys.argv); sys.argv = ["x"]
import line_capture_proof as L  # noqa: E402
from fate_confirm import tables  # noqa: E402
sys.argv = _argv
legal = tables()[0]
DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
XR = int(os.environ.get("XR", "17"))


def run(col, x, y, h, win, lastv, t, T, B=None):
    """Plain orbit from a given state up to time T (exclusive). Returns positions, legal flags."""
    col = dict(col); pos = []; lg = []
    while t < T:
        c = col.get((x, y), 0)
        win = ((win << 1) | (1 if c == 0 else 0)) & 1023
        h = (h + 1) & 3 if c == 0 else (h + 3) & 3
        col[(x, y)] = 1 - c
        ok = True
        if t >= 9 and not legal[win]:
            lastv = t; ok = False
        pos.append((x, y)); lg.append(ok)
        x += DX[h]; y += DY[h]; t += 1
    return pos, lg


def run_full(col, vis, unread, x, y, h, win, lastv, t, T, want):
    """Same as run, in the record format of line_capture_proof (rec, snaps) so that its lemma_s_period can be
    applied to the reduced configuration. Times in rec/snaps are relative to the start t."""
    col = dict(col); vis = set(vis); unread = set(unread); rec = []; snaps = {}; t_start = t
    while t < T:
        if t - t_start in want:
            snaps[t - t_start] = (dict(col), set(vis), set(unread), (x, y, h, win, min(t - lastv, 99)))
        c = col.get((x, y), 0); ph = min(t - lastv, 99); wb = win
        vis.add((x, y)); unread.discard((x, y))
        win = ((win << 1) | (1 if c == 0 else 0)) & 1023
        h = (h + 1) & 3 if c == 0 else (h + 3) & 3
        col[(x, y)] = 1 - c
        ok = True
        if t >= 9 and not legal[win]:
            lastv = t; ok = False
        rec.append((x, y, h, wb, ph, c, ok))
        x += DX[h]; y += DY[h]; t += 1
    return rec, snaps


def state_at(B, T):
    col = {z: 1 for z in B}; x = y = h = 0; win = 0; lastv = 8; vis = set()
    for t in range(T):
        c = col.get((x, y), 0); vis.add((x, y))
        win = ((win << 1) | (1 if c == 0 else 0)) & 1023
        h = (h + 1) & 3 if c == 0 else (h + 3) & 3
        col[(x, y)] = 1 - c
        if t >= 9 and not legal[win]:
            lastv = t
        x += DX[h]; y += DY[h]
    return col, vis, x, y, h, win, lastv


def main():
    outf = sys.argv[1]; ds = [int(v) for v in sys.argv[2].split(",")]; ms = [int(v) for v in sys.argv[3].split(",")]
    done = set()
    if os.path.exists(outf):
        for line in open(outf, encoding="utf-8"):
            r = json.loads(line); done.add((r["d"], r["m"]))
    f = open(outf, "a", encoding="utf-8")
    for d in ds:
        for m in ms:
            if (d, m) in done:
                continue
            B = {(d, yy) for yy in range(-1, m - 1)}
            c, rec, _ = L.certificate(B, legal)
            T_end = c["a"] + 104
            th = next(t for t, q in enumerate(rec) if (q[0], q[1]) in B)
            col, vis, x, y, h, win, lastv = state_at(B, th)
            hy = y
            assert x == d
            # trail fragment in the half-plane x - d <= XR (not line cells), relative to the hit cell
            frag = sorted(((zx - d, zy - hy), col.get((zx, zy), 0)) for (zx, zy) in vis
                          if zx - d <= XR and (zx, zy) not in B)
            frag_line_touched = sorted((zx - d, zy - hy) for (zx, zy) in vis if (zx, zy) in B)
            stays = all(q[0] - d <= XR for q in rec[th:T_end])
            # reduced run
            a = hy + 1; b = m - 1 - hy
            Q = {(0, r): 1 for r in range(-a, b)}
            for (z, cz) in frag:
                Q[z] = cz
            for z in frag_line_touched:
                Q[z] = col.get((z[0] + d, z[1] + hy), 0)
            # the legality rule uses t >= 9; t_hit >> 9, so the reduced run keeps the true clock
            pos2, lg2 = run(Q, 0, 0, h, win, lastv, th, T_end)
            same = all(pos2[i] == (rec[th + i][0] - d, rec[th + i][1] - hy) and lg2[i] == rec[th + i][6]
                       for i in range(T_end - th))
            # certificate inside the reduced configuration (rays checked against Q's own cells only)
            ra = c["a"] - th
            vis_Q = {z for (z, _) in frag} | set(frag_line_touched)
            unread_Q = {z for z in Q if z[0] == 0 and -a <= z[1] < b} - set(frag_line_touched)
            recQ, snQ = run_full(Q, vis_Q, unread_Q, 0, 0, h, win, lastv, th, T_end + 1, {ra, ra + 104})
            cq = L.lemma_s_period(recQ, snQ, ra, 104, rays=True)
            Phi_true = sorted((fx - d, fy - hy) for fx, fy in c["Phi_cells"])
            q_ok = cq["ok"] and sorted(cq["Phi_cells"]) == Phi_true and tuple(cq["p"]) == tuple(c["p"])
            rays_left = c["p"][0] < 0 and max(fx for fx, _ in cq["Phi_cells"]) <= XR
            r = {"d": d, "m": m, "a": a, "b": b, "Q_cert_ok": q_ok, "rays_go_left_from_halfplane": rays_left, "t_hit": th, "T_end": T_end, "cert_ok": c["ok"],
                 "ant": [h, win, th - lastv], "frag_n": len(frag), "frag": frag if m == ms[0] else None,
                 "frag_key": hash(tuple(frag)) & 0xffffffff, "line_touched_before_hit": frag_line_touched,
                 "stays_in_halfplane": stays, "reduced_matches": same,
                 "post_xmax": max(q[0] - d for q in rec[th:T_end]),
                 "drift": list(c["p"]), "Phi_rel_rows": [min(fy for _, fy in cq["Phi_cells"]), max(fy for _, fy in cq["Phi_cells"])],
                 "Phi_rel_x": [min(fx for fx, _ in cq["Phi_cells"]), max(fx for fx, _ in cq["Phi_cells"])],
                 "frag_rows": [min(z[1] for z, _ in frag), max(z[1] for z, _ in frag)],
                 "frag_x": [min(z[0] for z, _ in frag), max(z[0] for z, _ in frag)]}
            f.write(json.dumps(r) + "\n"); f.flush(); os.fsync(f.fileno())
            print(d, m, a, b, c["ok"], stays, same, q_ok, rays_left, r["ant"], len(frag), flush=True)


if __name__ == "__main__":
    main()
