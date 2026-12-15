"""Independent recheck of line-farleft-notes.md (184382b), lemma U side, with a plain simulation (no line_capture_proof)."""
import sys, json
import os; sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")))
from fate_confirm import tables
legal = tables()[0]
DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
T = 40000
col = {}; x = y = h = 0; win = 0; lastv = 8
pos = []; hd = []; wn = []; viol = []
first_visit = {}; visits = {}
for t in range(T):
    c = col.get((x, y), 0)
    first_visit.setdefault((x, y), t); visits.setdefault((x, y), []).append(t)
    win = ((win << 1) | (1 if c == 0 else 0)) & 1023
    h = (h + 1) & 3 if c == 0 else (h + 3) & 3
    col[(x, y)] = 1 - c
    bad = t >= 9 and not legal[win]
    if bad:
        lastv = t
    pos.append((x, y)); hd.append(h); wn.append(win); viol.append(bad)
    x += DX[h]; y += DY[h]
out = {}
# t0: start of the first legal run reaching 2000
last = 8; t0 = None
for t in range(9, T):
    if viol[t]:
        last = t
    elif t - last >= 2000:
        t0 = last + 1; break
out["t0"] = t0
# earliest a with periodicity holding on [a, T-104) (consequence of the certificate at a*)
A = 10083
per_ok = all(pos[t + 104] == (pos[t][0] - 2, pos[t][1] + 2) and hd[t + 104] == hd[t] and wn[t + 104] == wn[t]
             for t in range(A, T - 104))
per_fail_before = [t for t in range(t0, A) if not (pos[t + 104] == (pos[t][0] - 2, pos[t][1] + 2) and hd[t + 104] == hd[t])]
out["periodic_from_a*_to_T"] = per_ok
out["last_nonperiodic_t_before_a*"] = per_fail_before[-1] if per_fail_before else None
V = set(pos[:A + 104])
out["visited_before_a*+104_x"] = [min(z[0] for z in V), max(z[0] for z in V)]
out["visited_before_a*+104_y"] = [min(z[1] for z in V), max(z[1] for z in V)]
out["violations_after_t0"] = sum(viol[t0:])


def t_hit(d):
    return next(t for t in range(T) if pos[t][0] == d)


def content(d, X, th):
    """visited cells with x <= d + X before th, relative to the hit point, with their colour at th"""
    hy = pos[th][1]; res = {}
    for z, vs in visits.items():
        if z[0] <= d + X:
            k = sum(1 for v in vs if v < th)
            if k:
                res[(z[0] - d, z[1] - hy)] = k & 1
    return res


def yout(d, X, th):
    hy = pos[th][1]
    return max(z[1] - hy for z, vs in visits.items() if z[0] > d + X and vs[0] < th)


for X, ds in ((17, range(-39, -152, -1)), (55, range(-77, -152, -1))):
    res = {"translate_fail": [], "hit_shift_fail": [], "state_fail": []}
    info = {}
    for d in ds:
        th = t_hit(d); info[d] = (th, pos[th][1], hd[th], wn[th], th - max(t for t in range(th) if viol[t]) if any(viol[:th]) else None)
    for d in ds:
        if d - 2 not in info:
            continue
        th, hy = info[d][0], info[d][1]; th2, hy2 = info[d - 2][0], info[d - 2][1]
        if th2 != th + 104 or hy2 != hy + 2:
            res["hit_shift_fail"].append(d)
        if info[d][2:4] != info[d - 2][2:4]:
            res["state_fail"].append(d)
        if content(d, X, th) != content(d - 2, X, th2):
            res["translate_fail"].append(d)
    # U': Y_out(d) <= Yhat(D) for d <= D (same parity), D = first d of each parity
    yo = {d: yout(d, X, info[d][0]) for d in ds}
    up = {}
    for D in list(ds)[:2]:
        yh = max(yo[D], 22 - info[D][1])
        up[D] = {"Yhat": yh, "violations": [d for d in ds if d <= D and (D - d) % 2 == 0 and yo[d] > yh]}
    sizes = {}
    for d in list(ds)[:2]:
        cnt = content(d, X, info[d][0])
        sizes[d] = {"n": len(cnt), "rows": [min(k[1] for k in cnt), max(k[1] for k in cnt)],
                    "x": [min(k[0] for k in cnt), max(k[0] for k in cnt)], "heading": info[d][2], "win": info[d][3],
                    "phase": info[d][4], "Y_out": yo[d]}
    out["X=%d" % X] = {"d_range": [list(ds)[0], list(ds)[-1]], **res, "Uprime": up, "first_two": sizes,
                       "Y_out_far": {d: yo[d] for d in (list(ds)[-2], list(ds)[-1])}}
print(json.dumps(out, indent=1, default=str))
