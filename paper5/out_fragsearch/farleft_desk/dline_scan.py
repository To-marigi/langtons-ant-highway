# Desk scan: vertical solid line x = d, cells (d, y), y = -1..m-2; ant at (0,0) facing north.
# Per (d, m): capture-run start t0 (legal run 2000), start position, drift, V0 bounds,
# extension of EXTRA steps with no illegal window and no read of a cell visited before t0.
# Appends one JSON line per (d, m) to OUTF; resumes by skipping done pairs.
import sys, os, json
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")); sys.path.insert(0, os.path.join(ROOT, "paper5"))
sys.path.insert(0, ROOT); sys.path.insert(0, ROOT + "/paper3"); sys.path.insert(0, ROOT + "/paper4")
from fate_confirm import tables
legal = tables()[0]
DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
OUTF = sys.argv[1]
DS = [int(v) for v in sys.argv[2].split(",")]
MMAX = int(sys.argv[3]); EXTRA = 20000; TMAX = 3_000_000
done = set()
if os.path.exists(OUTF):
    for line in open(OUTF, encoding="utf-8"):
        try:
            r = json.loads(line); done.add((r["d"], r["m"]))
        except Exception:
            pass


def run(d, m):
    col = {(d, y): 1 for y in range(-1, m - 1)}
    vis = {}; x = y = h = 0; win = 0; lastv = 8; cur = 0; t = 0; path = []
    while True:
        c = col.get((x, y), 0)
        if (x, y) not in vis: vis[(x, y)] = t
        path.append((x, y))
        win = ((win << 1) | (1 if c == 0 else 0)) & 1023
        h = (h + 1) & 3 if c == 0 else (h + 3) & 3
        col[(x, y)] = 1 - c
        if t >= 9:
            if legal[win]: cur = t - lastv
            else: lastv = t; cur = 0
        x += DX[h]; y += DY[h]; t += 1
        if cur >= 2000: break
        if t > TMAX: return {"d": d, "m": m, "status": "no_capture_by_tmax"}
    t0 = lastv + 1
    V0 = [z for z, tv in vis.items() if tv < t0]
    unread = sum(1 for yy in range(-1, m - 1) if (d, yy) not in vis)
    V0s = set(V0)
    p_last = path[-1]; oldread = False; broke = False
    for _ in range(EXTRA):
        c = col.get((x, y), 0)
        if (x, y) in V0s: oldread = True
        win = ((win << 1) | (1 if c == 0 else 0)) & 1023
        h = (h + 1) & 3 if c == 0 else (h + 3) & 3
        col[(x, y)] = 1 - c
        if not legal[win]: broke = True; break
        x += DX[h]; y += DY[h]; t += 1
    xs = [z[0] for z in V0]; ys = [z[1] for z in V0]
    sgn = (1 if x > p_last[0] else -1, 1 if y > p_last[1] else -1)
    # how far behind the run start the visited set lies, along the drift direction
    front = max(sgn[0] * zx + sgn[1] * zy for zx, zy in V0)
    p0 = path[t0]
    return {"d": d, "m": m, "status": "ok", "t0": t0, "p0": p0, "drift": sgn, "unread": unread,
            "V0x": [min(xs), max(xs)], "V0y": [min(ys), max(ys)], "front_minus_p0": front - (sgn[0] * p0[0] + sgn[1] * p0[1]),
            "broke": broke, "old_read_after_proxy": oldread}


with open(OUTF, "a", encoding="utf-8") as f:
    for d in DS:
        for m in range(1, MMAX + 1):
            if (d, m) in done: continue
            r = run(d, m)
            f.write(json.dumps(r) + "\n"); f.flush(); os.fsync(f.fileno())
