"""Desk check for the far-left line L(d, m): after the first read of a line cell (t_hit), does the ant stay in a
narrow strip near the line, and is the pre-collision content it reads the same (relative to the hit point) for all d?
Usage: python strip_check.py OUT.jsonl d1,d2,... MMAX     (resumable; appends one fsync'd line per (d, m))"""
import sys, os, json, hashlib
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")); sys.path.insert(0, os.path.join(ROOT, "paper5"))
sys.path.insert(0, ROOT); sys.path.insert(0, ROOT + "/paper4")
sys.argv_saved = list(sys.argv); sys.argv = ["x"]
import line_capture_proof as L  # noqa: E402
from fate_confirm import tables  # noqa: E402
sys.argv = sys.argv_saved
legal = tables()[0]
outf, ds = sys.argv[1], [int(x) for x in sys.argv[2].split(",")]
if sys.argv[3].startswith("b"):      # b-list: m = b - d - 26 (b = rows of the line at and below the hit row)
    BS = [int(x) for x in sys.argv[3][1:].split(",")]
    MS = lambda d: [b - d - 26 for b in BS]
else:
    MS = lambda d: list(range(1, int(sys.argv[3]) + 1))
done = set()
if os.path.exists(outf):
    for line in open(outf, encoding="utf-8"):
        r = json.loads(line); done.add((r["d"], r["m"]))
f = open(outf, "a", encoding="utf-8")
for d in ds:
    for m in MS(d):
        if (d, m) in done:
            continue
        B = {(d, y) for y in range(-1, m - 1)}
        r = {"d": d, "m": m}
        try:
            c, rec, sn = L.certificate(B, legal)
            a = c["a"]
            th = next((t for t, q in enumerate(rec[:a + 104]) if (q[0], q[1]) in B), None)
            r.update(ok=c["ok"], t0=c["t0"], p0=list(c["p0"]), drift=list(c["p"]), retries=c.get("proxy_retries"),
                     unread=c["unread_at_cert"])
            if th is None:
                r["hit"] = None
            else:
                hx, hy = rec[th][0], rec[th][1]
                pre = {}
                for t in range(th):
                    pre.setdefault((rec[t][0], rec[t][1]), t)
                post = rec[th:a + 104]
                xs = [q[0] - d for q in post]; ys = [q[1] - hy for q in post]
                old_read = sorted({(q[0] - d, q[1] - hy) for q in post if (q[0], q[1]) in pre})
                # pre-collision visited cells inside the post-collision box (relative to the hit point)
                x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
                box_pre = sorted({(x - d, y - hy) for (x, y) in pre if x0 <= x - d <= x1 and y0 <= y - hy <= y1})
                r.update(hit=[hx - d, hy], t_hit=th, post_x=[x0, x1], post_y=[y0, y1],
                         post_xabs_max=max(q[0] for q in post),
                         old_read_n=len(old_read),
                         old_read_hash=hashlib.md5(json.dumps(old_read).encode()).hexdigest()[:10],
                         box_pre_n=len(box_pre),
                         box_pre_hash=hashlib.md5(json.dumps(box_pre).encode()).hexdigest()[:10])
            r["status"] = "ok"
        except Exception as e:  # noqa: BLE001
            r["status"] = "error: %s" % e
        f.write(json.dumps(r) + "\n"); f.flush(); os.fsync(f.fileno())
