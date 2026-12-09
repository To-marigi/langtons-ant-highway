"""Replay the standard highway (all-white start, north-facing, Jillhewar frame: N=(0,1)) through
c untouched columns and check every block-entry boundary state is in the relaxed reachable set."""
import sys
from width_block import explore
c = int(sys.argv[1])
dirs = [(-1, 0), (0, 1), (1, 0), (0, -1)]  # N,E,S,W rotated by +90deg: (x,y)->(-y,x)
black = set(); x = y = 0; h = 0
pos = []
for step in range(60000):
    pos.append((x, y))
    if (x, y) in black:
        h = (h + 3) & 3; black.discard((x, y))
    else:
        h = (h + 1) & 3; black.add((x, y))
    x += dirs[h][0]; y += dirs[h][1]
pos.append((x, y))
tail = pos[15000:]
ts = [a + b for a, b in tail]
Tmin, Tmax = min(ts), max(ts)
assert True
print('drift per 104:', (pos[20104][0] - pos[20000][0], pos[20104][1] - pos[20000][1]), 'width', Tmax - Tmin)
W = Tmax - Tmin
assert W == 10, W
X0 = max(p[0] for p in pos[:15000]) + 6
cols = range(X0, X0 + c)
# replay with block bookkeeping
black = set(); x = y = 0; h = 0
entries = []
ext_visited = set()
prev = (x, y)
for step in range(60000):
    if (x, y) in black:
        h = (h + 3) & 3; black.discard((x, y))
    else:
        h = (h + 1) & 3; black.add((x, y))
    nx, ny = x + dirs[h][0], y + dirs[h][1]
    inside_new = X0 <= nx < X0 + c
    inside_old = X0 <= x < X0 + c
    if inside_new and not inside_old:
        side = 'L' if x < X0 else 'R'
        bits = 0
        for j in range(c):
            for tr in range(W + 1):
                cx = X0 + j; cy = Tmin + tr - cx
                if (cx, cy) in black:
                    bits |= 1 << (j * (W + 1) + tr)
        flags = 0
        for (ex, ey) in ext_visited:
            j = ex - X0; tr = ex + ey - Tmin
            flags |= 1 << (2 * j + (1 if tr == W else 0))
        entries.append((bits, flags, (side, nx + ny - Tmin)))
    if inside_new:
        tr = nx + ny - Tmin
        if tr in (0, W):
            ext_visited.add((nx, ny))
    x, y = nx, ny
print('block entries of the real highway:', len(entries), entries[:3])
r, seen = explore(W, c, max_states=5_000_000, keep=True)
print('relaxed states', r['boundary_states'], 'aborted', r['aborted'])
print('all real entries reachable:', all(e in seen for e in entries), sum(e in seen for e in entries), '/', len(entries))
