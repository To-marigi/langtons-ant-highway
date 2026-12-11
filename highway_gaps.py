"""Re-read gaps in the steady period-104 highway (PROOF_ARCH §1a): started on the empty plane,
run past the onset of the highway (t >= 12000) for 20 periods and tabulate, for every read, the time since the
previous read of the same cell (-1 = first visit)."""
from collections import Counter
import numpy as np
N = 400; g = np.zeros((N, N), np.uint8); last = np.full((N, N), -1, np.int64)
x = y = N // 2; d = 0; DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
gaps, turns = [], []
T0 = 12000; T1 = T0 + 104 * 20
for t in range(T1):
    c = g[y, x]
    if t >= T0:
        gaps.append(int(t - last[y, x]) if last[y, x] >= 0 else -1); turns.append('R' if c == 0 else 'L')
    d = (d + 1) & 3 if c == 0 else (d + 3) & 3
    g[y, x] ^= 1; last[y, x] = t; x += DX[d]; y += DY[d]
print("period-104 turn sequence from t = 12000:", all(turns[i] == turns[i + 104] for i in range(len(turns) - 104)))
cnt = Counter(gaps)
print("re-read gaps (gap: share of reads):", sorted((k, round(v / len(gaps), 4)) for k, v in cnt.items()))
print("104 present:", 104 in cnt, " 120 present:", 120 in cnt)
