"""Exact longest delays of all starts inside the n x n square (PREREG_box6_all.md, section 4.5).

usage: python table_box6.py n cap tail [folder of an earlier run of column 0 with a cap of 2,000,000]
Reads exit_*.json and stage2_*.jsonl of all n exit columns in the working folder, writes table_n{n}.json.

T = moves made before the period begins (community count) = transient - 1. The ant is turned to face
north, so a start is (place of the ant, colouring): n*n places, 2^(n*n) colourings each. Let the ant
walk until it first leaves the square, after e >= 1 moves, and turn the exit side to the top: this
gives one exit state (column, colouring). Going back from an exit state one move at a time, while the
ant is inside the square, gives every start that belongs to it, once. If T(exit state) > 0, then
T(start) = T(exit state) + e.

1. stay() goes back from all exit states and chooses a colour only when a cell is first read. It
   gives the longest stay E and counts the starts met at every place. No start is met twice, because
   the ant's way to its first exit is determined; so 2^(n*n) at every place means that none is missing.
2. Stage 1 lists every exit state that it has not certified after `cap` steps, and a certified one
   has T < cap. So every exit state with T >= cap is in the list, and stage 2 gives its exact T.
3. A start whose exit state is not in the list has T < cap + E. So the largest T found from the list
   is the exact maximum for a place if it is at least cap + E, and the number of starts with
   T >= tail is exact if tail >= cap + E.
4. Every maximum is run once more from the start itself, with ant_cpu.run_cells (the CPU program of
   the 11 x 11 census).
5. For n = 6 the table is compared with published numbers, and column 0 with its first run.
checks_1 belong to question 1 (does every start reach the highway?), checks_2 to question 2 (delays).
"""
import hashlib, json, os, sys
from collections import Counter
import numpy as np
from numba import njit
from ant_cpu import run_cells

STEPS, BOARD = 50_000_000, 16_384  # limits of stage 2, also used for the runs from the start

# Oliver Boersma, github.com/oliverboersma/langtons-ant-4x4, box5/README.md: OLIVER5[y][x], y north
OLIVER5 = {4: (231811, 218568, 273821, 231824, 233236), 3: (273820, 233230, 233231, 231817, 233223),
           2: (219673, 273822, 233232, 233233, 231823), 1: (273824, 233234, 231822, 273823, 233235),
           0: (351374, 218071, 234449, 233237, 273825)}
# The two places of the ant for which every 6 x 6 colouring has been published, (x, y) with y north.
# (3, 2): Mira's Ant, github.com/prestonericson7-lang/miras-ant, start 68782e4ee (rows from the top);
#         641 starts with 2^18 <= T < 2^19 and none above.
# (2, 2): whosedreams, github.com/elder-plinius/V3R1T4S pull request 613, slowest mask 40920836116.
KNOWN6 = {(3, 2): {"T": 385888, "tail": 641, "start": sum(1 << (5 - k // 6) * 6 + k % 6 for k in range(36) if 0x68782e4ee >> k & 1)},
          (2, 2): {"T": 375545, "tail": None, "start": 40920836116}}
# files of the first run of column 0 (PREREG_box6_exit0.md, 2026-12-25)
FIRST6 = {"exit_n6_c0.json": "a4ec3de0adc27042ce0801eb336e95cd681547ddc00e1dce7d1ad35cd1165b50",
          "chunkmax_n6_c0.npy": "e456558307c00ee024e56ee38bf0065768d5df9aa100a3a84ca3d5400870d3ee",
          "sample_n6_c0.npy": "3e385457936b81aba4975ff06c9070049d92f546a8532325341f2a5f76b0e28c"}


@njit
def turned(x, y, d, n):
    """Cell (x, y), y north, after the quarter turns that bring heading d (0 north, 1 east, ...) to north."""
    for _ in range(d):
        x, y = n - 1 - y, x
    return x, y


@njit
def stay(n, col):
    """All ways back from exit column col. Returns (ends, longest stay, starts met per place)."""
    DX = (0, 1, 0, -1); DY = (1, 0, -1, 0)
    N = n * n; b = np.full(N, 2, np.int64); met = np.zeros(N, np.int64)   # 2 = colour not chosen yet
    at = np.zeros(N, np.int64); second = np.zeros(N, np.bool_)            # chosen cells: moves at that time, both colours tried
    x = col; y = n; d = 0; e = 0; k = 0; ends = 0; longest = 0
    while True:
        qx = x - DX[d]; qy = y - DY[d]
        if 0 <= qx < n and 0 <= qy < n:
            c = b[qy * n + qx]
            if c == 2:
                at[k] = e; second[k] = False; k += 1; c = 0
        else:                                       # the ant came from outside: end of this way
            ends += 1; longest = max(longest, e)
            while True:
                if k == 0:
                    return ends, longest, met
                while e > at[k - 1]:                # an ordinary move takes back one step
                    i = y * n + x; o = b[i]; b[i] = 1 - o
                    d = (d + 3) & 3 if o else (d + 1) & 3
                    x += DX[d]; y += DY[d]; e -= 1
                if not second[k - 1]:
                    second[k - 1] = True; c = 1; break
                k -= 1; b[(y - DY[d]) * n + x - DX[d]] = 2
            qx = x - DX[d]; qy = y - DY[d]
        o = 1 - c; b[qy * n + qx] = o               # the cell has colour c now, so the ant read 1 - c
        d = (d + 1) & 3 if o else (d + 3) & 3
        x = qx; y = qy; e += 1
        u, v = turned(x, y, d, n); met[v * n + u] += 1 << (N - k)


@njit
def back(cfgs, T, n, col, tail, best, number, who):
    """Starts of the listed exit states of one column. Updates per place: best T; how many starts
    have it, how many have T >= tail; and (colouring, column, exit colouring, e) of the one with the highest number."""
    DX = (0, 1, 0, -1); DY = (1, 0, -1, 0)
    b = np.zeros(n * n, np.int64)
    for j in range(cfgs.size):
        for i in range(n * n):
            b[i] = (cfgs[j] >> i) & 1
        x = col; y = n; d = 0; e = 0
        while True:
            x -= DX[d]; y -= DY[d]
            if not (0 <= x < n and 0 <= y < n):
                break
            i = y * n + x; o = 1 - b[i]; b[i] = o
            d = (d + 1) & 3 if o else (d + 3) & 3
            e += 1
            u, v = turned(x, y, d, n); p = v * n + u; t = T[j] + e
            if t >= tail:
                number[p, 1] += 1
            if t >= best[p]:
                new = 0
                for i in range(n * n):
                    if b[i]:
                        u, v = turned(i % n, i // n, d, n); new |= 1 << (v * n + u)
                if t > best[p]:
                    best[p] = t; number[p, 0] = 0; who[p, 0] = -1
                number[p, 0] += 1
                if new > who[p, 0]:
                    who[p, 0] = new; who[p, 1] = col; who[p, 2] = cfgs[j]; who[p, 3] = e


def direct(cfg, n, p):
    """T of a start inside the square, run from the start itself; -1 if it is not certified."""
    xs = np.array([i % n - p % n for i in range(n * n) if cfg >> i & 1], np.int64)
    ys = np.array([p // n - i // n for i in range(n * n) if cfg >> i & 1], np.int64)
    r = run_cells(xs, ys, n - 1, STEPS, BOARD, 9)
    return int(r[5]) - 104 if r[0] == 1 else -1


def listed(n, col):
    """Exit states that stage 1 left open, with stage 2's results."""
    one = json.load(open(f"exit_n{n}_c{col}.json")); two = {}
    for line in open(f"stage2_n{n}_c{col}.jsonl"):
        try:
            r = json.loads(line)
        except ValueError:
            continue
        if (r["steps_limit"], r["board"]) == (STEPS, BOARD):
            two[r["cfg"]] = r
    assert sorted(two) == sorted(one["unresolved_cfgs"]) and len(two) == one["edge"] + one["cap"] == one["n_unresolved"]
    return one, two


def merged(folder, n, col):
    """Histogram, slowest start of every chunk and sample of a finished column, stages 1 and 2 together."""
    name = f"n{n}_c{col}"; one = json.load(open(os.path.join(folder, f"exit_{name}.json")))
    hist = Counter({int(b): k for b, k in one["log2_hist"].items()}); every = one["sample_every"]
    slow = [tuple(v) for v in np.load(os.path.join(folder, f"chunkmax_{name}.npy")).tolist()]
    sample = np.load(os.path.join(folder, f"sample_{name}.npy")).tolist(); two = {}
    for line in open(os.path.join(folder, f"stage2_{name}.jsonl")):
        if line.strip():
            r = json.loads(line); two[r["cfg"]] = r
    for c, r in two.items():
        if r["status"] == "certified":
            t = r["transient"]; i = c * one["nchunks"] // one["total"]
            hist[t.bit_length() - 1] += 1; slow[i] = max(slow[i], (t, c))
            if c % every == 0:
                sample[c // every] = [1, t]
    return one["nchunks"], every, dict(hist), slow, sample


def published(places):
    """The 6 x 6 table against published numbers: two places exactly, all places from below by the 5 x 5 table."""
    t = {(q["x"], q["y"]): q for q in places}
    return {"both published places agree": all(t[p]["T"] == k["T"] and k["tail"] in (None, t[p]["tail_starts"]) for p, k in KNOWN6.items()),
            "no place is below the 5 x 5 table": all(t[x + i, y + j]["T"] >= OLIVER5[y][x] for x in range(5) for y in range(5) for i in (0, 1) for j in (0, 1))}


def make(n, cap, tail, first=None):
    N = n * n; ends = 0; stays = []; met = np.zeros(N, np.int64)
    best = np.full(N, -1, np.int64); number = np.zeros((N, 2), np.int64); who = np.full((N, 4), -1, np.int64)
    sizes = []; open_ = 0; below = True
    for col in range(n):
        a, b, c = stay(n, col); ends += a; stays.append(b); met += c
        one, two = listed(n, col)
        below &= one["cap_steps"] == cap and one["certified"] + len(two) == 1 << N and one["max_transient"] - 1 < cap
        sizes.append(len(two)); open_ += sum(r["status"] != "certified" for r in two.values())
        good = [r for r in two.values() if r["status"] == "certified"]
        back(np.array([r["cfg"] for r in good], np.int64), np.array([r["transient"] - 1 for r in good], np.int64),
             n, col, tail, best, number, who)
    E = max(stays)
    checks_1 = {"every start is met exactly once": bool((met == 1 << N).all())}
    if n == 6 or first:
        checks_1["column 0 equals its first run"] = merged(".", n, 0) == merged(first, n, 0) and (
            n != 6 or all(hashlib.sha256(open(os.path.join(first, f), "rb").read()).hexdigest() == h for f, h in FIRST6.items()))
    checks_2 = {"the lists contain every exit state with T >= cap": bool(below),
                "every listed exit state is decided": open_ == 0,
                "every maximum is at least cap + longest stay": bool((best >= cap + E).all()),
                "tail >= cap + longest stay": tail >= cap + E,
                "every maximum is reached when run from the start": all(direct(int(who[p, 0]), n, p) == best[p] for p in range(N) if best[p] >= 0)}
    places = [{"x": p % n, "y": p // n, "T": int(best[p]), "starts": int(number[p, 0]), "colouring": int(who[p, 0]),
               "exit_column": int(who[p, 1]), "exit_colouring": int(who[p, 2]), "e": int(who[p, 3]), "tail_starts": int(number[p, 1])}
              for p in range(N)]
    if n == 6:
        checks_2.update(published(places))
    top = int(best.argmax())
    return {"n": n, "cap": cap, "tail": tail, "listed_per_column": sizes, "ends": ends, "longest_stay_per_column": stays,
            "starts_met": int(met.sum()), "longest_T": int(best[top]), "starts_with_longest_T": int(number[best == best[top], 0].sum()),
            "places": places, "checks_1": checks_1, "checks_2": checks_2, "valid_1": all(checks_1.values()), "valid_2": all(checks_1.values()) and all(checks_2.values())}


def rows(table):
    """The table as text, north at the top."""
    n = table["n"]; t = {(q["x"], q["y"]): q["T"] for q in table["places"]}
    return "\n".join(f"y={y} " + " ".join(f"{t[x, y]:>8,}" for x in range(n)) for y in reversed(range(n)))


if __name__ == "__main__":
    n, cap, tail = map(int, sys.argv[1:4])
    out = make(n, cap, tail, *sys.argv[4:5])
    with open(f"table_n{n}.json.tmp", "w") as f:
        json.dump(out, f); f.flush(); os.fsync(f.fileno())
    os.replace(f"table_n{n}.json.tmp", f"table_n{n}.json")
    print(json.dumps({k: v for k, v in out.items() if k != "places"})); print(rows(out), flush=True)
