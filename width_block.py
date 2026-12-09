"""Relaxed block reachability for diagonal highways of transverse width W (after Jillhewar,
Lemma 9.6 / 9.8), written independently from the statement in the preprint.

Frame: drift normalised to (m,-m), t = x + y in {0..W}, longitudinal coordinate x.
Headings N=(0,1) E=(1,0) S=(0,-1) W=(-1,0); white -> R (clockwise), black -> L; flip; move.
Block: c consecutive columns, initially white; cell (j, t), j in [0,c).
Extremal cells (t=0 or t=W) may be entered at most once.
Start: eastward entry through the left boundary on line 2,4,...,W.
Each boundary state (colours, extremal flags, entry pose) is simulated literally until
  exit through left/right boundary, or attempt to revisit an extremal cell (rejection),
  or a repeated full in-block state (trapped).
Left exit -> all eastward returns 2..W (even). Right exit -> terminal, and all westward
returns 0..W-2 (even).
"""
import sys
from collections import deque, Counter

N_, E_, S_, W_ = 0, 1, 2, 3


def explore(Wd, c, max_states=10**7, keep=False):
    ncell = c * (Wd + 1)

    def bit(j, t):
        return j * (Wd + 1) + t

    def ext(j, t):  # extremal flag index
        return 2 * j + (1 if t == Wd else 0)

    east_labels = list(range(2, Wd + 1, 2))
    west_labels = list(range(0, Wd - 1, 2))
    start = [(0, 0, ('L', r)) for r in east_labels]
    seen = set(start)
    q = deque(start)
    stats = Counter()
    left_exit_labels = Counter(); right_exit_labels = Counter()
    max_visits = 0
    while q:
        bits, flags, (side, lab) = q.popleft()
        stats['states'] += 1
        if stats['states'] > max_states:
            stats['aborted'] = 1
            break
        if side == 'L':
            j, t, h = 0, lab, E_
        else:
            j, t, h = c - 1, lab, W_
        visited = set()
        visits = 0
        outcome = None
        while True:
            # arrival at (j,t); a visit is counted once the extremal once-entry check passes
            if t == 0 or t == Wd:
                f = 1 << ext(j, t)
                if flags & f:
                    outcome = ('reject',); break
                flags |= f
            visits += 1
            key = (bits, flags, j, t, h)
            if key in visited:
                outcome = ('trapped',); break
            visited.add(key)
            b = 1 << bit(j, t)
            black = bits & b
            h = (h + 3) & 3 if black else (h + 1) & 3
            bits ^= b
            if h == N_:
                t += 1
            elif h == S_:
                t -= 1
            elif h == E_:
                t += 1; j += 1
            else:
                t -= 1; j -= 1
            if t < 0 or t > Wd:
                outcome = ('strip',); break
            if j < 0:
                outcome = ('left', t); break
            if j >= c:
                outcome = ('right', t); break
        max_visits = max(max_visits, visits)
        kind = outcome[0]
        stats[kind] += 1
        if kind == 'left':
            left_exit_labels[outcome[1]] += 1
            for r in east_labels:
                st = (bits, flags, ('L', r))
                stats['returns'] += 1
                if st not in seen:
                    seen.add(st); q.append(st)
        elif kind == 'right':
            right_exit_labels[outcome[1]] += 1
            for r in west_labels:
                st = (bits, flags, ('R', r))
                stats['returns'] += 1
                if st not in seen:
                    seen.add(st); q.append(st)
    return {
        'W': Wd, 'c': c, 'boundary_states': stats['states'], 'returns': stats['returns'],
        'rejections': stats['reject'], 'trapped': stats['trapped'], 'strip': stats['strip'],
        'left_exits': dict(sorted(left_exit_labels.items())),
        'right_exits': sum(right_exit_labels.values()),
        'right_exit_labels': dict(sorted(right_exit_labels.items())),
        'max_visits_per_segment': max_visits, 'aborted': stats.get('aborted', 0),
    }, (seen if keep else None)


if __name__ == "__main__":
    Wd = int(sys.argv[1]); cs = [int(a) for a in sys.argv[2:]]
    for c in cs:
        r, _ = explore(Wd, c)
        print(r, flush=True)
