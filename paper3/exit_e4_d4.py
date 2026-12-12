"""D4 check for the entrance-4 detour (draft paper3 §3.3; discrepancies D4, D24, D27). Exploratory, post hoc.

Selection as in exit_e4.py: entrance-4 target runs born before the stand-in capture, first extended mine at run step 77,
that cell never visited (white), reached length 114 (the detour of L§E4); traced are those that broke at length 165.
Each orbit is re-run on the CPU from its initial cells. Run step s is time t_birth + s (times start at 1), as in
exit_e4_trace.py.
For the cell read at step 166 (the break) the script lists
  * the run steps at which the ant visits it (visits before the run are not listed),
  * whether it is visited during the detour (steps 77..88),
  * where an ant that had followed the main path from step 77 on would be at step 166, and when that ant would visit the
    cell in steps 77..165,
  * the run steps at which the actual letters differ from the main path (23..166).
Usage (from the repository root): python paper3/exit_e4_d4.py <dir holding the exit npz files> [> paper3/exit_e4_d4.log]
Read-only: writes nothing but stdout.
"""
import sys, glob, collections
import numpy as np
sys.path.insert(0, '.')
from paper3.exit_rec import C_J, C_FMS, C_FMCLS, C_LEN114, C_TBIRTH, C_FINAL, ext_words

DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)


def cells_of(pop):
    if pop == 'sparse':
        cells = []
        for k in range(4):
            B = np.random.default_rng(4242 * 1000 + k).random((500, 401, 401)) < 0.01
            for b in B:
                yy, xx = np.nonzero(b); cells.append((xx - 200, yy - 200))
        return cells
    from paper3.exit_run import k6s
    return k6s()[2]


def trace(pop, d, ext):
    z = [np.load(f) for f in sorted(glob.glob(f'{d}/{pop}_*.npz'))]          # same order as exit_e4.py
    R = np.concatenate([q['rows'] for q in z]).astype(np.int64); O = np.concatenate([q['out'] for q in z])
    c = lambda X, k: X[:, 1 + k]
    pre = R[c(R, C_TBIRTH) <= O[R[:, 0], 1]]
    e = pre[(c(pre, C_J) == 4) & (c(pre, C_FMS) == 77) & (c(pre, C_FMCLS) == 2) & (c(pre, C_LEN114) == 114)]
    sel = e[c(e, C_FINAL) == 165]
    other = collections.Counter(c(e[c(e, C_FINAL) != 165], C_FINAL).tolist()).most_common(5)
    print(f'== {pop}: detour runs (entrance 4, first mine 77 on never-visited white, reached 114, before capture): {len(e)}; '
          f'final length 165: {len(sel)}; most common other final lengths: {other}')
    by_orbit = collections.defaultdict(list)
    for r in sel: by_orbit[int(r[0])].append(int(r[1 + C_TBIRTH]))
    cells = cells_of(pop)
    C = {k: collections.Counter() for k in ('visits', 'detour', 'same', 'mpstep', 'diff')}
    for i, tbs in by_orbit.items():
        g = {(int(x), int(y)): 1 for x, y in zip(*cells[i])}
        x = y = 0; dd = 0; pos = []; let = []; dirs = []
        for t in range(1, max(tbs) + 170):
            cc = g.get((x, y), 0); pos.append((x, y)); let.append(1 if cc == 0 else 0)
            dd = (dd + 1) & 3 if cc == 0 else (dd + 3) & 3
            g[(x, y)] = 1 - cc; dirs.append(dd); x += DX[dd]; y += DY[dd]
        visits = collections.defaultdict(list)
        for t, p in enumerate(pos, start=1): visits[p].append(t)
        for tb in tbs:
            cell = pos[tb + 166 - 1]
            inrun = tuple(t - tb for t in visits[cell] if tb < t <= tb + 166)
            C['visits'][inrun] += 1
            C['detour'][any(77 <= s <= 88 for s in inrun)] += 1
            px, py = pos[tb + 77 - 1]; pdir = dirs[tb + 77 - 2]; hits = []
            for st in range(77, 166):
                if (px, py) == cell: hits.append(st)
                pdir = (pdir + 1) & 3 if ext[4, st - 22] == 1 else (pdir + 3) & 3
                px += DX[pdir]; py += DY[pdir]
            C['same'][(px, py) == cell] += 1
            C['mpstep'][tuple(hits)] += 1
            C['diff'][tuple(s for s in range(23, 167) if let[tb + s - 1] != ext[4, s - 22])] += 1
    print(f'   traced runs {len(sel)} in {len(by_orbit)} orbits')
    print('   break cell visited during the detour (steps 77..88):', dict(C['detour']))
    print('   run steps at which the ant visits the break cell (pattern: runs):', dict(C['visits'].most_common(4)))
    print('   a main-path ant from step 77 on reads the same cell at step 166:', dict(C['same']))
    print('   steps in 77..165 at which that main-path ant visits the cell (pattern: runs):', dict(C['mpstep'].most_common(4)))
    print('   steps where the actual letters differ from the main path, 23..166 (pattern: runs):', dict(C['diff'].most_common(3)))


def main():
    d = sys.argv[1]; ext = ext_words()[2]
    for pop in ('sparse', 'k6s'): trace(pop, d, ext)


if __name__ == '__main__':
    main()
