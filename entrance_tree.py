"""Exact enumeration (no sampling): for each frozen entrance (G 15, B 9; PREREG_fate.md), the tree of continuations
from step 22 to length 114, using only the rule and the legal windows.

Relative time rel = t - lastv; the word starts at rel -8; the entrance is the 30 letters at rel -8..21 (steps 1..21 are
the run). The ant's path is rebuilt from the letters (start at the origin facing north at rel -8; R = white read = turn
right). A read at rel s >= 22 is
  internal : the cell was visited at some rel >= -8; its colour is fixed by the letter of that visit (R -> now black),
             so the letter is forced (= 1 - previous letter);
  external : the cell was not visited since rel -8 (visited before the word, or never); its colour is free -> branch.
A letter whose window (10 letters ending at s) is illegal ends the branch: failure at step s (length s - 1).
A branch whose windows are legal up to s = 114 reaches length 114.

Per entrance we report: the entrance's self-consistency (internal reads inside the entrance agree with the rule),
the success paths (letter words) with their external reads (step, required letter), the failure leaves (step, forced or
external), and two reference probabilities: p_half (each external colour a fair coin, independently per cell) and
the outcome when every external cell is white (a fresh plane).
"""
import json, sys
import numpy as np
from fate_confirm import tables

DX = (0, 1, 0, -1); DY = (-1, 0, 1, 0)
LMAX = 114


def letters(code, n=30):
    return [(code >> (n - 1 - i)) & 1 for i in range(n)]


def analyse(code, legal):
    ent = letters(code)
    last = {}; x = y = d = 0; cd = 0; incons = []
    for i, l in enumerate(ent):                         # rel = i - 8
        p = (x, y)
        if p in last and 1 - last[p] != l: incons.append(i - 8)
        last[p] = l
        cd = ((cd << 1) | l) & 1023
        if i >= 9 and not legal[cd]: incons.append(("illegal window", i - 8))
        d = (d + 1) & 3 if l == 1 else (d + 3) & 3
        x += DX[d]; y += DY[d]
    succ = []; fails = []
    stats = {"nodes": 0}

    def dfs(s, x, y, d, cd, ext, word):
        stats["nodes"] += 1
        if s > LMAX:
            succ.append((list(ext), "".join("R" if c else "L" for c in word))); return
        p = (x, y)
        if p in last:
            opts = [1 - last[p]]; kind = "int"
        else:
            opts = [1, 0]; kind = "ext"
        for l in opts:
            c2 = ((cd << 1) | l) & 1023
            if not legal[c2]:
                fails.append((s, kind, l)); continue
            old = last.get(p); last[p] = l
            d2 = (d + 1) & 3 if l == 1 else (d + 3) & 3
            if kind == "ext": ext.append((s, "R" if l else "L"))
            word.append(l)
            dfs(s + 1, x + DX[d2], y + DY[d2], d2, c2, ext, word)
            word.pop()
            if kind == "ext": ext.pop()
            if old is None: del last[p]
            else: last[p] = old

    dfs(22, x, y, d, cd, [], [])
    p_half = sum(0.5 ** len(e) for e, _ in succ)
    white = any(all(c == "R" for _, c in e) for e, _ in succ)
    # failure leaves: forced (internal) vs external-with-the-other-colour
    fz = {"forced": sorted({s for s, k, _ in fails if k == "int"}), "external": sorted({s for s, k, _ in fails if k == "ext"})}
    return dict(inconsistent=incons, n_success_paths=len(succ), nodes=stats["nodes"], p_half=p_half,
                white_plane_reaches_114=white,
                success=[{"external": e, "n_external": len(e), "word_22_114": w} for e, w in succ],
                fail_steps=fz, n_fail_leaves=len(fails))


if __name__ == "__main__":
    legal, good, bad, known = tables()
    out = {}
    for cls, arr in (("G", good), ("B", bad)):
        for c in arr:
            e = "".join("R" if b else "L" for b in letters(int(c)))
            r = analyse(int(c), legal); out[f"{cls} {e}"] = r
            ext_steps = [s for p in r["success"] for s, _ in p["external"]]
            print(f"{cls} {e}: consistent {not r['inconsistent']}, nodes {r['nodes']}, success paths {r['n_success_paths']}, "
                  f"p_half {r['p_half']:.4f}, white plane -> 114: {r['white_plane_reaches_114']}")
            for p in r["success"][:4]:
                print(f"     external reads on a success path ({p['n_external']}): {p['external']}")
            print(f"     failure steps: forced {r['fail_steps']['forced'][:12]}{'...' if len(r['fail_steps']['forced']) > 12 else ''}; "
                  f"external {r['fail_steps']['external'][:12]}{'...' if len(r['fail_steps']['external']) > 12 else ''}")
    json.dump(out, open("entrance_tree.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
