import sys, os
ROOT = sys.argv[1]
os.environ["T2S_OUT"] = sys.argv[2]
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "paper3")); sys.path.insert(0, os.path.join(ROOT, "paper4"))
import numpy as np
import t2spread as TS, t2search as T
js = [int(a) for a in sys.argv[3:]]
pts = [(-399, -372), (-600, -579), (-200, -217)]
cells = [np.array([(px - 20*j, -(py - 20*j)) for px, py in pts], np.int64) for j in js]
o2, S, EP = TS.evalS(cells)
for i, j in enumerate(js):
    print("j", j, "status", o2[i, T.F_STATUS], "V", o2[i, T.F_V], "Gmax", o2[i, T.F_GMAX], "narr", o2[i, T.F_NA],
          "nEp", S[i, TS.S_NE], "open", S[i, TS.S_OPEN], "Amax", S[i, TS.S_AM], "Nmax", S[i, TS.S_NM], "Vmax", S[i, TS.S_VM])
    for e in TS._tab(EP, S, i):
        if e[3] > 500: print("   ep(s,e,ty,V,A,N,RS,RB)", e)
