"""E4 trace: actual letters of entrance-4 runs against the main path (3 earliest per case). Run from the repository root."""
import sys,glob,numpy as np; sys.path.insert(0,'.')
from paper3.exit_rec import *
ext=ext_words()[2]; DX=(0,1,0,-1); DY=(-1,0,1,0)
def cells_of(pop):
    if pop=='sparse':
        cells=[]
        for k in range(4):
            B=np.random.default_rng(4242*1000+k).random((500,401,401))<0.01
            for b in B: yy,xx=np.nonzero(b); cells.append((xx-200,yy-200))
        return cells
    from paper3.exit_run import s5,cells5
    cf,T=s5(); return [cells5(c) for c in cf]
for pop,sel in (('sparse','decoy'),('s5','mine77'),('s5','cap')):
    z=[np.load(f) for f in sorted(glob.glob(f'paper3/exit/{pop}_*.npz'),key=lambda f:int(f.split('_')[-1][:-4]))]
    R=np.concatenate([q['rows'] for q in z]).astype(np.int64); c=lambda X,k: X[:,1+k]
    m=(c(R,C_J)==4)
    if sel=='decoy': m&=(c(R,C_FMS)==77)&(c(R,C_LEN114)==114)
    if sel=='mine77': m&=(c(R,C_FMS)==77)
    if sel=='cap': m&=(c(R,C_FINAL)==LCAP)
    d=R[m]; d=d[np.argsort(c(d,C_T22))][:3]; cells=cells_of(pop)
    for r in d:
        i=r[0]; t22=r[1+C_T22]; tb=r[1+C_TBIRTH]; fin=r[1+C_FINAL]
        g={(int(x),int(y)):1 for x,y in zip(*cells[i])}
        x=y=0; dd=0; L=[]
        for t in range(1,tb+260):
            cc=g.get((x,y),0); L.append(1 if cc==0 else 0)
            dd=(dd+1)&3 if cc==0 else (dd+3)&3
            g[(x,y)]=1-cc; x+=DX[dd]; y+=DY[dd]
        act=''.join('R' if L[tb+s-1] else 'L' for s in range(23,250))
        mw=''.join('R' if ext[4,s-22] else 'L' for s in range(23,250))
        diff=[s for s in range(23,250) if act[s-23]!=mw[s-23]]
        print(f'{pop} {sel} orbit {i} birth {tb} final {fin}: first differing s {diff[:8]}  (n diff to 249 {len(diff)})'); print('   main   s=74..120:',mw[74-23:120-23]); print('   actual s=74..120:',act[74-23:120-23])
