"""Free-chain production run (PLAN.md rev 1). Usage: run_free.py W EPS [EPS ...]. Saves raw_w{W}_eps{EPS}.npz with 4 offsets,
and svac_w{W}.npz (vacuum entropy along the moving cut, offset-independent)."""
import sys, os, time, numpy as np
sys.path.insert(0,'/home/claude/gravity-from-entanglement/qnec/kick/step2')
from common import free_series, geometry, S_of
w=int(sys.argv[1]); eps_list=[float(x) for x in sys.argv[2:]]; v=1.0; OFF=(0,0.25,0.5,0.75)
t0,nst,x0,N=geometry(v,w); xc0=int(x0+v*t0+5*w)
f='svac_w%d.npz'%w
if not os.path.exists(f):
    H=-0.5*(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); ev,V=np.linalg.eigh(H); P0=V[:,:N//2]; Cv=P0@P0.T
    np.savez(f,Sv=np.array([S_of(Cv,np.arange(xc0-n,N)) for n in range(nst)]))
for eps in eps_list:
    g='raw_w%d_eps%+.2f.npz'%(w,eps)
    if os.path.exists(g): continue
    t=time.time(); out={}
    for i,o in enumerate(OFF):
        dS,Te,Tj=free_series(v,w,eps=eps,offset=o); out['dS%d'%i]=dS; out['Te%d'%i]=Te; out['Tj%d'%i]=Tj
    np.savez(g,**out); print('done',g,'%.0fs'%(time.time()-t),flush=True)
