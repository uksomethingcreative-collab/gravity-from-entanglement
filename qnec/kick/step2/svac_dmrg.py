"""Vacuum entanglement profile along the moving cut, for the step-2 re-analysis. Usage: svac_dmrg.py DELTA W [chi]
Same DMRG settings and cut positions as tebd_kick.run (x0 from common.geometry)."""
import sys, numpy as np, time
sys.path.insert(0,'/home/claude/gravity-from-entanglement/qnec/kick'); sys.path.insert(0,'/home/claude/gravity-from-entanglement/qnec/kick/step2')
import common as C
from tenpy.models.xxz_chain import XXZChain
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
D=float(sys.argv[1]); w=int(sys.argv[2]); chi=int(sys.argv[3]) if len(sys.argv)>3 else 192
v=C.vel(D); t0g,nstg,x0,N=C.geometry(v,w); t0=3*w+10; xc0=int(x0+v*t0+5*w); nst=10*w//2+4
t=time.time()
M=XXZChain(dict(L=N,Jxx=1.,Jz=D,hz=0.,bc_MPS='finite',conserve='Sz')); psi=MPS.from_product_state(M.lat.mps_sites(),['up','down']*(N//2),bc='finite')
dmrg.run(psi,M,{'trunc_params':{'chi_max':chi,'svd_min':1e-12},'max_sweeps':20,'mixer':True,'max_E_err':1e-13})
Sb=psi.entanglement_entropy(); Sv=np.array([Sb[xc0-n-1] for n in range(nst)])
np.savez('/home/claude/gravity-from-entanglement/qnec/kick/step2/svac_D%+.2f_w%d.npz'%(D,w),Sv=Sv,Sbond=Sb,N=N,xc0=xc0)
print('D=%+.2f w=%d N=%d nst=%d done %.0fs'%(D,w,N,nst,time.time()-t))
