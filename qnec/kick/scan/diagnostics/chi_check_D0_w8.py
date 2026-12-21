import sys,time,numpy as np,warnings; warnings.filterwarnings('ignore')
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'))
import tebd_kick as TK, free_open as FO
from tenpy.models.xxz_chain import XXZChain
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg,tebd
chi=int(sys.argv[1]); N,w,x0,t0,xc0=264,8,112,34,186; t=time.time()
H,ev,V,P0=FO.setup(N); Cv=P0@P0.conj().T
f=np.exp(-((np.arange(N-1)+.5)-x0)**2/(2*w**2))
A=-0.5*(np.diag(f,1)+np.diag(f,-1)); ea,Va=np.linalg.eigh(A); Phi=(Va*np.exp(-1j*ea))@Va.T@P0
def ex(tt):
    Pt=V@(np.exp(-1j*ev*tt)[:,None]*(V.T@Phi)); return Pt@Pt.conj().T
cuts=np.arange(130,200)
SS=lambda C:np.array([FO.S_of(C,np.arange(c,N)) for c in cuts]); EE=lambda C:-np.real(np.diag(C,1))
base=dict(L=N,Jxx=1.,Jz=0.,hz=0.,bc_MPS='finite',conserve='Sz'); M=XXZChain(base)
psi=MPS.from_product_state(M.lat.mps_sites(),['up','down']*(N//2),bc='finite')
info=dmrg.run(psi,M,{'trunc_params':{'chi_max':chi,'svd_min':1e-12},'max_sweeps':20,'mixer':True,'max_E_err':1e-13})
def cmp(l,ps,C,dS0=None):
    s=ps.entanglement_entropy()[cuts-1]-SS(C); e=(M.bond_energies(ps)-EE(C))[cuts-1]
    print(l,"max|dS| %.2e max|de| %.2e  S-err 2nd-diff(step2) %.2e"%(abs(s).max(),abs(e).max(),abs((s[4:]-2*s[2:-2]+s[:-4])/16).max()),"%.0fs"%(time.time()-t),flush=True)
print("chi",chi,"E err",info['E']-ev[:N//2].sum()); cmp("vacuum",psi,Cv)
tp={'order':4,'trunc_params':{'chi_max':chi,'svd_min':1e-12}}
vac=psi.copy(); ph=psi.copy()
eng=tebd.TEBDEngine(ph,XXZChain(dict(base,Jxx=f,Jz=0*f)),dict(tp,dt=.05,N_steps=20)); eng.run(); print("kick trunc",eng.trunc_err.eps); cmp("t=0",ph,ex(0))
e1=tebd.TEBDEngine(ph,M,dict(tp,dt=.2,N_steps=85))
for k in (17,34): e1.run(); print("cumulative trunc",e1.trunc_err.eps); cmp("t=%d"%k,ph,ex(k))
