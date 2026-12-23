"""Step 2 (pre-registered): interacting QNEC kick test with TeNPy on an open XXZ chain.
Ground state (DMRG) -> kick U = exp(-i eps sum_b f_b h_b) (TEBD under the bond-modulated Hamiltonian for time eps) ->
evolve under H; sample every 1/v (v = Luttinger velocity) while the cut moves one bond left (null direction).
dS = S(bond) - S_vac(bond); T_kk from the filtered vacuum-subtracted bond energy ('e'), and energy current ('j', XXZ: i[h_b,h_{b+1}]),
'mix' = (e + j/v)/2. Delta = 0 must reproduce free_open.py (same geometry, same estimators)."""
import numpy as np, sys, time, warnings, itertools
warnings.filterwarnings('ignore')
from tenpy.models.xxz_chain import XXZChain
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg, tebd
def vel(D): return np.pi*np.sqrt(1-D**2)/(2*np.arccos(D))
P={'I':np.eye(2),'X':np.array([[0,1],[1,0]])/2,'Y':np.array([[0,-1j],[1j,0]])/2,'Z':np.diag([.5,-.5])}
def hbond(D): return np.kron(P['X'],P['X'])+np.kron(P['Y'],P['Y'])+D*np.kron(P['Z'],P['Z'])
def current_terms(D):
    h=hbond(D); I2=np.eye(2); A=np.kron(h,I2); B=np.kron(I2,h); Jm=1j*(A@B-B@A)
    Q={'Id':np.eye(2),'Sz':np.diag([.5,-.5]),'Sp':np.array([[0,1],[0,0]]),'Sm':np.array([[0,0],[1,0]])}   # Sz-conserving basis
    names={k:k for k in Q}; terms=[]
    for a,b,c in itertools.product(Q,repeat=3):
        O=np.kron(np.kron(Q[a],Q[b]),Q[c]); nrm=np.trace(O.conj().T@O).real
        if nrm==0: continue
        co=np.trace(O.conj().T@Jm)/nrm
        if abs(co)>1e-12: terms.append((co,[(names[a],0),(names[b],1),(names[c],2)]))
    return terms
def run(N,D,w,eps=1.0,chi=64,dt_per=4,diffsteps=(1,2),verbose=True,x0=None,return_raw=False,tebd_dt=0.2,ckpt=None,ckpt_every=4):
    # ckpt: file path. If given, the state and the samples so far are pickled every ckpt_every samples (and after the
    # kick + t0 evolution), and a run with the same path resumes from the last save. Each sample starts a fresh TEBD
    # engine, so a resumed run does exactly the same arithmetic as an uninterrupted one. (Added 23 Dec 2026.)
    import pickle, os
    v=vel(D); x0=N//3 if x0 is None else x0; t0=3*w+10; xc0=int(x0+v*t0+5*w); nst=10*w//2+4
    base=dict(L=N,Jxx=1.,Jz=D,hz=0.,bc_MPS='finite',conserve='Sz')
    M=XXZChain(base); sites=M.lat.mps_sites()
    psi=MPS.from_product_state(sites,['up','down']*(N//2),bc='finite')
    dmrg.run(psi,M,{'trunc_params':{'chi_max':chi,'svd_min':1e-12},'max_sweeps':20,'mixer':True,'max_E_err':1e-13})
    Sv=psi.entanglement_entropy(); ebv=M.bond_energies(psi)
    terms=current_terms(D)
    def jcur(ps,b):
        tot=0
        for co,tl in terms:
            ops=[(o,b+i) for o,i in tl if o!='Id']
            tot+=co*ps.expectation_value_term(ops) if ops else co
        return np.real(tot)
    tp={'order':4,'trunc_params':{'chi_max':chi,'svd_min':1e-12}}
    S=[];T={'e':[],'j':[]}; dtn=(1/v)/dt_per; n0=0
    def save(n_done):
        tmp=ckpt+'.tmp'
        with open(tmp,'wb') as fh: pickle.dump(dict(ph=ph,S=S,T=T,n=n_done,Sv=Sv,ebv=ebv,jv_vac=jv_vac),fh)
        os.replace(tmp,ckpt)
    if ckpt and os.path.exists(ckpt):
        with open(ckpt,'rb') as fh: c=pickle.load(fh)
        ph,S,T,n0,Sv,ebv,jv_vac=c['ph'],c['S'],c['T'],c['n'],c['Sv'],c['ebv'],c['jv_vac']
        if verbose: print('resumed from %s at sample %d of %d'%(ckpt,n0,nst),flush=True)
    else: jv_vac={b:jcur(psi,b) for b in range(N-2)}
    if n0==0:
        f=np.exp(-((np.arange(N-1)+0.5)-x0)**2/(2*w**2))
        Mk=XXZChain(dict(base,Jxx=f,Jz=D*f))
        ph=psi.copy()
        eng=tebd.TEBDEngine(ph,Mk,dict(tp,dt=eps/20,N_steps=20)); eng.run()
        eng=tebd.TEBDEngine(ph,M,dict(tp,dt=tebd_dt,N_steps=int(round(t0/tebd_dt)))); eng.run()
        if ckpt: save(0)
    for n in range(n0,nst):
        if ckpt and n>n0 and n%ckpt_every==0: save(n)
        if n>0:
            eng=tebd.TEBDEngine(ph,M,dict(tp,dt=dtn,N_steps=dt_per)); eng.run()
        xc=xc0-n; Sx=ph.entanglement_entropy(); eb=M.bond_energies(ph)
        S.append(Sx[xc-1]-Sv[xc-1])
        T['e'].append(sum(wt*(eb[xc-1+o]-ebv[xc-1+o]) for o,wt in ((-1,.25),(0,.5),(1,.25))))
        T['j'].append(sum(wt*(jcur(ph,xc-2+o)-jv_vac[xc-2+o]) for o,wt in ((-1,.125),(0,.375),(1,.375),(2,.125)))/v)
    S=np.array(S)
    if return_raw: return S,np.array(T['e']),np.array(T['j']),v,ph.chi   # T['j'] is already j/v
    res={}
    for d in diffsteps:
        Sp=(S[2*d:]-S[:-2*d])/(4*d); Spp=(S[2*d:]-2*S[d:-d]+S[:-2*d])/(4*d*d); r={}
        Te=np.array(T['e'])[d:-d]; Tj=np.array(T['j'])[d:-d]; Tm=0.5*(Te+Tj)
        for key,Tk in (('e',Te),('j',Tj),('mix',Tm)):
            core=Tk>0.5*Tk.max(); r[key]=v*np.median((Spp[core]+6*Sp[core]**2)/(2*np.pi*Tk[core]))   # factor v: bound is 2 pi e/v with the cut moving one site per sample (fixed 2026-12-21, found by scan run A3)
        res[d]=r
    return res,ph.chi,eng.trunc_err.eps
if __name__=="__main__":
    N=int(sys.argv[1]); D=float(sys.argv[2]); w=int(sys.argv[3]); chi=int(sys.argv[4]) if len(sys.argv)>4 else 64
    t=time.time(); res,chis,te=run(N,D,w,chi=chi)
    for d,r in res.items(): print("N=%d Delta=%+.2f w=%d chi=%d diffstep %d: R(e) %.4f R(j) %.4f R(mix) %.4f   [max chi %d, trunc err %.1e, %.0f s]"%(N,D,w,chi,d,r['e'],r['j'],r['mix'],max(chis),te,time.time()-t),flush=True)
