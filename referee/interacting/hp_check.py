"""Referee check: high-precision version of interacting/precision_scan.py.
Ground state of the open XXZ chain H = sum_j [ (S+S- + h.c.)/2 + Delta Sz Sz ] in the Sz=0 sector,
computed in double then refined by mixed-precision iterative refinement (residuals in mpmath, dps=DPS),
so that the tiny Schmidt values of rho_A are resolved. Then exact Delta<K_A> = Tr((rho1-rho0) K_A) with
K_A = -log rho0 evaluated in mpmath, compared to the same local prediction as interacting/packet.py.
Conventions copied from interacting/packet.py: site j <-> bit (N-1-j), bit 0 = up, c_j^dag = prod_{k<j}(-2 Sz_k) S+_j.
Usage: python hp_check.py N Delta l1 [l2 ...]"""
import sys, itertools, numpy as np, mpmath as mp
import os; DPS=int(os.environ.get("DPS","60")); mp.mp.dps=DPS
sys.path.insert(0,'/home/claude/gravity-from-entanglement/interacting')
from packet import beta_w, packet_amp
N=int(sys.argv[1]); Delta=float(sys.argv[2]); ls=[int(a) for a in sys.argv[3:]]
def sector(nup):
    st=[s for s in range(2**N) if N-bin(s).count('1')==nup]; return st,{s:i for i,s in enumerate(st)}
def up(s,j): return ((s>>(N-1-j))&1)==0
def hamil(st,idx):
    D=len(st); diag=np.zeros(D); rows=[];cols=[]
    for i,s in enumerate(st):
        for j in range(N-1):
            a,b=up(s,j),up(s,j+1); diag[i]+=Delta*(0.25 if a==b else -0.25)
            if a!=b:
                t=s^(1<<(N-1-j))^(1<<(N-2-j)); rows.append(idx[t]); cols.append(i)
    return diag,np.array(rows),np.array(cols)
def hdense(diag,rows,cols):
    H=np.diag(diag); H[rows,cols]+=0.5; return H
def mp_matvec(diag_mp,rows,cols,x):
    y=diag_mp*x; np.add.at(y,rows,x[cols]*mp.mpf('0.5')); return y
import scipy.sparse as sps, scipy.sparse.linalg as spl
nup=N//2; st,idx=sector(nup); diag,rows,cols=hamil(st,idx)
SPARSE=len(st)>5000
if SPARSE:
    Hs=(sps.diags(diag)+sps.csr_matrix((0.5*np.ones(len(rows)),(rows,cols)),shape=(len(st),)*2)).tocsr()
    e,V=spl.eigsh(Hs,k=2,which='SA',tol=1e-14)
else:
    H=hdense(diag,rows,cols); e,V=np.linalg.eigh(H)
# sanity: Sz=0 sector holds the ground state
for dn in (1,):
    s2,i2=sector(nup+dn); d2,r2,c2=hamil(s2,i2)
    e2=spl.eigsh((sps.diags(d2)+sps.csr_matrix((0.5*np.ones(len(r2)),(r2,c2)),shape=(len(s2),)*2)).tocsr(),k=1,which='SA')[0][0] if SPARSE else np.linalg.eigvalsh(hdense(d2,r2,c2))[0]
print("N=%d Delta=%+.2f  E0(Sz=0)=%.12f  E0(Sz=1)=%.12f  gap(Sz=0)=%.4f"%(N,Delta,e[0],e2,e[1]-e[0]))
diag_mp=np.array([mp.mpf(float(d)) for d in diag],dtype=object)
psi=np.array([mp.mpf(float(x)) for x in V[:,0]],dtype=object)
for it in range(8):
    nrm=mp.sqrt(np.dot(psi,psi)); psi=psi/nrm
    Hp=mp_matvec(diag_mp,rows,cols,psi); E=np.dot(psi,Hp); r=Hp-E*psi
    rn=mp.sqrt(np.dot(r,r)); print("  refine it %d  |H psi - E psi| = %s"%(it,mp.nstr(rn,3)))
    if rn<mp.mpf(10)**(-(DPS-8)): break
    rd=np.array([float(x/rn) for x in r])
    if SPARSE:
        p0=np.array([float(x) for x in psi]); rd-=p0*(p0@rd)
        d,info=spl.minres(Hs-float(E)*sps.identity(len(st)),-rd,rtol=1e-14,maxiter=50000); d-=p0*(p0@d)
    else:
        c=V[:,1:].T@rd; d=-(V[:,1:]@(c/(e[1:]-float(E))))
    psi=psi+np.array([mp.mpf(float(x)) for x in d],dtype=object)*rn
psi_d=np.array([float(x) for x in psi])
# phi = O psi, O = sum_j g_j c_j^dag  (sector nup+1)
st1,idx1=sector(nup+1)
v=np.pi*np.sqrt(1-Delta**2)/(2*np.arccos(Delta))
def bond_e(vec,stt,idd):
    out=np.zeros(N-1)
    for i,s in enumerate(stt):
        a2=abs(vec[i])**2
        for j in range(N-1):
            a,b=up(s,j),up(s,j+1); out[j]+=Delta*(0.25 if a==b else -0.25)*a2
            if a!=b:
                t=s^(1<<(N-1-j))^(1<<(N-2-j)); out[j]+=0.5*np.real(np.conj(vec[idd[t]])*vec[i])
    return out
eb0=bond_e(psi_d,st,idx)
for l in ls:
    g=packet_amp(N,l,0.4,1/6)
    phi=np.array([mp.mpc(0)]*len(st1),dtype=object)
    for i,s in enumerate(st):
        nu=0
        for j in range(N):
            if up(s,j): nu+=1; continue
            if abs(g[j])>1e-12:
                t=s^(1<<(N-1-j)); sgn=-1 if nu%2 else 1
                phi[idx1[t]]+=mp.mpc(g[j].real,g[j].imag)*sgn*psi[i]
    phi=phi/mp.sqrt(sum(abs(x)**2 for x in phi))
    phi_d=np.array([complex(x) for x in phi])
    de_b=bond_e(phi_d,st1,idx1)-eb0; de=np.zeros(N); de[:-1]+=de_b/2; de[1:]+=de_b/2
    pred=2*np.pi/v*np.sum(beta_w(N,l)[:l]*de[:l])
    sh=N-l; mask=(1<<sh)-1
    def blocks(vec,stt):
        B={}
        for i,s in enumerate(stt):
            a,b=s>>sh,s&mask; B.setdefault(bin(a).count('1'),{}).setdefault(a,{})[b]=vec[i]
        return B
    B0=blocks(psi,st); B1=blocks(phi,st1)
    dK=mp.mpf(0); dK_fl={fl:0.0 for fl in (1e-12,1e-14,1e-16)}; dKd=0.0; tiny=[]
    for k in sorted(set(B0)|set(B1)):
        aset=sorted(set(B0.get(k,{}))|set(B1.get(k,{}))); ai={a:n for n,a in enumerate(aset)}
        def rho(B):
            if k not in B: return mp.zeros(len(aset))
            bset=sorted(set().union(*[set(B[k][a]) for a in B[k]])); bi={b:n for n,b in enumerate(bset)}
            M=mp.zeros(len(aset),len(bset))
            for a in B[k]:
                for b,x in B[k][a].items(): M[ai[a],bi[b]]=x
            return M*M.transpose_conj()
        r0=rho(B0); r1=rho(B1)
        w,U=mp.eighe(r0) if False else mp.eigsy(r0)
        dr=U.T*(r1-r0)*U
        for n in range(len(aset)):
            dn=mp.re(dr[n,n]); wn=w[n]
            if wn<=0: print("   nonpositive eigenvalue",wn); continue
            dK+=dn*(-mp.log(wn))
            for fl in dK_fl: dK_fl[fl]+=float(dn)*(-np.log(max(float(wn),fl)))
            if wn<1e-12: tiny.append((float(wn),float(dn)))
    tw=sum(d for _,d in tiny)
    print("  l=%d  v=%.4f  local %.5f | exact(hp) %.5f ratio %.4f | floor1e-12 %.4f 1e-14 %.4f 1e-16 %.4f | weight on w<1e-12: %.3e, min w %.1e"%(
        l,v,pred,float(dK),float(dK)/pred,dK_fl[1e-12]/pred,dK_fl[1e-14]/pred,dK_fl[1e-16]/pred,tw,min([t[0] for t in tiny]) if tiny else 0))
    if tiny:
        tiny.sort(); print("     tiny modes (w, d_i) largest |d|:",[("%.1e"%a,"%.1e"%b) for a,b in sorted(tiny,key=lambda t:-abs(t[1]))[:4]])
