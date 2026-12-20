"""Referee check 1: per-mode S and C formulas, verified against explicit density matrices.
(a) thermal single bosonic mode, truncated Fock space: rho = (1-q) q^k, mean occupation n = q/(1-q).
(b) two coupled oscillators, ground state built numerically in a truncated Fock basis, traced to one oscillator;
    compare Var(-log rho_A) with the Gaussian formula using nu = sqrt(<x^2><p^2>) (the convention used in jitter/).
(c) fermionic single mode."""
import numpy as np, sys
R='/home/claude/gravity-from-entanglement'; sys.path[:0]=[R+'/jitter',R]; from capacity import SC_b, SC_f
def SV(p):
    p=p[p>1e-300]; l=-np.log(p); S=np.sum(p*l); return S, np.sum(p*l*l)-S*S
print("(a) thermal mode, Fock truncation 4000")
for n in (1e-6,1e-3,0.05,0.5,3.0,20.0):
    q=n/(1+n); k=np.arange(4000); p=(1-q)*q**k; p/=p.sum(); S,C=SV(p); Sf,Cf=SC_b(np.array([n+0.5]))
    print("  n=%-8g  S num %.10f formula %.10f | C num %.10f formula %.10f"%(n,S,Sf,C,Cf))
print("(b) two coupled oscillators H = (p1^2+p2^2)/2 + (x1^2+x2^2)/2 + g (x1-x2)^2/2, Fock cutoff 60 per mode")
M=60; a=np.diag(np.sqrt(np.arange(1,M)),1); x=(a+a.T)/np.sqrt(2); p=1j*(a.T-a)/np.sqrt(2); I=np.eye(M)
for g in (0.05,0.5,2.0):
    X1=np.kron(x,I); X2=np.kron(I,x); P1=np.kron(p,I); P2=np.kron(I,p)
    H=(P1@P1+P2@P2+X1@X1+X2@X2+g*(X1-X2)@(X1-X2))/2
    w,v=np.linalg.eigh(H); psi=v[:,0].reshape(M,M); rhoA=psi@psi.conj().T
    S,C=SV(np.clip(np.linalg.eigvalsh(rhoA),0,None))
    K=np.array([[1+g,-g],[-g,1+g]]); ww,vv=np.linalg.eigh(K); Xc=(vv/np.sqrt(ww))@vv.T/2; Pc=(vv*np.sqrt(ww))@vv.T/2
    nu=np.sqrt(Xc[0,0]*Pc[0,0]); Sf,Cf=SC_b(np.array([nu]))
    print("  g=%-4g nu=%.6f  S num %.10f formula %.10f | C num %.10f formula %.10f"%(g,nu,S,Sf,C,Cf))
print("(c) fermion mode occupation z")
for z in (1e-6,0.01,0.3,0.5,0.9):
    S,C=SV(np.array([z,1-z])); Sf,Cf=SC_f(np.array([z])); print("  z=%-6g S %.10f/%.10f  C %.10f/%.10f"%(z,S,Sf,C,Cf))
