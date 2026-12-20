"""Referee check on law_implies_branches.py.
(1) Polarisation gives P C P = 0 on V, not C|psi> = 0: counterexample with a non-diagonal C.
(2) With the toy's diagonal C, the 'law' verdict depends entirely on the choice of V: V = span{tendency state} also has <C> = 0 for
    every state in V. Branch correlation follows only once V is required to contain the separate matter branches (an assumption).
(3) Strong constraint with [A,K]=0 correlates the area with K-eigenvalues, not with position branches (K is not diagonal there)."""
import numpy as np
X=np.array([[0,1],[1,0]]); v=np.array([1,0])
print("(1) C = sigma_x, V = span{|0>}: <C> on V =",v@X@v,"; C|0> =",X@v,"-> PCP=0 but not a Gauss-law (strong) constraint")
K={1:8.7475,2:0.0}; c=10.0; G=1.0; am=0.5*(4*G*(c-K[1])+4*G*(c-K[2]))
Cd=np.diag([am/4+K[1]-c, am/4+K[2]-c])     # basis |1,a_mean>, |2,a_mean>
t=np.array([1,1])/np.sqrt(2)
print("(2) V = span{(|1>+|2>)|a_mean>/sqrt2}: <C> for every state in V (all multiples of one vector) =",t@Cd@t)
print("    -> passes the 'law' test as stated; it fails only if V must also contain |1>|a_mean> and |2>|a_mean> separately.")
# (3) toy: K not diagonal in position-branch basis
rng=np.random.default_rng(0); M=rng.normal(size=(4,4)); Kop=M+M.T
evals,U=np.linalg.eigh(Kop); pos=np.eye(4)[0]
print("(3) a position-branch state |x0> has K-eigen weights",np.round(np.abs(U.T@pos)**2,3),
      "-> under C|psi>=0 it is paired with a superposition of", (np.abs(U.T@pos)>1e-9).sum(),"area values, not one")
