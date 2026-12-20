"""'A law, not a tendency' made precise: the balance <C> = 0 holds for EVERY state the system can be in, not just the actual one.
Polarisation: for a Hermitian C on a complex space V, <psi|C|psi> = 0 for all psi in V  =>  P_V C P_V = 0 (operator identity).
So 'law' => operator constraint on the space of allowed states => branch-correlated geometry. 'Tendency' = only the actual
state's average, which a single classical geometry can meet.
Toy: matter in branch 1 (particle in region A) or 2 (particle away), with modular energies from branch_split.py; geometry = a
quantum 'area' variable a (grid). C = a/4G + K - c."""
import numpy as np, itertools
K={1:8.7475,2:0.0}; G=1.0; c=10.0
agrid=np.round(np.arange(0,48.01,0.0025),4)
def C(m,a): return a/(4*G)+K[m]-c
a_star={m: 4*G*(c-K[m]) for m in K}                     # geometry that balances each branch
print("balancing area per branch:",a_star)
# (1) law: which product states |m>|a> satisfy C=0?  exactly |1>|a1*>, |2>|a2*>.  Their span is the allowed space V.
# check the polarisation statement numerically on random states of V and of a bigger space
rng=np.random.default_rng(1)
def expC(amps):  # amps: dict (m,a)->amplitude, C diagonal in this basis
    n=sum(abs(v)**2 for v in amps.values()); return sum(abs(v)**2*C(m,a) for (m,a),v in amps.items())/n
V=[(1,a_star[1]),(2,a_star[2])]
worst=max(abs(expC(dict(zip(V,rng.normal(size=2)+1j*rng.normal(size=2))))) for _ in range(1000))
print("law, states in V = span{|1>|a1*>, |2>|a2*>} (branch-correlated): max |<C>| over 1000 random states = %.1e"%worst)
amean=0.5*(a_star[1]+a_star[2])
uncor={(1,amean):1/np.sqrt(2),(2,amean):1/np.sqrt(2)}
print("tendency, actual state (|1>+|2>)|a_mean> (one shared geometry): <C> = %.1e  -> balanced on average"%expC(uncor))
for m in (1,2): print("   but its branch %d alone: <C> = %+.3f  -> not a law: fails for states the system could be in"%(m,C(m,amean)))
# (2) any space containing an uncorrelated superposition and obeying <C>=0 for all its states must contain its branches -> fails
# (3) entropy form: can 'dA/4G + dS = 0 for every state' hold on a linear space?  S is not linear: the superposition carries an
#     extra ~ln 2 (branch_split.py), so the set of states balanced in the S form is not closed under superposition.
dS1,dSsup=-0.0267,0.6578
print("entropy form: branches balanced (dS = dK by fiat) still leave the superposition off by dS_sup - avg = %.3f (ln2=%.3f)"%(dSsup-0.5*dS1,np.log(2)))
print("  -> 'balance with S, for every state' is inconsistent; 'balance with K, for every state' is an operator identity.")
