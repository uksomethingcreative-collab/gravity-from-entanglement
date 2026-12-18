"""Gap 2: does the clock part (g_00, what makes things fall) come out of the balance rule, with the strength GR needs (PPN gamma = 1)?
Linearised static metric: ds^2 = -(1+2 Phi) dt^2 + (1-2 Psi) dx^2  (Phi: clocks, Psi: bending of space). Compute the linearised Einstein tensor.
Balance for regions at rest only  -> G_00 = 8 pi G rho  (fixes Psi, says nothing about Phi).
Balance for regions in every state of motion (Jacobson 1505.04753: all frames u) -> G_ab u^a u^b = 8 pi G T_ab u^a u^b for all u
  -> also G_ij = 8 pi G T_ij = 0 for a static, pressureless source."""
import sympy as sp
t,x,y,z=sp.symbols('t x y z'); X=[t,x,y,z]; e=sp.symbols('epsilon')
Phi=sp.Function('Phi')(x,y,z); Psi=sp.Function('Psi')(x,y,z)
g=sp.diag(-(1+2*e*Phi),1-2*e*Psi,1-2*e*Psi,1-2*e*Psi); gi=g.inv()
def Gamma(a,b,c): return sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2
Gm=[[[sp.series(Gamma(a,b,c),e,0,2).removeO() for c in range(4)] for b in range(4)] for a in range(4)]
def Ric(b,c):
    return sp.expand(sum(sp.diff(Gm[a][b][c],X[a])-sp.diff(Gm[a][b][a],X[c]) for a in range(4))
                     +sum(Gm[a][a][d]*Gm[d][b][c]-Gm[a][c][d]*Gm[d][b][a] for a in range(4) for d in range(4)))
R=sp.Matrix(4,4,lambda b,c: sp.series(Ric(b,c),e,0,2).removeO())
Rs=sp.series(sum(gi[a,b]*R[a,b] for a in range(4) for b in range(4)),e,0,2).removeO()
G=sp.Matrix(4,4,lambda a,b: sp.simplify(sp.series(R[a,b]-g[a,b]*Rs/2,e,0,2).removeO().coeff(e,1)))
print("G_00 =",G[0,0])
print("G_xx =",G[1,1])
print("G_xy =",G[1,2])
print("\nBalance at rest only: G_00 = 8 pi G rho fixes Psi (bending of space); Phi (clocks, falling) is left free -> gamma = Psi/Phi undetermined.")
print("Balance in every frame: G_ij = 0 outside/inside a static dust source -> off-diagonal d_x d_y (Phi - Psi) = 0 and trace -> Phi = Psi")
print("(fields vanishing at infinity) -> gamma = 1 exactly, as Cassini requires (gamma - 1 = (2.1 +/- 2.3)e-5).")
