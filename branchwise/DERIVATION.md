# Towards deriving the branch rule (draft, 20 Dec 2026; literature check pending)

## Step 1: which side of the balance can split across branches? (chain1d/branch_split.py)
Region A (61 sites) on the half-filled fermion chain. Branch 1 has a particle in A, branch 2 has it far away in B, and the third state is their superposition.

| | d<K_A> | dS_A |
|---|---|---|
| branch 1 (in A) | 8.7475 | -0.0267 |
| branch 2 (in B) | 0 | 0 |
| superposition | 4.3745 | 0.6578 |
| average of branches | 4.3738 | -0.0133 |
| excess (sup - average) | 7.5e-4 (packet tails) | 0.671 (ln 2 = 0.693) |

- **Modular energy splits exactly across branches.** K_A is an operator, so this is guaranteed by the linearity of quantum mechanics.
- **Entropy does not split.** The superposition carries an extra ~ln 2, which is the 'which branch' entanglement between A and B. S is a non-linear function of the state.
- **For a whole particle, dS is not equal to d<K>.** The first law is only first order. d<K> stays linear at any size; S does not.

## Step 2: the argument
1. **The first law trades entropy for an operator.** Jacobson's balance dA/4G + dS = 0 is equivalent at first order to dA/4G + d<K> = 0, where K = 2pi * integral of beta * T00 is an operator, linear in the state.
2. **Operator form.** Promote the balance to a constraint operator acting on matter and geometry together: C = A_hat/4G + K_hat - const, with C|Psi> = 0 for physical states. This is the same as how Gauss's law is imposed in QED. It is also consistent with the literature linking the first law to the linearised Hamiltonian constraint (Faulkner et al., 1312.7856), because constraints are imposed as operators in canonical quantisation.
3. **Linearity forces branches.** For a matter superposition sum_i c_i |m_i>, each branch's K_hat-value differs (Step 1). C|Psi> = 0 can then only hold if the geometry is correlated with the matter: |Psi> = sum_i c_i |m_i>|g_i>, with A_hat|g_i> fixed by branch i's own balance. This is a gravitational Gauss law: each branch carries its own geometry and clocks. That is the branch rule, derived from requiring the balance to hold as a quantum constraint, not posited.
4. **Consequences.**
   - Branch-wise geometry gives the BMV phase (branch_bmv.py, within 2%).
   - Taking expectation values gives back Jacobson's semiclassical equation, the mean-field shadow.
   - Decoherence of the geometry branches makes measured fields follow the realised configuration (Page-Geilker).
5. **Why the published version fails.** Writing the balance with S rather than K builds in a quantity that is not linear in the state, so it cannot be imposed as an operator constraint. The ln-2 excess shows the mismatch concretely.

## Caveats
- The step that promotes the balance to an operator is an assumption: that the balance is a gauge constraint rather than a statistical law. It is motivated by Faulkner et al. but not proven here.
- The area operator in flat space is not defined in this toy.
- AdS/CFT has an operator relation of this shape (JLMS, 1512.06431: boundary modular Hamiltonian = A_hat/4G + bulk modular Hamiltonian). How much of the above is already known there, or in gravitational-dressing work, is being checked.
