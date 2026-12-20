# Towards deriving the branch rule (draft, 20 Dec 2026)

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
3. **Linearity forces branches.** For a matter superposition sum_i c_i |m_i>, each branch's K_hat-value differs (Step 1). C|Psi> = 0 can then only hold if the geometry is correlated with the matter: |Psi> = sum_i c_i |m_i>|g_i>, with A_hat|g_i> fixed by branch i's own balance. This is a gravitational Gauss law: each branch carries its own geometry and clocks. That is the branch rule, given the balance as a quantum constraint. (Referee: with C built from K, the area pairs with K eigenvalues, so 'each branch its own geometry' holds only on average; the local operator Poisson constraint is what gives it exactly.)
4. **Consequences.**
   - Branch-wise geometry gives the BMV phase (branch_bmv.py, within 2%).
   - Taking expectation values gives back Jacobson's semiclassical equation, the mean-field shadow.
   - Decoherence of the geometry branches makes measured fields follow the realised configuration (Page-Geilker).
5. **Why the published version fails.** Writing the balance with S rather than K builds in a quantity that is not linear in the state, so it cannot be imposed as an operator constraint. The ln-2 excess shows the mismatch concretely.

## Step 3: 'law' implies the operator form (law_implies_branches.py)
**Definition of law.** The balance <C> = 0 holds for every state the system can be in, not just for the actual state's average.

**Polarisation identity.** For Hermitian C on a complex space V, <psi|C|psi> = 0 for every psi in V implies P_V C P_V = 0. So a law is automatically an operator constraint on the allowed states, and the promotion in Step 2 is no longer an extra assumption.

**Toy.**
- Branch-correlated states span{|1>|a1*>, |2>|a2*>} satisfy <C> = 0 for every superposition: max 0 over 1000 random states.
- The 'tendency' state (|1>+|2>)|a_mean>, one shared geometry, is balanced on average (4e-16). Its branches, though, are each off by +-4.37, and they are states the system could be in. So it is not a law.

**Jacobson's entropy form cannot be a law.** His first-order dS form cannot hold for every state of a linear space, because S is not linear (the ln 2 excess). Harlow's form, which includes the Shannon term, can; so can the K form, as an operator identity.

**Referee correction (major).** Polarisation gives P_V C P_V = 0 on V, not C|psi> = 0 (counterexample: C = sigma_x, V = span{|0>}). Here V was chosen as the null space of C, so the 'max 0 over 1000 states' result is guaranteed, and the averaged-geometry state also passes if V is its own span (referee/v11/check_polarisation.py). Branch correlation needs an explicit premise: for every matter configuration, some balanced state with it is allowed (C diagonal). With that premise, V's states are matter-geometry correlated. This is a restatement of standard linearised canonical quantisation, not a derivation from 'law' alone.

**Chain of reasoning (corrected).** Balance as an operator constraint + 'every matter configuration has a balanced partner' => branch-correlated geometry => BMV entanglement, Page-Geilker, no signalling. Expectation values => Jacobson's equation.

The remaining assumptions are:
- the geometry (area) is itself a quantum variable;
- 'every state' means every state in the physical space, Harlow's code subspace.

## Caveats
- Step 3 does not remove the promotion assumption; it moves it into the choice of allowed space V (see referee correction). The structure matches Harlow's code-subspace JLMS and standard linearised canonical quantum gravity.
- The area operator in flat space is not defined in this toy.

## Literature check (agent report, 20 Dec 2026; mostly abstracts or model summaries of the text)
**Already known**
- Operator area: JLMS 1512.06431, Eq. 1.2, gives K_bdy = A_hat/4G + K_bulk as an operator equation. It assumes AdS/CFT, small perturbations of one background, and leading order in G.
- Harlow 1607.03901 has the algebraic version. The area sits in the centre of the algebra, and superposing area sectors adds a Shannon term. So Step 1 (K linear, S picks up ln 2) is a lattice illustration of this known structure, not a new effect.
- Gravitational constraints force dressing (Donnelly-Giddings 1607.01025).
- Branch-wise geometry gives the BMV phase (Christodoulou-Rovelli 1808.05842; Belenchia et al. 1807.07015), while semiclassical models give none (Struyve 2510.20991).
- Caveat on the derivation itself: Jacobson's first law is essentially the integrated linearised Hamiltonian constraint, so promoting it to an operator is close to standard linearised canonical quantum gravity. Step 2 therefore re-derives perturbative quantum gravity's prediction rather than adding new physics.

**Possibly new (no paper found)**
- Joining Jacobson's flat-space entanglement equilibrium, JLMS/Harlow-style operator area, and BMV/Page-Geilker in one framing: operator constraint (per branch) versus expectation values (average), with the ln-2 branch entropy as exactly what the averaged equation can't account for.
- Searches found no flat-space JLMS, no operator-valued Jacobson equation, and no holography-BMV paper. That is weak evidence of absence.

**Hedges**
- In Jacobson's setting K is the fixed vacuum modular Hamiltonian, so its linearity is automatic; the substantive point is the non-linearity of S.
- A superposition of macroscopically distinct geometries strains JLMS's one-background assumption; Harlow's separate area sectors are the closer analogue.
- A BMV signal alone may not prove gravity is quantum (Kent 2405.20506; Di Biagio 2511.02683; Danielson-Satishchandran-Wald 2112.10798).
