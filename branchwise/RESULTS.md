# Branch-by-branch balance vs balance on averages (branch_bmv.py)

Set-up: the BMV arrangement. Two masses, each in a superposition of two positions, on a 97^3 lattice. Gravity comes from the local balance (= Poisson for the conformal factor; sections 3-4 of NOTE.md) with clock part Phi = Psi (gamma = 1).

| D | dx | entangling phase, branch-wise | Newton (continuum) | ratio | on averages |
|---|----|------------------|-------------------|-------|-------------|
| 12 | 6 | 0.11356 | 0.11111 | 1.022 | 0 |
| 16 | 8 | 0.08483 | 0.08333 | 1.018 | 0 |
| 20 | 4 | 0.00853 | 0.00833 | 1.024 | 0 |

- **Branch-wise.** Each of the four branches gets its own geometry from its own balance, and each mass's clock runs in the other mass's field in that branch. This reproduces the BMV entangling phase; the 2% gap is lattice discretisation.
- **On averages.** Jacobson's rule as written gives one geometry sourced by the average over branches. The entangling phase is exactly zero, so this version predicts no BMV entanglement.

## Honest reading
- The branch-wise result is close to built in. Applying a linear balance per branch is the same as Newtonian gravity per branch, which is what the standard BMV calculation assumes. What the test establishes is that the balance framework only agrees with BMV (and with Page-Geilker) in its branch-wise form, and that the version in the literature, on expectation values, gives zero.
- At this weak-field level, branch-wise balance is indistinguishable from ordinary perturbative quantum gravity. Any new content would have to come from somewhere else, for example a non-linear regime or a reason why the balance must be an operator statement.
- Open problem: write the balance as an operator equation, (area operator)/4G + (modular Hamiltonian) = constraint on states, and show that this holds branch by branch, rather than just positing it.
