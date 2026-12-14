# CIPC183 — collective adjoint reduction of the complete chart Hessian

Local two-prime integer diagnostic on the original CIPC170 field. See ../receipts/CIPC183-ADJOINT-FULL-CHART.hbp. All 64 face transpose solves and constraint-acceleration identities passed at both primes. All 192 adjoint components and all 64 normal curvature contractions were nonzero in each tested modular evaluation. These are center residues for one direction pair, not real nonzero bounds.

## Exact identities

In the original independent link stereographic coordinates let F be the 192 fixed-frame crossing constraints, D=F'(0), g the ambient action gradient, A its Hessian, T the Helmert embedding and R the repeated-face embedding. DR is block diagonal with 64 three-by-three blocks. At an admissible differentiable reference with F(0)=0 and DR invertible, X=-(DR)^-1 DT and J=T+RX.

Solve the 192-coordinate adjoint system (DR)^T lambda=R^T g. Set B=A-sum_a lambda_a F_a'' and h=g-D^T lambda. Then R^T h=0. The mixed chart acceleration for directions u,v is R x_uv+K(u,v), where on each crossing link K is (Tu)_l cross (RXv)_l+(Tv)_l cross (RXu)_l and zero elsewhere. Since F''[Ju,Jv]+D(R x_uv+K)=0,

H[u,v]=(Ju)^T B(Jv)+h^T K(u,v).

Define M by u^T M y=sum_l h_l dot ((Tu)_l cross (Ry)_l). Expanding gives the full chart Hessian H=T^T B T+NX+X^T N^T, where N=T^T B R+M+(1/2) X^T R^T B R. Therefore rank(H-T^T B T)<=384, INCLUDING the earlier omitted nonlinear curvature through the Lagrangian core B. This is not a rank-384 bound relative to the unmodified ambient Hessian T^T A T. B contains weighted second derivatives of the original constraints and can be expensive or indefinite.

Metric J^T J=G+27 X^T X. For a proposed floor m the residual is B0+U K0 U^T, where B0=T^T B T-m G, N_m=N-(27 m/2) X^T, U=[N_m,X^T], K0=[0,I;I,0]. If B0 is rigorously positive definite, a sufficient and necessary positive-definiteness check is that K0^-1+U^T B0^-1 U has exactly 192 positive and 192 negative eigenvalues, no zero (bordered Schur inertia). The 11520-dimensional core still needs a certified solver; the 384-dimensional test cannot stand alone. Real interval bounds for all blocks, stationarity and uniform volume are OPEN.

## Other existing machines to inherit

- [HyperBEHCS twenty-lens source](https://github.com/JesseBrown1980/HYPER-BECHS--the-third-set/pull/19): jointly full-rank twenty 3-row views on a 60D object; apply independent block probes to X and the Schur system, not claim that 20 views recover 11520 coordinates.
- [Q-PRISM and Path2](https://github.com/JesseBrown1980/qprism-3d-slice-harness): authenticated exact recovery from sufficient CRT residues; reconstruct bounded rational/integer coefficients only with denominator and magnitude proof; use held-out prime checks.
- [CIPC145 Pascal signed views](https://github.com/JesseBrown1980/P-NP/blob/main/docs/collective-atlas/CIPC145-PASCAL-SIGNED-VIEWS.md): signed orientation covariance and exact multinomial folds; combine path word dynamic programming and derivative jets, retaining noncommuting order.
- [Combined quant atlas](https://github.com/JesseBrown1980/Algorithms-of-Asolaria/blob/main/ASOLARIA-COMBINED-QUANT-ATLAS-2026-07-13.md): JL/Polar/Triple/Zeta/Turbo candidate ranking; lossless acceptance via exact original field calculations, not quant sketches.
- [GitRAM 3](https://github.com/JesseBrown1980/Gitram-3): QNN guidance with exact independent watcher; partition faces, plaquette contractions and bordered solves, preserve authenticated checkpoints. No automatic scheduler implemented.

Hosted CIPC178 confirmed one structural connected component of 3840 groups, 3588608 structurally zero unordered off-diagonal group pairs, 3782272 possible pairs. CIPC179 original 48-view source replay passed. These are separate from CIPC183 native acceptance (not yet run). No continuum proof or computational speed claim.
