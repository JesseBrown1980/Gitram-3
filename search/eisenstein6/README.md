# Review 65f: the harmonic pencil on the sixfold momentum grid, in Eisenstein integers

The 18^4 periodic lattice (6 blocks of 3^4 sites per side) splits exactly into 1296 coarse momenta k = 2 pi m / 6.
Every Fourier phase there is a sixth root of unity, so H0(k) and the magnetic forms have entries in the Eisenstein
integers Z[omega] (exact, no denominators). `tern65.py` builds the pencil (Ms, Hs) with lambda(Ms, Hs) = sqrt(3) *
lambda(M_sigma, H0) and tests c*Hs - Ms > 0 through the integer 480 x 480 matrix [[3X, -3Y], [3Y, X]] (congruent to the
real form of X + i sqrt(3) Y) with review 63's independent fixed-point Cholesky `pd63.c`.
`symbol_coulomb_anchors.npz`: exact Coulomb-slice symbol for the four plaquette starting corners (OMX0..OMX3) and their
sum (OMXSUM), built by `65-anchor65.py` with CRT over 7 primes. Form OMXSUM with DIV = 4 is the four-corner average.
`pwr65t.c` is an integer fixed-point power iteration (search only, untrusted). Only the pd63 checks and exact Rayleigh
quotients count. AI-generated (Claude), 20 December 2026.
