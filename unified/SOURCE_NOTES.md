# Provenance and trust boundary

## Purpose

The unified package is additive. The dimension-specific directories remain
the authoritative audit records for their original proofs and certificates.
This directory gives a common derivation and an independently executable
check of the new reductions.

## Reused published inputs

The proof note uses the following results without reproving them:

- Hwang's positive-support theorem for a Dittert maximizer;
- Cheon–Wanless boundary exclusions and full indecomposability;
- Li's cut characterization of doubly superstochastic matrices;
- Hwang's minimum-permanent theorem on staircase faces;
- Knopp--Sinkhorn's minimum permanent among doubly stochastic matrices with a
  zero entry;
- Minc's averaging theorem on repeated-support faces;
- the van der Waerden permanent theorem and equality case;
- Sinkhorn's and Hwang's results for dimensions 2 and 3.

Full bibliographic data and links appear in the proof note. These are human
mathematical dependencies, not software-verified claims.

## Reused local inputs

- `../n4` and `../n5`: base-dimension exact proof packages.
- `../n6-n7`: attributed reconstruction of Hongyuan Lu's pinned source
  argument. The new scalar lemma removes the 25 certificates of Hall type
  `(1,1,4)` from what the unified proof needs, but the existing verifier still
  checks the original superset of all 98 cases.
- `../n8` and `../n9`: derivation of the support-stationarity bounds. These
  are the only two rows of the finite-core table that the quadratic deficit bound
  does not close, so this package still depends on them. The new verifier
  reconstructs the resulting polynomials with the common face bound and
  certifies larger, unified intervals.
- `../n10`, `../n11-n13`, and `../n14-n16`: source derivations against which
  the new common formula was cross-checked. Dimension 10 closes in the finite
  core; the Bernoulli exclusion covers every dimension from 11 onward.

Attribution of the `n=6,7` strategy and finite certificate families to Lu must
be retained. See `../n6-n7/ATTRIBUTION.md` and source commit
`56397b70299278b338a286b90361180833dbf983`.

## What the new verifier decides exactly

`verify_unified_reductions.py` uses integer and `Fraction` arithmetic for:

- the two-zero equalization identity and its sign;
- the common two-zero permanent polynomial, derivative factorization, Sturm
  root counts, and strict bounds for `n=6..10`;
- the staircase permutation identity, the ratio identity
  `nu(a+1,b)/nu(a,b) = tau(n-a)/tau(p)`, the resulting `(1,1)` minimum, and
  the fact that the face bound strictly exceeds it in every finite-core
  dimension;
- every rational constant in the subset-deficit lemma;
- the localisation `ubar^2 >= gamma_n / C` and a Bernstein certificate that
  `phi(u) = ((1-u)^n - 1 + n u)/u^2` decreases on every interval `[0, ubar]`
  in use, which is what licenses the sharp Taylor constant;
- coordinatewise increase of the Bernoulli margin and its six `(1,1)`
  endpoints in the bridge `n=11..16`, the marginal endpoint at `n=11`, the
  decreasing marginal comparison beginning at `n=12`, and the balanced
  proper-cut envelope beginning at `n=17`;
- the sharp closed-form margin on all 51 Hall cuts of `n=8..10`, together with
  the exact 49-positive/two-negative sign pattern;
- the record that the cruder Bernoulli constant would leave exactly the three
  extra `n=8`, `p=1` rows open, and that the two residual rows would need
  deficit factors of about 2.19 and 1.40;
- the residual `n=8,9` near-zero Sturm certificates and support-cap Bernstein
  coefficients; and
- the dimension-six convexity identity and scalar Sturm certificate.

It does not verify the passage from arbitrary matrices to the reduced
families in a proof assistant. In particular, the structural theorems,
stationarity arguments, Hall-case completeness, and Lu's residual analytic
layer remain human proof obligations.

## Status language

This is an exact, reproducible working proof package. It has not completed
formal verification or independent peer review. The repository-wide result
should continue to be described as a complete assembled working-proof chain.
