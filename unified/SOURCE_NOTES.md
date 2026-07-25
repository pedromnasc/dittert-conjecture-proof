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
- Minc's averaging theorem on repeated-support faces;
- the van der Waerden permanent theorem and equality case;
- Sinkhorn's and Hwang's results for dimensions 2 and 3; and
- Pang's preprint for dimensions `n >= 17`.

Full bibliographic data and links appear in the proof note. These are human
mathematical dependencies, not software-verified claims.

## Reused local inputs

- `../n4` and `../n5`: base-dimension exact proof packages.
- `../n6-n7`: attributed reconstruction of Hongyuan Lu's pinned source
  argument. The new scalar lemma removes the 25 certificates of Hall type
  `(1,1,4)` from what the unified proof needs, but the existing verifier still
  checks the original superset of all 98 cases.
- `../n8` and `../n9`: derivation of the support-stationarity bounds. The new
  verifier reconstructs the resulting polynomials with the common face bound
  and certifies larger, unified intervals.
- `../n10`, `../n11-n13`, and `../n14-n16`: source derivations against which
  the new common formulas were cross-checked.

Attribution of the `n=6,7` strategy and finite certificate families to Lu must
be retained. See `../n6-n7/ATTRIBUTION.md` and source commit
`56397b70299278b338a286b90361180833dbf983`.

## What the new verifier decides exactly

`verify_unified_reductions.py` uses integer and `Fraction` arithmetic for:

- the two-zero equalization identity and its sign;
- the common two-zero permanent polynomial, derivative factorization, Sturm
  root counts, and strict bounds for `n=6..16`;
- every rational constant in the subset-deficit lemma;
- the proper-cut formula for `n=8..13` and the refined `n=8`, `p=1` rows;
- the common marginal formula for `n=10..13`;
- the residual `n=8,9` support polynomial Bernstein coefficients;
- the joint-scaling margins for `n=14..16`; and
- the dimension-six convexity identity and scalar Sturm certificate.

It does not verify the passage from arbitrary matrices to the reduced
families in a proof assistant. In particular, the structural theorems,
stationarity arguments, Hall-case completeness, Lu's residual analytic layer,
and the external endpoint proofs remain human proof obligations.

## Status language

This is an exact, reproducible working proof package. It has not completed
formal verification or independent peer review. The repository-wide result
should continue to be described as a complete assembled working-proof chain.
