# Provenance and verification boundary

## Historical problem

The generalized functional was introduced by Gi-Sang Cheon and Suk-Geun
Hwang in:

- G.-S. Cheon and S.-G. Hwang, *Maximization of a matrix function related to
  the Dittert conjecture*, Linear Algebra and its Applications 165 (1992),
  153-165, DOI `10.1016/0024-3795(92)90234-2`.

The semimatching formulation and the known `k=2` result are discussed in:

- G.-S. Cheon and I. M. Wanless, *An interpretation of the Dittert
  conjecture in terms of semi-matchings*, Discrete Mathematics 307 (2007),
  2501-2507, DOI `10.1016/j.disc.2007.01.008`.

## Reused theorems

The reduction uses, without reproving them:

- Maclaurin's inequalities for elementary symmetric means;
- Li's cut characterization of doubly superstochastic matrices, at the
  conditional structural step;
- Friedland's proof of the Tverberg subpermanent theorem and its equality
  case; and
- Knopp--Sinkhorn's minimum permanent theorem on the one-zero Birkhoff face,
  only for the endpoint `k=n`;
- Minc's averaging theorem for permanent minimizers on repeated-support
  faces, used to reduce the lifted two-independent-zero and
  `2 x 2`-zero-block-plus-one-zero faces.

The generalized Friedland--Tverberg framework is also presented in:

- S. Friedland and L. Gurvits, *Generalized Friedland--Tverberg inequality:
  applications and extensions*, Electronic Journal of Combinatorics 15
  (2008), R20, arXiv `math/0603410`.

The repeated-support averaging input is:

- H. Minc, *Minimum permanents of doubly stochastic matrices with prescribed
  zero entries*, Linear and Multilinear Algebra 15 (1984), 225-243,
  DOI `10.1080/03081088408817592`.

Pula, Song, and Wanless explicitly use Minc's theorem to obtain the same type
of repeated-support block reduction used for the second lift:

- K. Pula, S.-Z. Song, and I. M. Wanless, *Minimum permanents on two faces of
  the polytope of doubly stochastic matrices*, Linear Algebra and its
  Applications 434 (2011), 232-238, DOI `10.1016/j.laa.2010.08.015`.

## New unconditional material

The following parts are proved in the local note and checked algebraically by
the verifier:

1. the two-level smoothing reduction for the elementary symmetric mean;
2. its exact derivative factorization;
3. the subset-deficit inequality with factor `1-2e/3`;
4. the three-case matching count for the one-zero-face barycentre; and
5. the general subpermanent-to-permanent lift identity;
6. the exact two-zero Sturm bounds in lift orders `19..81` and their
   translation to a one-zero `sigma_(n-1)` floor; and
7. the two-parameter block equations and four-pattern permanent formula for
   the `2 x 2`-zero-block-plus-one-zero face;
8. the exact lens reparameterization, 184 tensor-Bernstein terminal boxes,
   and translation to a one-zero `sigma_(n-2)` floor; and
9. the generic degree-`k` Bernoulli scaling lemma, all 41,551 penultimate
   Hall-cut comparisons, and all 4,781 antepenultimate comparisons.

## Conditional material

For `2 < k < n`, the package assumes for reconnaissance that the barycentre
of the one-zero Birkhoff face minimizes `sigma_k`.  Exact evaluation of the
candidate and positivity of the resulting scalar margins do not prove that
optimization statement.

The package also assumes that a hypothetical boundary competitor has a
positive Li scaling constant.  The original Cheon--Hwang paper states that
many structural Dittert results extend to the generalized functional, but the
precise positive-support and decomposability chain needed here has not yet
been audited line by line.  It therefore remains outside the proved claim.

The penultimate and antepenultimate face floors are unconditional apart from
Minc's published averaging theorem.  Their use to exclude hypothetical
boundary competitors is still conditional on the positive Li-scaling
structural reduction just described.  The broader one-zero-barycentre table
should be cited only as reconnaissance, not as a proof of the Cheon--Hwang
conjecture in those dimensions.
