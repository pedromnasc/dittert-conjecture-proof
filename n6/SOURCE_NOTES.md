# `n=6` contribution and source notes

The spectral-stationarity identities, the exact fully symmetric two-zero
subcase, and an initial degree-eight Jacobian search scaffold were generated
by the repository owner, Pedro Paulo Marques do Nascimento, and collected on
24 July 2026 in an archive named `n6_progress_bundle.zip`. Its SHA-256 digest
was

```text
9b33bad14149512e14115bd3b9c8ba9a9f909eb470d645f79765fa1396e3fd20
```

The integrated documentation is covered by the repository's CC BY 4.0 terms,
and the integrated verifier and search software by its MIT terms, as described
in `LICENSE.md`.

Repository integration made the following changes:

- independently checked the spectral and polynomial identities;
- reproduced the exact SymPy verifier;
- added a direct 720-term permanent expansion to the verifier;
- fixed a C++ compilation error in the degree-eight generator;
- removed a non-invariant ordinary-standard cross column (leaving five valid
  invariant columns rather than the six claimed in the supplied note);
- generated all 94,414 degree-eight monomial orbits;
- added an independent Python spot-audit of generated target and Jacobian
  coefficients; and
- recorded the negative equality-only LP result explicitly, rather than
  presenting the Jacobian columns as a certificate.

Subsequent work in this repository added:

- an exact 64-block SOS certificate for the complete seven-parameter
  two-zero family, checked independently by a literal 720-term permanent
  expansion in `verify_seven_parameter.py`;
- exact 32-block and 64-block SOS certificates excluding the L-shape and
  exceptional-to-ordinary complete three-zero patterns, again checked by
  literal 720-term permanent expansions;
- an exact 86-block group-averaged SOS certificate excluding the remaining
  independent-diagonal complete three-zero pattern, with a separate verifier
  reconstructing all 18,564 coefficients and the literal permanent;
- a persistent column generator for the complete parity-matched degree-six
  cone and its degree-eight lift;
- the complete rank-18 invariant linear-multiplier KKT equality space;
- all 141 degree-two-monomial derivative-inequality orbits;
- three quadratic-SOS multiplier blocks, with their group-compressed maps
  audited against literal group averages; and
- the support-tangent Hessian necessary condition, compressed to one PSD
  block and independently coefficient-audited.

The fixed-zero-pattern equalization step used in
`SYMMETRIC_SUBCASE.md` is Lemma 3.4 of:

G.-S. Cheon and I. M. Wanless, *Some results towards the Dittert conjecture on
permanents*, Linear Algebra and its Applications 436 (2012), 791--801,
[doi:10.1016/j.laa.2010.08.041](https://doi.org/10.1016/j.laa.2010.08.041).

The exact verifiers and spectral note establish closed or necessary
subresults only. They do not constitute a proof of Dittert's conjecture for
`n=6`.
