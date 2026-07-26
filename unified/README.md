# Unified proof architecture

This package is the simplest current exposition of the repository's proof
chain. It does not replace the dimension packages as audit sources; it turns
their common mathematics into a reusable scalar exclusion and isolates the
genuinely exceptional finite certificates.

Everything in the finite range is one contradiction functional,

```text
Psi(u) = M (1-u)^n - gamma_n + Delta(u),   u = 1 - lambda,
```

where `lambda` is Li's scaling constant, `M` is a lower bound for the
permanent of the dominated doubly stochastic matrix, and `Delta` is a lower
bound for the row/column deficit. The universal first pass, for homogeneity
degree `d >= 1`, is simply

```text
(1-u)^d >= 1-du,  Delta(u) >= C u^2
    => Psi(u) >= M - Gamma - d^2 M^2/(4C).
```

It works without localization or a finite table whenever the final margin is
positive. The refinements used for the small core are:

- the sharp quadratic remainder, whose minimum has the closed form
  `eta = M - gamma_n - n^2 M^2 / (4 (C + beta M))`;
- the exact arithmetic-geometric bound; and
- the support-cap bound.

The resulting reductions are:

- one symbolic two-independent-zero bound for every `6 <= n <= 10`, which is
  available on *every* Hall cut because the dominated matrix inherits the two
  zeroes;
- one subset-deficit inequality for every `n >= 8`;
- **one Bernoulli margin excluding every Hall cut in every dimension
  `n >= 11`**;
- one sharp finite-core margin that is positive on 49 of the 51 Hall cuts of
  dimensions `8 <= n <= 10`, taken up to transposition;
- one support-cap lemma closing the two open rows, which are the marginal
  cuts of dimensions `8` and `9`; and
- one exact-deficit row removing all 25 `(a,b,p)=(1,1,4)` certificates from
  the attributed dimension-six four-variable layer.

The residual trust boundary is stated rather than obscured: the local `n=4,5`
certificates, the attributed Lu reconstruction for the remaining `n=6,7`
cases, the two residual marginal rows for `n=8,9`, the published structural
theorems, and the classical Knopp--Sinkhorn and Hwang permanent-floor inputs.

## Files

- `dittert_unified_proof.tex` — LaTeX source of the unified proof note.
- `verify_unified_reductions.py` — exact standard-library verifier for every
  common scalar and polynomial reduction.
- `test_unified_package.py` — ordinary/optimized-mode integration test and
  five mutation tests, one per load-bearing ingredient.
- `SOURCE_NOTES.md` — precise provenance and verification boundary.
- `SHA256SUMS` — integrity hashes for this package, excluding the manifest.

## Reproduce

Python 3.10 or newer is sufficient; no third-party package is required.

```bash
cd unified
sha256sum -c SHA256SUMS
python3 -I verify_unified_reductions.py
python3 -O -I verify_unified_reductions.py
python3 -I test_unified_package.py
```

The verifier ends with:

```text
UNIFIED REDUCTIONS CERTIFIED
```

The tests must report `OK`. No floating-point value is used in a correctness
decision. Decimal output is diagnostic only.

To build the note, run `pdflatex dittert_unified_proof.tex` twice. The
previously committed PDF was built from the older, case-split source; it was
removed rather than left to contradict the current text. Regenerate it and add
its hash to `SHA256SUMS` if a built artifact is wanted in the tree.

## What changed conceptually

The old notes are organized by dimension, which is ideal for independent
auditing but makes the proof look far more case-heavy than its mathematics
really is. The unified note is organized by mechanism, and the mechanism is
now a single inequality:

```text
boundary maximizer
  -> shared row/column deficit
  -> maximal Li scaling  (lambda B <= A, B doubly stochastic)
     -> Bernoulli exclusion: every cut for n>=11
     -> 51-row finite core for n=8..10
        -> 49 rows close directly
        -> two open rows (n=8, n=9 marginal): same functional, sharper Delta
```

This subsumes the previous proper-cut proposition, three exceptional
dimension-eight endpoint certificates, marginal quadratics, joint-deficit
scaling, and the separate `n >= 17` endpoint. Dimensions `n >= 11` now need no
two-zero Sturm computation or Taylor localization at all.

Two facts make the collapse work, and both are verified exactly:

1. for `n >= 11`, the Knopp--Sinkhorn one-zero floor closes marginal cuts and
   Hwang's staircase floor closes proper cuts under the same Bernoulli margin;
2. the dominated matrix `B` inherits the two independent zeroes of `A`, so a
   stronger two-zero face bound is available throughout the finite core; and
3. the sharp Taylor constant `beta = phi(ubar)` with
   `phi(u) = ((1-u)^n - 1 + n u)/u^2` decreasing beats the Bernoulli-style
   `binomial(n,2)(1-ubar)^(n-2)`, which would leave three extra rows open.

Dimensions `4,5,6,7` remain base/residual packages. This is therefore a
shorter and more reusable proof architecture, not a claim that the entire
theorem has become self-contained or formally verified.
