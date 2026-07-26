# Unified proof architecture

This package is the simplest current exposition of the repository's proof
chain. It does not replace the dimension packages as audit sources; it reduces
their common mathematics to a single scalar inequality and isolates the
genuinely exceptional finite certificates.

Everything in the finite range is one contradiction functional,

```text
Psi(u) = M (1-u)^n - gamma_n + Delta(u),   u = 1 - lambda,
```

where `lambda` is Li's scaling constant, `M` is a lower bound for the
permanent of the dominated doubly stochastic matrix, and `Delta` is a lower
bound for the row/column deficit. Only `M` and `Delta` change from case to
case. Three choices of `Delta` are used:

- the quadratic bound `C u^2`, whose minimum has the closed form
  `eta = M - gamma_n - n^2 M^2 / (4 (C + beta M))`;
- the exact arithmetic-geometric bound; and
- the support-cap bound.

The resulting reductions are:

- one symbolic two-independent-zero bound for every `6 <= n <= 16`, which is
  available on *every* Hall cut because the dominated matrix inherits the two
  zeroes;
- one subset-deficit inequality for every `8 <= n <= 16`;
- **one closed-form margin that is positive on 293 of the 295 Hall cuts of
  the dimensions `8 <= n <= 16`**, taken up to transposition;
- one support-cap lemma closing the two open rows, which are the marginal
  cuts of dimensions `8` and `9`; and
- one exact-deficit row removing all 25 `(a,b,p)=(1,1,4)` certificates from
  the attributed dimension-six four-variable layer.

The residual trust boundary is stated rather than obscured: the local `n=4,5`
certificates, the attributed Lu reconstruction for the remaining `n=6,7`
cases, the two residual marginal rows for `n=8,9`, the published structural
theorems, and Pang's `n >= 17` preprint.

## Files

- `dittert_unified_proof.tex` — LaTeX source of the unified proof note.
- `verify_unified_reductions.py` — exact standard-library verifier for every
  common scalar and polynomial reduction.
- `test_unified_package.py` — ordinary/optimized-mode integration test and
  four mutation tests, one per load-bearing ingredient.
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
     -> one master table: eta_n(a,b) > 0 on 293 of 295 Hall cuts, n=8..16
        -> two open rows (n=8, n=9 marginal): same functional, sharper Delta
```

This subsumes four separate arguments of the previous version: the proper-cut
proposition for `8 <= n <= 13`, the three exceptional dimension-eight rows
with `p = 1`, the marginal quadratic for `10 <= n <= 13`, and the
joint-deficit scaling for `14 <= n <= 16`. Dimensions `14,15,16` need no
special treatment at all once the sharp Taylor constant is used.

Two facts make the collapse work, and both are verified exactly:

1. the dominated matrix `B` inherits the two independent zeroes of `A`, so the
   two-zero face bound applies on every cut, not only on marginal ones — and
   it is strictly stronger than the staircase bound at the worst proper cut
   `(a,b) = (1,1)` in every dimension;
2. the sharp Taylor constant `beta = phi(ubar)` with
   `phi(u) = ((1-u)^n - 1 + n u)/u^2` decreasing beats the Bernoulli-style
   `binomial(n,2)(1-ubar)^(n-2)`, which would leave three extra rows open.

Dimensions `4,5,6,7` remain base/residual packages, and `n >= 17` remains the
published preprint endpoint. This is therefore a shorter proof architecture,
not a claim that the entire theorem has become self-contained or formally
verified.
