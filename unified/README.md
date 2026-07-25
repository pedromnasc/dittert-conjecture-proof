# Unified proof architecture

This package is the simplest current exposition of the repository's proof
chain. It does not replace the dimension packages as audit sources; it factors
their common mathematics into four reusable lemmas and isolates the genuinely
exceptional finite certificates.

The main reductions are:

- one symbolic two-independent-zero bound for every `6 <= n <= 16`;
- one subset-deficit inequality for every `8 <= n <= 16`;
- one proper-cut formula covering all 245 ordinary Hall cuts for
  `8 <= n <= 13`, plus three elementary `n=8` rows up to transposition;
- one marginal-cut quadratic for `n=10,11,12,13`;
- one joint-deficit inequality for `n=14,15,16`;
- one support-stationarity lemma in each of dimensions `8` and `9`; and
- one scalar argument removing all 25 `(a,b,p)=(1,1,4)` certificates from
  the attributed dimension-six four-variable layer.

The residual trust boundary is stated rather than obscured: the local `n=4,5`
certificates, the attributed Lu reconstruction for the remaining `n=6,7`
cases, the two support-stationarity reductions for `n=8,9`, the published
structural theorems, and Pang's `n >= 17` preprint.

## Files

- `dittert_unified_proof.pdf` — nine-page unified proof note.
- `dittert_unified_proof.tex` — LaTeX source.
- `verify_unified_reductions.py` — exact standard-library verifier for every
  new common scalar and polynomial reduction.
- `test_unified_package.py` — ordinary/optimized-mode integration test and a
  deliberate-corruption test.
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

## What changed conceptually

The old notes are organized by dimension, which is ideal for independent
auditing but makes the proof look more case-heavy than its mathematics really
is. The unified note is organized by mechanism:

```text
boundary maximizer
  -> shared row/column deficit
  -> either joint scaling (n=14..16)
     or maximal Li scaling (n=8..13)
        -> proper cut: one subset-deficit quadratic
        -> marginal cut: one stationarity quadratic (n=10..13)
                         or one residual support lemma (n=8,9)
```

Dimensions `4,5,6,7` remain base/residual packages, and `n >= 17` remains the
published preprint endpoint. This is therefore a shorter proof architecture,
not a claim that the entire theorem has become self-contained or formally
verified.
