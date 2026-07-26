# Sub-Dittert scaling project

This directory starts the extension of the repository's unified scaling
argument to the Cheon--Hwang sub-Dittert problem.

For `2 <= k <= n`, define

```text
E_k(r) = e_k(r) / binomial(n,k)
P_k(A) = sigma_k(A) / binomial(n,k)^2
gamma(n,k) = k! / n^k,
```

where `sigma_k(A)` is the sum of all `k x k` subpermanents.  The conjectured
inequality is

```text
E_k(r) + E_k(c) - P_k(A) <= 2 - gamma(n,k).
```

The endpoint `k=n` is Dittert's problem.  The cases `k<=2` are historically
known.  This package does **not** claim the unresolved intermediate cases.

## What is proved here

The proof note establishes a new elementary-symmetric subset-deficit lemma.
If nonnegative `x_1,...,x_n` have sum `n` and a `d`-subset has sum `d+e`,
where `0 <= e <= 1`, then

```text
1 - e_k(x)/binomial(n,k)
  >= k(k-1)e^2(1-2e/3) / (2(n-1)d(n-d)).
```

The proof is self-contained: smoothing reduces to two levels, the derivative
of the resulting polynomial factors exactly, and Maclaurin's inequality gives
the lower bound.  The quadratic coefficient is sharp at `e=0`.

The package also proves the counting formula for the normalized
`k`-subpermanent sum at the barycentre of the one-zero Birkhoff face.  The
formula is independently checked by an exact matching dynamic program.

At the first new order `k=n-1`, a Friedland-type lift converts `sigma_(n-1)`
into an ordinary permanent of order `n+1`.  The lift's zero and the inherited
one-zero-face constraint are independent, so the unified two-zero permanent
reduction applies.  Exact Sturm certificates prove

```text
P_(n-1)(B) > gamma(n,n-1) * (1 + 1/(2(n+1)^2))
```

on the one-zero Birkhoff face for `18 <= n <= 80`.  With the positive
Li-scaling structural hypothesis stated in the note, this floor and the same
scalar master argument exclude all 41,551 Hall cuts for those 63
penultimate-order pairs.  This result does not assume the one-zero
subpermanent barycentre conjecture.

At `k=n-2`, the lift has order `n+2` and carries a prescribed `2 x 2` zero
block plus the inherited independent zero.  Minc's repeated-support
averaging reduces that face to two parameters.  An exact four-pattern
permanent formula and tensor-Bernstein certificates prove

```text
P_(n-2)(B) > gamma(n,n-2) * (1 + 1/(3n^2))
```

for `18 <= n <= 40`.  The master argument then excludes all 4,781 Hall cuts
for these 23 antepenultimate-order pairs, again without the one-zero
subpermanent barycentre conjecture and subject to the same structural
hypothesis.

## What is conditional

The stronger face statement is not proved here for `2 < k < n`:

```text
Among doubly stochastic B with b[1,1]=0, the sum sigma_k(B)
is minimized at the barycentre of that face.
```

It is true at `k=2` by an exact Frobenius-norm identity and at `k=n` by the
Knopp--Sinkhorn one-zero permanent theorem.  The lift above bypasses it for
the floors needed at `k=n-1` and `k=n-2`, but does not identify the exact
minimizers.
Conditional on its other intermediate cases, and on the required positive
Li-scaling structural reduction, the exact checker closes every Hall cut in
425 `(n,k)` pairs with
`17 <= n <= 40`.  The output calls these margins `CONDITIONAL`; passing the
program is not evidence that the missing face theorem has silently been
proved.

## Files

- `subdittert_scaling_reduction.tex` -- proof note and exact trust boundary.
- `subdittert_scaling_reduction.pdf` -- reproducible build of the proof note.
- `verify_subdittert_reductions.py` -- standard-library exact checker.
- `test_subdittert_package.py` -- ordinary/optimized-mode and mutation tests.
- `SOURCE_NOTES.md` -- provenance and research boundary.
- `SHA256SUMS` -- integrity hashes for the package, excluding the manifest.

## Reproduce

Python 3.10 or newer is sufficient.

```bash
cd subdittert
sha256sum -c SHA256SUMS
python3 -I verify_subdittert_reductions.py
python3 -O -I verify_subdittert_reductions.py
python3 -I test_subdittert_package.py
```

The verifier ends with

```text
PROVED SUBSET-DEFICIT REDUCTION CERTIFIED
PROVED PENULTIMATE FACE MARGINS CERTIFIED
PROVED ANTEPENULTIMATE FACE MARGINS CERTIFIED
CONDITIONAL SUB-DITTERT MARGINS CERTIFIED
SUB-DITTERT REDUCTIONS CERTIFIED
```

No floating-point number is used in a proof decision.  The verifier checks
4,323 exact derivative identities, 10 lift identities by independent dynamic
programs, 35 independent matching-formula cases, 3,159 strict
barycentre-versus-uniform comparisons, 24 literal two-zero permanent checks,
63 two-zero Sturm certificates, and 41,551 penultimate Hall-cut margins.  For
the next lift it checks 110 literal permanents, 184 terminal
tensor-Bernstein boxes, and 4,781 antepenultimate Hall-cut margins, followed
by 104,001 conditional one-zero-face margins.

## Recommended next target

Audit the generalized positive-support/decomposability chain needed for the
Li scaling.  On the face side, apply the same lift at `k=n-3`: it produces a
permanent face with a prescribed `3 x 3` zero block and one further
independent zero.  A strong enough permanent floor there would treat the next
sub-Dittert order without proving the full one-zero subpermanent minimization
conjecture.
