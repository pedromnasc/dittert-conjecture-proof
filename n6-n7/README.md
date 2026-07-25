# Dimensions 6 and 7: attributed independent reconstruction

> **Status:** Attributed working reconstruction, not peer reviewed. This
> package reconstructs and audits Hongyuan Lu's July 2026 computer-assisted
> proof candidate for dimensions `n=6` and `n=7`. Both exact implementations
> and the adversarial tests pass locally. Until the analytic reductions receive
> independent expert review, it must not be described as an independently
> established proof.

For a nonnegative `n x n` matrix `A` whose entries sum to `n`, write

```text
Phi(A) = product(row sums) + product(column sums) - permanent(A).
```

The target inequality is

```text
Phi(A) <= 2 - n! / n^n,
```

with equality only at the matrix whose entries all equal `1/n`.

## Provenance

The mathematical strategy reconstructed here is due to Hongyuan Lu. The exact
source commit, licensing, attribution language, and the boundary between the
source argument and this repository's new audit work are recorded in
[`ATTRIBUTION.md`](ATTRIBUTION.md).

## Package contents

- `dittert_n6_n7_reconstruction.pdf` and `.tex` — attributed proof and audit
  note;
- `verify_dittert_n6_n7.py` — standard-library exact reconstruction;
- `audit_dittert_n6_n7_sympy.py` — separately implemented symbolic audit;
- `test_n6_n7_package.py` — invariant, corruption, and optimized-mode tests;
- `SHA256SUMS` — integrity manifest for the package.

## Reproduce the checks

From the repository root:

```bash
python3 -B n6-n7/verify_dittert_n6_n7.py
python3 -O -B n6-n7/verify_dittert_n6_n7.py
python3 -B -m unittest -v n6-n7/test_n6_n7_package.py
python3 -B n6-n7/audit_dittert_n6_n7_sympy.py
```

The primary verifier and tests need only the Python standard library. The
separate audit uses the pinned NumPy and SymPy versions in
[`../requirements-audit.txt`](../requirements-audit.txt).
Pass `--json` to either verifier for machine-readable exact statistics; the
default output is a concise human-readable summary.

Expected final lines are:

```text
EXACT N=6,7 RECONSTRUCTION CERTIFIED
INDEPENDENT SYMPY/NUMPY N=6,7 AUDIT CERTIFIED
```

## Trust boundary

The programs certify exact rational identities and polynomial positivity.
They cannot by themselves prove that every hypothetical boundary maximizer is
covered by the analytic Hall reductions. That part requires line-by-line human
review of the proof note. Passing software is therefore necessary but not
sufficient evidence for the theorem.

## Licensing

New software in this directory follows the repository's MIT terms. New proof
notes and documentation follow its CC BY 4.0 terms. Attribution to Lu's source
argument must be retained as described in `ATTRIBUTION.md`.
