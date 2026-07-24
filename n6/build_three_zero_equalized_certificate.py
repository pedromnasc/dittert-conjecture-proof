#!/usr/bin/env python3
"""Round a numerical equalized three-zero SOS archive to exact factors."""
from __future__ import annotations

import argparse
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

import search_three_zero_equalized_sos_n6 as search


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--exponent", type=int, default=16)
    args = parser.parse_args()
    if not 1 <= args.exponent <= 24:
        parser.error("--exponent must lie in [1,24]")

    archive = np.load(args.input, allow_pickle=False)
    if str(archive["schema"]) != "three-zero-equalized-parity-sos-v1":
        raise ValueError("unsupported numerical archive")
    case = str(archive["case"])
    if case not in search.FAMILIES:
        raise ValueError("unknown equalized three-zero case")
    if case == "independent_diagonal":
        raise ValueError(
            "use build_three_zero_independent_certificate.py for this family"
        )
    nvar = int(archive["nvar"])
    if nvar != len(search.FAMILIES[case][1]):
        raise ValueError("case/variable-count mismatch")
    parities = np.asarray(archive["parities"], dtype=np.int8)
    basis_degrees = np.asarray(archive["basis_degrees"], dtype=np.int8)
    expected_blocks = sum(
        math.comb(nvar, parity_size)
        for parity_size in range(0, search.DEGREE + 1, 2)
    )
    if len(parities) != expected_blocks or len(basis_degrees) != expected_blocks:
        raise ValueError("unexpected SOS block count")

    denominator = 1 << args.exponent
    payload = {
        "schema": np.asarray("three-zero-equalized-exact-sos-v1"),
        "case": np.asarray(case),
        "nvar": np.asarray(nvar, dtype=np.int8),
        "denominator_exponent": np.asarray(args.exponent, dtype=np.int16),
        "parities": parities,
        "basis_degrees": basis_degrees,
    }
    rounded_factors = []
    for index, degree in enumerate(basis_degrees):
        basis = list(search.compositions(int(degree), nvar))
        gram = np.asarray(archive[f"gram_{index}"], dtype=float)
        if gram.shape != (len(basis), len(basis)):
            raise ValueError(f"invalid Gram shape in block {index}")
        eigenvalues, eigenvectors = np.linalg.eigh((gram + gram.T) / 2)
        positive = eigenvalues > 0
        factor = eigenvectors[:, positive] * np.sqrt(eigenvalues[positive])
        numerator = np.rint(factor * denominator).astype(np.int64)
        numerator = numerator[:, np.any(numerator != 0, axis=0)]
        payload[f"factor_{index}"] = numerator
        rounded_factors.append(numerator)

    exponents = list(search.compositions(search.DEGREE, nvar))
    sos = {exponent: 0 for exponent in exponents}
    for parity_raw, degree, factor in zip(
        parities, basis_degrees, rounded_factors
    ):
        parity = tuple(int(value) for value in parity_raw)
        basis = list(search.compositions(int(degree), nvar))
        gram = factor.astype(object) @ factor.astype(object).T
        for left, alpha in enumerate(basis):
            for right, beta in enumerate(basis):
                exponent = tuple(
                    parity[k] + alpha[k] + beta[k] for k in range(nvar)
                )
                sos[exponent] += int(gram[left, right])
    gap = search.equalized_gap(case)
    square_denominator = denominator * denominator
    residuals = {
        exponent: gap[exponent] - Fraction(sos[exponent], square_denominator)
        for exponent in exponents
    }
    minimum_exponent = min(residuals, key=residuals.get)
    minimum = residuals[minimum_exponent]
    if minimum <= 0:
        raise RuntimeError(
            f"rounding destroyed positivity at {minimum_exponent}: {minimum}"
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **payload)
    print(
        f"case={case} blocks={len(rounded_factors)} "
        f"dyadic-exponent={args.exponent}"
    )
    print(
        f"minimum residual={minimum} at exponent={minimum_exponent} "
        f"(~{float(minimum):.12g})"
    )
    print(f"wrote={args.output}")


if __name__ == "__main__":
    main()
