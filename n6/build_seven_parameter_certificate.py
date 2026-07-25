#!/usr/bin/env python3
"""Round a numerical seven-parameter SOS archive to exact dyadic factors."""
from __future__ import annotations

import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np

import search_seven_parameter_sos_n6 as search


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--exponent", type=int, default=16)
    args = parser.parse_args()
    if not 1 <= args.exponent <= 24:
        parser.error("--exponent must lie in [1,24]")

    archive = np.load(args.input, allow_pickle=False)
    if str(archive["schema"]) != "seven-parameter-parity-sos-v1":
        raise ValueError("unsupported numerical archive")
    parities = np.asarray(archive["parities"], dtype=np.int8)
    basis_degrees = np.asarray(archive["basis_degrees"], dtype=np.int8)
    if len(parities) != 64 or len(basis_degrees) != 64:
        raise ValueError("unexpected SOS block count")

    denominator = 1 << args.exponent
    payload: dict[str, np.ndarray] = {
        "schema": np.asarray("seven-parameter-exact-sos-v1"),
        "denominator_exponent": np.asarray(args.exponent, dtype=np.int16),
        "parities": parities,
        "basis_degrees": basis_degrees,
    }
    rounded_factors: list[np.ndarray] = []
    for index, degree in enumerate(basis_degrees):
        basis = list(search.compositions(int(degree), search.NVAR))
        gram = np.asarray(archive[f"gram_{index}"], dtype=float)
        if gram.shape != (len(basis), len(basis)):
            raise ValueError(f"invalid Gram shape in block {index}")
        gram = (gram + gram.T) / 2
        eigenvalues, eigenvectors = np.linalg.eigh(gram)
        positive = eigenvalues > 0
        factor = eigenvectors[:, positive] * np.sqrt(eigenvalues[positive])
        numerator = np.rint(factor * denominator).astype(np.int64)
        numerator = numerator[:, np.any(numerator != 0, axis=0)]
        payload[f"factor_{index}"] = numerator
        rounded_factors.append(numerator)

    # Exact reconstruction before writing: every residual coefficient must be
    # strictly positive.  This is repeated independently by the verifier.
    exponents = list(search.compositions(search.DEGREE, search.NVAR))
    sos = {exponent: 0 for exponent in exponents}
    for parity_raw, degree, factor in zip(
        parities, basis_degrees, rounded_factors
    ):
        parity = tuple(int(value) for value in parity_raw)
        basis = list(search.compositions(int(degree), search.NVAR))
        factor_object = factor.astype(object)
        gram = factor_object @ factor_object.T
        for left, alpha in enumerate(basis):
            for right, beta in enumerate(basis):
                exponent = tuple(
                    parity[k] + alpha[k] + beta[k] for k in range(search.NVAR)
                )
                sos[exponent] += int(gram[left, right])
    gap = search.seven_parameter_gap()
    square_denominator = denominator * denominator
    residuals = {
        exponent: gap.get(exponent, Fraction(0))
        - Fraction(sos[exponent], square_denominator)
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
    print(f"blocks={len(rounded_factors)} dyadic-exponent={args.exponent}")
    print(
        f"minimum residual={minimum} at exponent={minimum_exponent} "
        f"(~{float(minimum):.12g})"
    )
    print(f"wrote={args.output}")


if __name__ == "__main__":
    main()
