#!/usr/bin/env python3
"""Round the invariant independent-three-zero SDP to exact dyadic factors."""
from __future__ import annotations

import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np


def integral_gram(factor: np.ndarray) -> np.ndarray:
    if factor.size == 0:
        return np.zeros((factor.shape[0], factor.shape[0]), dtype=np.int64)
    maximum = max(abs(int(value)) for value in factor.ravel())
    bound = maximum * maximum * factor.shape[1]
    if bound > np.iinfo(np.int64).max:
        return factor.astype(object) @ factor.astype(object).T
    factor64 = factor.astype(np.int64, copy=False)
    return factor64 @ factor64.T


def main() -> None:
    import search_three_zero_equalized_sos_n6 as base
    import search_three_zero_independent_sos_n6 as search

    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--exponent", type=int, default=16)
    args = parser.parse_args()
    if not 1 <= args.exponent <= 28:
        parser.error("--exponent must lie in [1,28]")

    archive = np.load(args.input, allow_pickle=False)
    if str(archive["schema"]) != "three-zero-independent-invariant-sos-v1":
        raise ValueError("unsupported numerical archive")
    if str(archive["case"]) != search.CASE or int(archive["nvar"]) != search.NVAR:
        raise ValueError("independent-diagonal family mismatch")
    group = search.variable_group()
    if not np.array_equal(archive["group"], np.asarray(group, dtype=np.int8)):
        raise ValueError("symmetry-group mismatch")

    expected_parities = []
    expected_degrees = []
    for parity_size in (0, 2, 4):
        expected_parities.extend(search.parity_representatives(group, parity_size))
        expected_degrees.extend(
            [(base.DEGREE - parity_size) // 2]
            * len(search.parity_representatives(group, parity_size))
        )
    parities = [tuple(int(value) for value in row) for row in archive["parities"]]
    degrees = [int(value) for value in archive["basis_degrees"]]
    if parities != expected_parities or degrees != expected_degrees:
        raise ValueError("unexpected invariant block ordering")

    denominator = 1 << args.exponent
    payload = {
        "schema": np.asarray("three-zero-independent-invariant-exact-sos-v1"),
        "case": np.asarray(search.CASE),
        "nvar": np.asarray(search.NVAR, dtype=np.int8),
        "denominator_exponent": np.asarray(args.exponent, dtype=np.int16),
        "group": np.asarray(group, dtype=np.int8),
        "parities": np.asarray(parities, dtype=np.int8),
        "basis_degrees": np.asarray(degrees, dtype=np.int8),
    }
    factors = []
    for index, degree in enumerate(degrees):
        basis = list(base.compositions(degree, search.NVAR))
        gram = np.asarray(archive[f"gram_{index}"], dtype=float)
        if gram.shape != (len(basis), len(basis)):
            raise ValueError(f"invalid Gram shape in block {index}")
        eigenvalues, eigenvectors = np.linalg.eigh((gram + gram.T) / 2)
        positive = eigenvalues > 0
        factor = eigenvectors[:, positive] * np.sqrt(eigenvalues[positive])
        numerator = np.rint(factor * denominator).astype(np.int64)
        numerator = numerator[:, np.any(numerator != 0, axis=0)]
        payload[f"factor_{index}"] = numerator
        factors.append(numerator)

    exponents = list(base.compositions(base.DEGREE, search.NVAR))
    sos = {exponent: 0 for exponent in exponents}
    square_count = 0
    for parity, degree, factor in zip(parities, degrees, factors):
        basis = list(base.compositions(degree, search.NVAR))
        gram = integral_gram(factor)
        square_count += factor.shape[1]
        for left, alpha in enumerate(basis):
            for right in range(left, len(basis)):
                value = int(gram[left, right])
                if not value:
                    continue
                if left != right:
                    value *= 2
                beta = basis[right]
                exponent = tuple(
                    parity[index] + alpha[index] + beta[index]
                    for index in range(search.NVAR)
                )
                for image in group:
                    sos[search.transform(exponent, image)] += value

    gap = base.equalized_gap(search.CASE)
    square_denominator = denominator * denominator
    residuals = {
        exponent: gap[exponent] - Fraction(sos[exponent], square_denominator)
        for exponent in exponents
    }
    normalized = {
        exponent: value / base.multinomial(exponent)
        for exponent, value in residuals.items()
    }
    minimum_exponent = min(normalized, key=normalized.get)
    minimum = normalized[minimum_exponent]
    if minimum <= 0:
        raise RuntimeError(
            f"rounding destroyed positivity at {minimum_exponent}: {minimum}"
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **payload)
    print(
        f"blocks={len(factors)} squares={square_count} "
        f"dyadic-exponent={args.exponent}"
    )
    print(
        f"minimum normalized residual={minimum} at {minimum_exponent} "
        f"(~{float(minimum):.12g})"
    )
    print(f"wrote={args.output}")


if __name__ == "__main__":
    main()
