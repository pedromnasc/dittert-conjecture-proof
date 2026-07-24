#!/usr/bin/env python3
"""Exact verifier for the complete seven-parameter two-zero family.

The certificate is a parity-matched orthant SOS plus a coefficient-positive
residual.  Every proof decision below uses Python integers and Fractions.
NumPy is used only as an archive container.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import math
from fractions import Fraction
from pathlib import Path

import numpy as np


NVAR = 7
DEGREE = 6
TARGET = Fraction(643, 324)
ZERO = (0,) * NVAR


def compositions(total: int, variables: int, prefix: tuple[int, ...] = ()):
    if variables == 1:
        yield prefix + (total,)
        return
    for value in range(total + 1):
        yield from compositions(total - value, variables - 1, prefix + (value,))


def unit(variable: int, coefficient: Fraction):
    exponent = [0] * NVAR
    exponent[variable] = 1
    return {tuple(exponent): coefficient}


def add(*polynomials):
    result = {}
    for polynomial in polynomials:
        for exponent, coefficient in polynomial.items():
            result[exponent] = result.get(exponent, Fraction(0)) + coefficient
    return {exponent: value for exponent, value in result.items() if value}


def scale(polynomial, value: Fraction):
    return {exponent: value * coefficient for exponent, coefficient in polynomial.items()}


def multiply(left, right):
    result = {}
    for alpha, left_value in left.items():
        for beta, right_value in right.items():
            exponent = tuple(a + b for a, b in zip(alpha, beta))
            result[exponent] = result.get(exponent, Fraction(0)) + left_value * right_value
    return {exponent: value for exponent, value in result.items() if value}


def power(polynomial, exponent: int):
    result = {ZERO: Fraction(1)}
    for _ in range(exponent):
        result = multiply(result, polynomial)
    return result


def parameter_polynomials():
    return (
        unit(0, Fraction(6)),
        unit(1, Fraction(3, 2)),
        unit(2, Fraction(6)),
        unit(3, Fraction(3, 2)),
        unit(4, Fraction(3, 2)),
        unit(5, Fraction(3, 2)),
        unit(6, Fraction(3, 8)),
    )


def exact_gap():
    a, b, c, d, e, f, g = parameter_polynomials()
    matrix = (
        (None, a, b, b, b, b),
        (c, None, d, d, d, d),
        (e, f, g, g, g, g),
        (e, f, g, g, g, g),
        (e, f, g, g, g, g),
        (e, f, g, g, g, g),
    )
    permanent = {}
    for permutation in itertools.permutations(range(6)):
        term = {ZERO: Fraction(1)}
        valid = True
        for row, column in enumerate(permutation):
            entry = matrix[row][column]
            if entry is None:
                valid = False
                break
            term = multiply(term, entry)
        if valid:
            permanent = add(permanent, term)

    row_product = {ZERO: Fraction(1)}
    for row in matrix:
        row_product = multiply(
            row_product, add(*(entry for entry in row if entry is not None))
        )
    column_product = {ZERO: Fraction(1)}
    for column in range(6):
        column_product = multiply(
            column_product,
            add(*(matrix[row][column] for row in range(6) if matrix[row][column] is not None)),
        )
    simplex_sum = add(*(unit(index, Fraction(1)) for index in range(NVAR)))
    return add(
        scale(power(simplex_sum, DEGREE), TARGET),
        scale(row_product, -1),
        scale(column_product, -1),
        permanent,
    )


def multinomial(exponent: tuple[int, ...]) -> int:
    result = math.factorial(DEGREE)
    for value in exponent:
        result //= math.factorial(value)
    return result


def integral_gram(factor: np.ndarray) -> np.ndarray:
    if factor.size == 0:
        return np.zeros((factor.shape[0], factor.shape[0]), dtype=np.int64)
    maximum = max(abs(int(value)) for value in factor.ravel())
    bound = maximum * maximum * factor.shape[1]
    if bound > np.iinfo(np.int64).max:
        return factor.astype(object) @ factor.astype(object).T
    factor64 = factor.astype(np.int64, copy=False)
    return factor64 @ factor64.T


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "certificate",
        nargs="?",
        type=Path,
        default=Path(__file__).with_name("seven_parameter_exact_certificate.npz"),
    )
    args = parser.parse_args()
    archive = np.load(args.certificate, allow_pickle=False)
    if str(archive["schema"]) != "seven-parameter-exact-sos-v1":
        raise AssertionError("unexpected certificate schema")
    denominator_exponent = int(archive["denominator_exponent"])
    if not 1 <= denominator_exponent <= 24:
        raise AssertionError("invalid dyadic exponent")
    denominator = 1 << denominator_exponent
    square_denominator = denominator * denominator

    expected_parities = []
    expected_degrees = []
    for parity_size in (0, 2, 4, 6):
        for support in itertools.combinations(range(NVAR), parity_size):
            expected_parities.append(
                tuple(int(index in support) for index in range(NVAR))
            )
            expected_degrees.append((DEGREE - parity_size) // 2)
    parities = [tuple(int(value) for value in row) for row in archive["parities"]]
    degrees = [int(value) for value in archive["basis_degrees"]]
    if parities != expected_parities or degrees != expected_degrees:
        raise AssertionError("certificate block ordering mismatch")
    expected_keys = {
        "schema",
        "denominator_exponent",
        "parities",
        "basis_degrees",
        *(f"factor_{index}" for index in range(len(parities))),
    }
    if set(archive.files) != expected_keys:
        raise AssertionError("unexpected certificate payload")

    exponents = list(compositions(DEGREE, NVAR))
    sos = {exponent: 0 for exponent in exponents}
    square_count = 0
    for block, (parity, degree) in enumerate(zip(parities, degrees)):
        basis = list(compositions(degree, NVAR))
        factor = np.asarray(archive[f"factor_{block}"])
        if factor.ndim != 2 or factor.shape[0] != len(basis):
            raise AssertionError(f"invalid factor shape in block {block}")
        if factor.dtype.kind not in "iu":
            raise AssertionError("factor is not integral")
        gram = integral_gram(factor)
        square_count += factor.shape[1]
        for left, alpha in enumerate(basis):
            for right, beta in enumerate(basis):
                exponent = tuple(
                    parity[index] + alpha[index] + beta[index]
                    for index in range(NVAR)
                )
                sos[exponent] += int(gram[left, right])

    gap = exact_gap()
    if set(gap) != set(exponents):
        raise AssertionError("the exact homogeneous gap lacks a coefficient")
    residuals = {
        exponent: gap[exponent] - Fraction(sos[exponent], square_denominator)
        for exponent in exponents
    }
    if min(residuals.values()) <= 0:
        bad = min(residuals, key=residuals.get)
        raise AssertionError(f"nonpositive residual at {bad}: {residuals[bad]}")
    normalized = {
        exponent: value / multinomial(exponent)
        for exponent, value in residuals.items()
    }
    minimum_exponent = min(normalized, key=normalized.get)
    minimum = normalized[minimum_exponent]

    print("Dittert n=6 seven-parameter exact SOS verifier")
    print("certificate SHA-256:", sha256(args.certificate))
    print("degree-six coefficients checked:", len(exponents))
    print("PSD-by-factor blocks:", len(parities))
    print("dyadic square factors:", square_count)
    print(
        f"minimum normalized residual: {minimum} = {float(minimum):.17g} "
        f"at {minimum_exponent}"
    )
    print("SEVEN-PARAMETER TWO-ZERO FAMILY CERTIFIED")


if __name__ == "__main__":
    main()
