#!/usr/bin/env python3
"""Exact verifier for two equalized complete three-zero n=6 families."""
from __future__ import annotations

import argparse
import hashlib
import itertools
import math
from fractions import Fraction
from pathlib import Path

import numpy as np


DEGREE = 6
TARGET = Fraction(643, 324)
FAMILIES = {
    "l_shape": (
        (
            (None, None, 0, 0, 0, 0),
            (1, None, 2, 2, 2, 2),
            (3, 4, 5, 5, 5, 5),
            (3, 4, 5, 5, 5, 5),
            (3, 4, 5, 5, 5, 5),
            (3, 4, 5, 5, 5, 5),
        ),
        (4, 1, 4, 4, 4, 16),
    ),
    "exceptional_ordinary": (
        (
            (None, 0, None, 1, 1, 1),
            (2, None, 2, 3, 3, 3),
            (4, 5, 4, 6, 6, 6),
            (4, 5, 4, 6, 6, 6),
            (4, 5, 4, 6, 6, 6),
            (4, 5, 4, 6, 6, 6),
        ),
        (1, 3, 2, 3, 8, 4, 12),
    ),
}


def compositions(total: int, variables: int, prefix: tuple[int, ...] = ()):
    if variables == 1:
        yield prefix + (total,)
        return
    for value in range(total + 1):
        yield from compositions(total - value, variables - 1, prefix + (value,))


def unit(nvar: int, variable: int, coefficient: Fraction):
    exponent = [0] * nvar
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


def power(polynomial, exponent: int, nvar: int):
    result = {(0,) * nvar: Fraction(1)}
    for _ in range(exponent):
        result = multiply(result, polynomial)
    return result


def exact_gap(case: str):
    matrix_indices, multiplicities = FAMILIES[case]
    nvar = len(multiplicities)
    parameters = tuple(
        unit(nvar, index, Fraction(6, multiplicity))
        for index, multiplicity in enumerate(multiplicities)
    )
    matrix = tuple(
        tuple(None if index is None else parameters[index] for index in row)
        for row in matrix_indices
    )
    permanent = {}
    for permutation in itertools.permutations(range(6)):
        term = {(0,) * nvar: Fraction(1)}
        for row, column in enumerate(permutation):
            entry = matrix[row][column]
            if entry is None:
                break
            term = multiply(term, entry)
        else:
            permanent = add(permanent, term)
    row_product = {(0,) * nvar: Fraction(1)}
    for row in matrix:
        row_product = multiply(
            row_product, add(*(entry for entry in row if entry is not None))
        )
    column_product = {(0,) * nvar: Fraction(1)}
    for column in range(6):
        column_product = multiply(
            column_product,
            add(
                *(
                    matrix[row][column]
                    for row in range(6)
                    if matrix[row][column] is not None
                )
            ),
        )
    simplex_sum = add(
        *(unit(nvar, index, Fraction(1)) for index in range(nvar))
    )
    return add(
        scale(power(simplex_sum, DEGREE, nvar), TARGET),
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


def verify(path: Path) -> str:
    archive = np.load(path, allow_pickle=False)
    if str(archive["schema"]) != "three-zero-equalized-exact-sos-v1":
        raise AssertionError("unexpected certificate schema")
    case = str(archive["case"])
    if case not in FAMILIES:
        raise AssertionError("unknown equalized three-zero case")
    nvar = int(archive["nvar"])
    if nvar != len(FAMILIES[case][1]):
        raise AssertionError("case/variable-count mismatch")
    denominator_exponent = int(archive["denominator_exponent"])
    if not 1 <= denominator_exponent <= 24:
        raise AssertionError("invalid dyadic exponent")
    square_denominator = 1 << (2 * denominator_exponent)

    expected_parities = []
    expected_degrees = []
    for parity_size in range(0, DEGREE + 1, 2):
        for support in itertools.combinations(range(nvar), parity_size):
            expected_parities.append(
                tuple(int(index in support) for index in range(nvar))
            )
            expected_degrees.append((DEGREE - parity_size) // 2)
    parities = [tuple(int(value) for value in row) for row in archive["parities"]]
    degrees = [int(value) for value in archive["basis_degrees"]]
    if parities != expected_parities or degrees != expected_degrees:
        raise AssertionError("certificate block ordering mismatch")
    expected_keys = {
        "schema",
        "case",
        "nvar",
        "denominator_exponent",
        "parities",
        "basis_degrees",
        *(f"factor_{index}" for index in range(len(parities))),
    }
    if set(archive.files) != expected_keys:
        raise AssertionError("unexpected certificate payload")

    exponents = list(compositions(DEGREE, nvar))
    sos = {exponent: 0 for exponent in exponents}
    square_count = 0
    for block, (parity, degree) in enumerate(zip(parities, degrees)):
        basis = list(compositions(degree, nvar))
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
                    for index in range(nvar)
                )
                sos[exponent] += int(gram[left, right])

    gap = exact_gap(case)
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
    print(
        f"case={case} SHA-256={sha256(path)} coefficients={len(exponents)} "
        f"blocks={len(parities)} squares={square_count}"
    )
    print(
        f"case={case} minimum normalized residual: {minimum} "
        f"= {float(minimum):.17g} at {minimum_exponent}"
    )
    return case


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("certificates", nargs="*", type=Path)
    args = parser.parse_args()
    paths = args.certificates or [
        Path(__file__).with_name("three_zero_l_shape_exact_certificate.npz"),
        Path(__file__).with_name(
            "three_zero_exceptional_ordinary_exact_certificate.npz"
        ),
    ]
    cases = [verify(path) for path in paths]
    if set(cases) != set(FAMILIES) or len(cases) != len(FAMILIES):
        raise AssertionError("the two expected three-zero cases were not both checked")
    print("TWO EQUALIZED THREE-ZERO FAMILIES CERTIFIED")


if __name__ == "__main__":
    main()
