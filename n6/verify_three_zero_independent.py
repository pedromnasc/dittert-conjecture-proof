#!/usr/bin/env python3
"""Exact verifier for the independent-diagonal complete three-zero family."""
from __future__ import annotations

import argparse
import hashlib
import itertools
import math
from fractions import Fraction
from pathlib import Path

import numpy as np


DEGREE = 6
NVAR = 13
TARGET = Fraction(643, 324)
CASE = "independent_diagonal"
MATRIX_INDICES = (
    (None, 0, 1, 6, 6, 6),
    (2, None, 3, 7, 7, 7),
    (4, 5, None, 8, 8, 8),
    (9, 10, 11, 12, 12, 12),
    (9, 10, 11, 12, 12, 12),
    (9, 10, 11, 12, 12, 12),
)
MULTIPLICITIES = (1, 1, 1, 1, 1, 1, 3, 3, 3, 3, 3, 3, 9)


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
    result = {(0,) * NVAR: Fraction(1)}
    for _ in range(exponent):
        result = multiply(result, polynomial)
    return result


def exact_gap():
    parameters = tuple(
        unit(index, Fraction(6, multiplicity))
        for index, multiplicity in enumerate(MULTIPLICITIES)
    )
    matrix = tuple(
        tuple(None if index is None else parameters[index] for index in row)
        for row in MATRIX_INDICES
    )
    permanent = {}
    for permutation in itertools.permutations(range(6)):
        term = {(0,) * NVAR: Fraction(1)}
        for row, column in enumerate(permutation):
            entry = matrix[row][column]
            if entry is None:
                break
            term = multiply(term, entry)
        else:
            permanent = add(permanent, term)
    row_product = {(0,) * NVAR: Fraction(1)}
    for row in matrix:
        row_product = multiply(
            row_product, add(*(entry for entry in row if entry is not None))
        )
    column_product = {(0,) * NVAR: Fraction(1)}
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
    simplex_sum = add(*(unit(index, Fraction(1)) for index in range(NVAR)))
    return add(
        scale(power(simplex_sum, DEGREE), TARGET),
        scale(row_product, -1),
        scale(column_product, -1),
        permanent,
    )


def variable_group() -> tuple[tuple[int, ...], ...]:
    # Soundness only requires every image used below to be a variable
    # permutation: each transformed factor square is then nonnegative on the
    # orthant.  Matching the intended order-12 action makes the certificate
    # compact and checkable against its archive, while the exact coefficient
    # reconstruction—not an independent derivation of this formula—proves the
    # polynomial identity.
    edges = {
        pair: index
        for index, pair in enumerate(
            ((0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1))
        )
    }
    result = []
    for permutation in itertools.permutations(range(3)):
        for transpose in (False, True):
            image = list(range(NVAR))
            for (row, column), index in edges.items():
                transformed = (permutation[row], permutation[column])
                if transpose:
                    transformed = transformed[::-1]
                image[index] = edges[transformed]
            for index in range(3):
                image[6 + index] = (9 if transpose else 6) + permutation[index]
                image[9 + index] = (6 if transpose else 9) + permutation[index]
            image[12] = 12
            result.append(tuple(image))
    group = tuple(sorted(set(result)))
    if len(group) != 12 or any(sorted(image) != list(range(NVAR)) for image in group):
        raise AssertionError("invalid locally specified symmetry group")
    return group


def transform(exponent: tuple[int, ...], permutation: tuple[int, ...]):
    image = [0] * NVAR
    for index, value in enumerate(exponent):
        image[permutation[index]] = value
    return tuple(image)


def parity_representatives(group, parity_size: int):
    representatives = set()
    for support in itertools.combinations(range(NVAR), parity_size):
        parity = tuple(int(index in support) for index in range(NVAR))
        representatives.add(min(transform(parity, image) for image in group))
    return tuple(sorted(representatives))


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


def verify(path: Path) -> None:
    archive = np.load(path, allow_pickle=False)
    if str(archive["schema"]) != "three-zero-independent-invariant-exact-sos-v1":
        raise AssertionError("unexpected certificate schema")
    if str(archive["case"]) != CASE or int(archive["nvar"]) != NVAR:
        raise AssertionError("independent-diagonal family mismatch")
    denominator_exponent = int(archive["denominator_exponent"])
    if not 1 <= denominator_exponent <= 28:
        raise AssertionError("invalid dyadic exponent")
    square_denominator = 1 << (2 * denominator_exponent)

    group = variable_group()
    archived_group = tuple(
        tuple(int(value) for value in row) for row in archive["group"]
    )
    if archived_group != group:
        raise AssertionError("certificate symmetry-group mismatch")
    expected_parities = []
    expected_degrees = []
    for parity_size in (0, 2, 4):
        representatives = parity_representatives(group, parity_size)
        expected_parities.extend(representatives)
        expected_degrees.extend(
            [(DEGREE - parity_size) // 2] * len(representatives)
        )
    parities = [tuple(int(value) for value in row) for row in archive["parities"]]
    degrees = [int(value) for value in archive["basis_degrees"]]
    if parities != expected_parities or degrees != expected_degrees:
        raise AssertionError("certificate block ordering mismatch")
    expected_keys = {
        "schema",
        "case",
        "nvar",
        "denominator_exponent",
        "group",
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
            for right in range(left, len(basis)):
                value = int(gram[left, right])
                if not value:
                    continue
                if left != right:
                    value *= 2
                beta = basis[right]
                exponent = tuple(
                    parity[index] + alpha[index] + beta[index]
                    for index in range(NVAR)
                )
                for image in group:
                    sos[transform(exponent, image)] += value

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
    print(
        f"SHA-256={sha256(path)} coefficients={len(exponents)} "
        f"blocks={len(parities)} squares={square_count}"
    )
    print(
        f"minimum normalized residual: {minimum} = {float(minimum):.17g} "
        f"at {minimum_exponent}"
    )
    print("INDEPENDENT THREE-ZERO FAMILY CERTIFIED")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "certificate",
        nargs="?",
        type=Path,
        default=Path(__file__).with_name(
            "three_zero_independent_exact_certificate.npz"
        ),
    )
    args = parser.parse_args()
    verify(args.certificate)


if __name__ == "__main__":
    main()
