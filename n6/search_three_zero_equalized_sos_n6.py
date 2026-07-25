#!/usr/bin/env python3
"""Search exact-size SOS cones for equalized three-zero n=6 families.

After fixing the independent zeroes (0,0) and (1,1), an additional zero has
three face-group types. Hwang's same-zero-pattern averaging reduces them to
families of different sizes:

``l_shape``
    additional zero (0,1), six barycentric parameters;
``exceptional_ordinary``
    additional zero (0,2), seven barycentric parameters.
``independent_diagonal``
    additional zero (2,2), thirteen barycentric parameters; this remaining
    family is handled more efficiently by the separate symmetry-reduced
    search and exact certificate.

This program searches the complete degree-six parity-matched orthant SOS cone
for any family. Floating-point output is discovery evidence only.
"""
from __future__ import annotations

import argparse
import itertools
import math
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy import sparse


DEGREE = 6
TARGET = Fraction(643, 324)
FAMILIES = {
    # Matrix parameter indices and total cell multiplicities.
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
    "independent_diagonal": (
        (
            (None, 0, 1, 6, 6, 6),
            (2, None, 3, 7, 7, 7),
            (4, 5, None, 8, 8, 8),
            (9, 10, 11, 12, 12, 12),
            (9, 10, 11, 12, 12, 12),
            (9, 10, 11, 12, 12, 12),
        ),
        (1, 1, 1, 1, 1, 1, 3, 3, 3, 3, 3, 3, 9),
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


def equalized_gap(case: str):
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


def gram_map(parity, basis, row_index):
    rows = []
    columns = []
    values = []
    coordinates = []
    for left in range(len(basis)):
        for right in range(left, len(basis)):
            exponent = tuple(
                parity[index] + basis[left][index] + basis[right][index]
                for index in range(len(parity))
            )
            coordinates.append((left, right))
            rows.append(row_index[exponent])
            columns.append(len(coordinates) - 1)
            values.append(1.0 if left == right else 2.0)
    return (
        sparse.csr_array(
            (values, (rows, columns)),
            shape=(len(row_index), len(coordinates)),
        ),
        coordinates,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=tuple(FAMILIES))
    parser.add_argument("--eps", type=float, default=2e-7)
    parser.add_argument("--max-iters", type=int, default=100_000)
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument(
        "--warm-start",
        type=Path,
        help="initialize Gram matrices from an earlier numerical archive",
    )
    parser.add_argument(
        "--omit-singletons",
        action="store_true",
        help=(
            "fix parity-size-six scalar blocks to zero; these blocks can only "
            "decrease one residual coefficient and are zero in an optimum"
        ),
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    nvar = len(FAMILIES[args.case][1])
    exponents = list(compositions(DEGREE, nvar))
    row_index = {exponent: index for index, exponent in enumerate(exponents)}
    gap = equalized_gap(args.case)
    if set(gap) != set(exponents):
        raise AssertionError("the homogeneous equalized gap lacks a coefficient")
    target = np.asarray([float(gap[exponent]) for exponent in exponents])
    row_scale = np.asarray([multinomial(exponent) for exponent in exponents])

    grams = []
    parities = []
    basis_degrees = []
    constraints = []
    coefficient_maps = []
    upper_parts = []
    for parity_size in range(0, DEGREE + 1, 2):
        basis_degree = (DEGREE - parity_size) // 2
        basis = list(compositions(basis_degree, nvar))
        for support in itertools.combinations(range(nvar), parity_size):
            parity = tuple(int(index in support) for index in range(nvar))
            if args.omit_singletons and parity_size == DEGREE:
                grams.append(cp.Constant(np.zeros((1, 1))))
                parities.append(parity)
                basis_degrees.append(basis_degree)
                continue
            matrix = cp.Variable((len(basis), len(basis)), symmetric=True)
            coefficient_map, coordinates = gram_map(parity, basis, row_index)
            triangular = np.triu_indices(len(basis))
            if list(zip(*triangular)) != coordinates:
                raise AssertionError("upper-triangle coordinate ordering mismatch")
            coefficient_maps.append(coefficient_map)
            upper_parts.append(matrix[triangular])
            constraints.append(matrix >> 0)
            grams.append(matrix)
            parities.append(parity)
            basis_degrees.append(basis_degree)

    represented = sparse.hstack(coefficient_maps, format="csr") @ cp.hstack(upper_parts)
    margin = cp.Variable()
    constraints.append((target - represented) / row_scale >= margin)
    if args.warm_start is not None:
        archive = np.load(args.warm_start, allow_pickle=False)
        if str(archive["schema"]) != "three-zero-equalized-parity-sos-v1":
            raise ValueError("unsupported warm-start archive")
        if str(archive["case"]) != args.case or int(archive["nvar"]) != nvar:
            raise ValueError("warm-start family mismatch")
        if not np.array_equal(
            archive["parities"], np.asarray(parities, dtype=np.int8)
        ) or not np.array_equal(
            archive["basis_degrees"], np.asarray(basis_degrees, dtype=np.int8)
        ):
            raise ValueError("warm-start block ordering mismatch")
        for index, gram in enumerate(grams):
            if isinstance(gram, cp.Variable):
                value = np.asarray(archive[f"gram_{index}"], dtype=float)
                if value.shape != gram.shape:
                    raise ValueError(f"warm-start Gram shape mismatch in block {index}")
                gram.value = (value + value.T) / 2
        margin.value = float(archive["margin"])
    problem = cp.Problem(cp.Maximize(margin), constraints)
    problem.solve(
        solver="SCS",
        eps=args.eps,
        max_iters=args.max_iters,
        acceleration_lookback=20,
        warm_start=args.warm_start is not None,
        verbose=args.verbose,
    )
    print(f"case={args.case} status={problem.status} margin={margin.value!r}")
    if margin.value is None:
        raise RuntimeError("the SDP returned no margin")

    payload = {
        "schema": np.asarray("three-zero-equalized-parity-sos-v1"),
        "case": np.asarray(args.case),
        "nvar": np.asarray(nvar, dtype=np.int8),
        "status": np.asarray(problem.status),
        "margin": np.asarray(margin.value),
        "parities": np.asarray(parities, dtype=np.int8),
        "basis_degrees": np.asarray(basis_degrees, dtype=np.int8),
    }
    for index, matrix in enumerate(grams):
        payload[f"gram_{index}"] = np.asarray(matrix.value)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **payload)
    print(f"wrote={args.output} blocks={len(grams)} coefficients={len(exponents)}")


if __name__ == "__main__":
    main()
