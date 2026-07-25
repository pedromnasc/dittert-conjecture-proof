#!/usr/bin/env python3
"""Search an exact-size SOS cone for the seven-parameter two-zero family.

For the complete zero pattern consisting of the two prescribed independent
zeroes, Hwang's equalization reduces a maximizing matrix to seven nonnegative
parameters.  After scaling those parameters to barycentric coordinates
``y[0],...,y[6]``, this program searches the complete degree-six
parity-matched orthant SOS cone

    H = sum_{|p| even} y^p m_{(6-|p|)/2}^T Q_p m_{(6-|p|)/2} + R,

where ``p`` is square-free, every ``Q_p`` is positive semidefinite, and ``R``
has positive coefficients.  This is a discovery program: floating-point SDP
output is not a proof and must be rounded and independently verified.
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


NVAR = 7
DEGREE = 6
ZERO = (0,) * NVAR
TARGET = Fraction(643, 324)


def compositions(total: int, variables: int, prefix: tuple[int, ...] = ()):
    if variables == 1:
        yield prefix + (total,)
        return
    for value in range(total + 1):
        yield from compositions(total - value, variables - 1, prefix + (value,))


def unit(variable: int, coefficient: Fraction) -> dict[tuple[int, ...], Fraction]:
    exponent = [0] * NVAR
    exponent[variable] = 1
    return {tuple(exponent): coefficient}


def add(*polynomials: dict[tuple[int, ...], Fraction]):
    result: dict[tuple[int, ...], Fraction] = {}
    for polynomial in polynomials:
        for exponent, coefficient in polynomial.items():
            result[exponent] = result.get(exponent, Fraction(0)) + coefficient
    return {exponent: value for exponent, value in result.items() if value}


def scale(polynomial: dict[tuple[int, ...], Fraction], value: Fraction):
    return {exponent: value * coefficient for exponent, coefficient in polynomial.items()}


def multiply(
    left: dict[tuple[int, ...], Fraction],
    right: dict[tuple[int, ...], Fraction],
):
    result: dict[tuple[int, ...], Fraction] = {}
    for alpha, left_value in left.items():
        for beta, right_value in right.items():
            exponent = tuple(a + b for a, b in zip(alpha, beta))
            result[exponent] = result.get(exponent, Fraction(0)) + left_value * right_value
    return {exponent: value for exponent, value in result.items() if value}


def power(polynomial: dict[tuple[int, ...], Fraction], exponent: int):
    result = {ZERO: Fraction(1)}
    for _ in range(exponent):
        result = multiply(result, polynomial)
    return result


def seven_parameter_gap() -> dict[tuple[int, ...], Fraction]:
    # y records the seven parameter contributions to the total mass:
    # (a,4b,c,4d,4e,4f,16g) = 6y.
    a = unit(0, Fraction(6))
    b = unit(1, Fraction(3, 2))
    c = unit(2, Fraction(6))
    d = unit(3, Fraction(3, 2))
    e = unit(4, Fraction(3, 2))
    f = unit(5, Fraction(3, 2))
    g = unit(6, Fraction(3, 8))

    row_product = multiply(
        multiply(add(a, scale(b, 4)), add(c, scale(d, 4))),
        power(add(e, f, scale(g, 4)), 4),
    )
    column_product = multiply(
        multiply(add(c, scale(e, 4)), add(a, scale(f, 4))),
        power(add(b, d, scale(g, 4)), 4),
    )
    permanent_core = add(
        multiply(multiply(a, c), power(g, 2)),
        scale(multiply(multiply(multiply(a, d), e), g), 4),
        scale(multiply(multiply(multiply(b, c), f), g), 4),
        scale(multiply(multiply(multiply(b, d), e), f), 12),
    )
    permanent = scale(multiply(power(g, 2), permanent_core), 24)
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


def gram_map(
    parity: tuple[int, ...],
    basis: list[tuple[int, ...]],
    row_index: dict[tuple[int, ...], int],
):
    rows: list[int] = []
    columns: list[int] = []
    values: list[float] = []
    coordinates: list[tuple[int, int]] = []
    for left in range(len(basis)):
        for right in range(left, len(basis)):
            exponent = tuple(
                parity[index] + basis[left][index] + basis[right][index]
                for index in range(NVAR)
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
    parser.add_argument("--eps", type=float, default=2e-7)
    parser.add_argument("--max-iters", type=int, default=100_000)
    parser.add_argument("--output", type=Path, default=Path("seven_parameter_sos.npz"))
    args = parser.parse_args()

    exponents = list(compositions(DEGREE, NVAR))
    row_index = {exponent: index for index, exponent in enumerate(exponents)}
    gap = seven_parameter_gap()
    if set(gap) - set(row_index):
        raise AssertionError("gap is not homogeneous of degree six")
    target = np.asarray([float(gap.get(exponent, 0)) for exponent in exponents])
    row_scale = np.asarray([multinomial(exponent) for exponent in exponents], dtype=float)

    represented = cp.Constant(np.zeros(len(exponents)))
    grams: list[cp.Variable] = []
    parities: list[tuple[int, ...]] = []
    bases: list[list[tuple[int, ...]]] = []
    constraints = []
    for parity_size in (0, 2, 4, 6):
        basis = list(compositions((DEGREE - parity_size) // 2, NVAR))
        for support in itertools.combinations(range(NVAR), parity_size):
            parity = tuple(int(index in support) for index in range(NVAR))
            matrix = cp.Variable((len(basis), len(basis)), symmetric=True)
            coefficient_map, coordinates = gram_map(parity, basis, row_index)
            upper = cp.hstack([matrix[left, right] for left, right in coordinates])
            represented = represented + coefficient_map @ upper
            constraints.append(matrix >> 0)
            grams.append(matrix)
            parities.append(parity)
            bases.append(basis)

    margin = cp.Variable()
    constraints.append((target - represented) / row_scale >= margin)
    problem = cp.Problem(cp.Maximize(margin), constraints)
    problem.solve(
        solver="SCS",
        eps=args.eps,
        max_iters=args.max_iters,
        acceleration_lookback=20,
        verbose=True,
    )
    print(f"status={problem.status} margin={margin.value!r}")
    if margin.value is None:
        raise RuntimeError("the SDP returned no margin")

    payload: dict[str, np.ndarray] = {
        "schema": np.asarray("seven-parameter-parity-sos-v1"),
        "status": np.asarray(problem.status),
        "margin": np.asarray(margin.value),
        "exponents": np.asarray(exponents, dtype=np.int8),
        "target": target,
        "parities": np.asarray(parities, dtype=np.int8),
        "basis_degrees": np.asarray([sum(basis[0]) for basis in bases], dtype=np.int8),
    }
    for index, matrix in enumerate(grams):
        payload[f"gram_{index}"] = np.asarray(matrix.value)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **payload)
    print(f"wrote={args.output} blocks={len(grams)}")


if __name__ == "__main__":
    main()
