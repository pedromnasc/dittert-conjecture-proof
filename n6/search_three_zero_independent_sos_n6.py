#!/usr/bin/env python3
"""Symmetry-reduced SOS search for the open independent three-zero family.

The complete zero pattern is ``(0,0),(1,1),(2,2)``. Hwang equalization makes
the last three rows equal and the last three columns equal, leaving thirteen
barycentric variables. The objective is invariant under simultaneous S3
permutations of the first three row/column labels and under transposition.

This program averages every parity-matched Gram contribution over that
order-12 group. It therefore needs one PSD block per parity orbit rather than
one per parity vector. Floating-point output is discovery evidence only.
"""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy import sparse

import search_three_zero_equalized_sos_n6 as base


CASE = "independent_diagonal"
NVAR = 13


def variable_group() -> tuple[tuple[int, ...], ...]:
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
        raise AssertionError("invalid independent-diagonal symmetry group")
    return group


def transform(exponent: tuple[int, ...], permutation: tuple[int, ...]):
    image = [0] * len(exponent)
    for index, value in enumerate(exponent):
        image[permutation[index]] = value
    return tuple(image)


def parity_representatives(group, parity_size: int):
    representatives = set()
    for support in itertools.combinations(range(NVAR), parity_size):
        parity = tuple(int(index in support) for index in range(NVAR))
        representatives.add(min(transform(parity, image) for image in group))
    return tuple(sorted(representatives))


def averaged_gram_map(parity, basis, row_index, group):
    rows = []
    columns = []
    values = []
    coordinates = []
    for left in range(len(basis)):
        for right in range(left, len(basis)):
            column = len(coordinates)
            coordinates.append((left, right))
            exponent = tuple(
                parity[index] + basis[left][index] + basis[right][index]
                for index in range(NVAR)
            )
            value = 1.0 if left == right else 2.0
            for image in group:
                rows.append(row_index[transform(exponent, image)])
                columns.append(column)
                values.append(value)
    matrix = sparse.coo_array(
        (values, (rows, columns)),
        shape=(len(row_index), len(coordinates)),
    ).tocsr()
    return matrix, coordinates


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--eps", type=float, default=2e-7)
    parser.add_argument("--max-iters", type=int, default=100_000)
    parser.add_argument("--solver", choices=("SCS", "CLARABEL"), default="SCS")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    group = variable_group()
    exponents = list(base.compositions(base.DEGREE, NVAR))
    row_index = {exponent: index for index, exponent in enumerate(exponents)}
    gap = base.equalized_gap(CASE)
    if set(gap) != set(exponents):
        raise AssertionError("the homogeneous independent-diagonal gap is incomplete")
    target = np.asarray([float(gap[exponent]) for exponent in exponents])
    row_scale = np.asarray([base.multinomial(exponent) for exponent in exponents])
    for image in group:
        if any(
            gap[transform(exponent, image)] != coefficient
            for exponent, coefficient in gap.items()
        ):
            raise AssertionError("the exact target is not group invariant")

    grams = []
    parities = []
    basis_degrees = []
    coefficient_maps = []
    upper_parts = []
    constraints = []
    orbit_counts = {}
    # Parity-size-six blocks have a scalar Gram and can only decrease one
    # residual coefficient. They are identically zero in an optimum.
    for parity_size in (0, 2, 4):
        basis_degree = (base.DEGREE - parity_size) // 2
        basis = list(base.compositions(basis_degree, NVAR))
        representatives = parity_representatives(group, parity_size)
        orbit_counts[parity_size] = len(representatives)
        for parity in representatives:
            matrix = cp.Variable((len(basis), len(basis)), symmetric=True)
            coefficient_map, coordinates = averaged_gram_map(
                parity, basis, row_index, group
            )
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
    problem = cp.Problem(cp.Maximize(margin), constraints)
    if args.solver == "SCS":
        problem.solve(
            solver="SCS",
            eps=args.eps,
            max_iters=args.max_iters,
            acceleration_lookback=20,
            verbose=args.verbose,
        )
    else:
        problem.solve(
            solver="CLARABEL",
            max_iter=args.max_iters,
            tol_gap_abs=args.eps,
            tol_gap_rel=args.eps,
            tol_feas=args.eps,
            verbose=args.verbose,
        )
    print(
        f"case={CASE} status={problem.status} margin={margin.value!r} "
        f"orbit-blocks={orbit_counts}"
    )
    if margin.value is None:
        raise RuntimeError("the SDP returned no margin")

    payload = {
        "schema": np.asarray("three-zero-independent-invariant-sos-v1"),
        "case": np.asarray(CASE),
        "nvar": np.asarray(NVAR, dtype=np.int8),
        "status": np.asarray(problem.status),
        "margin": np.asarray(margin.value),
        "group": np.asarray(group, dtype=np.int8),
        "parities": np.asarray(parities, dtype=np.int8),
        "basis_degrees": np.asarray(basis_degrees, dtype=np.int8),
    }
    for index, matrix in enumerate(grams):
        payload[f"gram_{index}"] = np.asarray(matrix.value)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **payload)
    print(
        f"wrote={args.output} blocks={len(grams)} coefficients={len(exponents)}"
    )


if __name__ == "__main__":
    main()
