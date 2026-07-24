#!/usr/bin/env python3
"""Independently spot-audit generated degree-eight Jacobian rows.

The audit reconstructs F's 64,296 square-free hyperedges and obtains the
Jacobian coefficients directly from S*dF/dx_v-6F. It deliberately does not
import or reproduce the C++ generator's edge-subset coefficient routine.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import math
import random
from collections import Counter
from pathlib import Path


N = 6
ZEROS = {(0, 0), (1, 1)}
CELLS = tuple(
    (i, j) for i in range(N) for j in range(N) if (i, j) not in ZEROS
)
INDEX = {cell: variable for variable, cell in enumerate(CELLS)}
VARIABLES = len(CELLS)
TARGET_DENOMINATOR = 15_116_544
JACOBIAN_COLUMNS = (
    "j_sp_diag",
    "j_sp_cross",
    "j_con_diag",
    "j_con_cross",
    "j_std_diag",
)


def f_edges() -> set[tuple[int, ...]]:
    row_edges = {
        tuple(sorted(INDEX[(i, columns[i])] for i in range(N)))
        for columns in itertools.product(range(N), repeat=N)
        if all((i, columns[i]) in INDEX for i in range(N))
    }
    column_edges = {
        tuple(sorted(INDEX[(rows[j], j)] for j in range(N)))
        for rows in itertools.product(range(N), repeat=N)
        if all((rows[j], j) in INDEX for j in range(N))
    }
    # A permutation edge occurs in R, C, and -P, hence still has coefficient 1.
    return row_edges | column_edges


EDGES = f_edges()


def remove_variables(
    monomial: tuple[int, ...], *variables: int
) -> tuple[int, ...] | None:
    counts = Counter(monomial)
    for variable in variables:
        counts[variable] -= 1
        if counts[variable] < 0:
            return None
    return tuple(
        variable
        for variable in range(VARIABLES)
        for _ in range(counts[variable])
    )


def kkt_coefficient(variable: int, monomial: tuple[int, ...]) -> int:
    """Coefficient of S*dF/dx_variable-6F at a degree-six monomial."""
    coefficient = -6 * int(monomial in EDGES)
    for s_variable in set(monomial):
        derivative_term = remove_variables(monomial, s_variable)
        if derivative_term is None:
            raise AssertionError("failed to remove S variable")
        edge = tuple(sorted((*derivative_term, variable)))
        coefficient += int(edge in EDGES)
    return coefficient


def component_kernels() -> tuple[list[list[int]], ...]:
    special = (1, -1, 0, 0, 0, 0)
    contrast = (2, 2, -1, -1, -1, -1)
    result = [
        [[vector[i] * vector[j] for j in range(N)] for i in range(N)]
        for vector in (special, contrast)
    ]
    ordinary = [[0] * N for _ in range(N)]
    for i in range(2, N):
        for j in range(2, N):
            ordinary[i][j] = 3 if i == j else -1
    result.append(ordinary)
    return tuple(result)


def direct_jacobian(monomial: tuple[int, ...]) -> tuple[int, ...]:
    values: list[int] = []
    for component, kernel in enumerate(component_kernels()):
        diagonal = 0
        cross = 0
        for left in range(VARIABLES):
            row_left, column_left = CELLS[left]
            for kkt_variable in range(VARIABLES):
                row_kkt, column_kkt = CELLS[kkt_variable]
                remainder = remove_variables(monomial, left, kkt_variable)
                if remainder is None:
                    continue
                coefficient = kkt_coefficient(kkt_variable, remainder)
                diagonal -= (
                    kernel[row_left][row_kkt]
                    + kernel[column_left][column_kkt]
                ) * coefficient
                cross -= (
                    kernel[row_left][column_kkt]
                    + kernel[column_left][row_kkt]
                ) * coefficient
        values.append(diagonal)
        if component < 2:
            values.append(cross)
    return tuple(values)


def audit_actions() -> tuple[tuple[int, ...], ...]:
    """Return generators that test the independent face symmetries."""
    specifications = (
        ((0, 1, 3, 2, 4, 5), (0, 1, 2, 3, 4, 5), False),
        ((0, 1, 2, 3, 4, 5), (0, 1, 3, 2, 4, 5), False),
        ((1, 0, 2, 3, 4, 5), (1, 0, 2, 3, 4, 5), False),
        ((0, 1, 2, 3, 4, 5), (0, 1, 2, 3, 4, 5), True),
    )
    actions = []
    for row_map, column_map, transpose in specifications:
        action = []
        for i, j in CELLS:
            image = (row_map[i], column_map[j])
            if transpose:
                image = image[::-1]
            action.append(INDEX[image])
        actions.append(tuple(action))
    return tuple(actions)


def direct_target(monomial: tuple[int, ...]) -> tuple[int, int, int]:
    counts = Counter(monomial)
    multinomial = math.factorial(8)
    for count in counts.values():
        multinomial //= math.factorial(count)
    edge_pair = 0
    for edge in EDGES:
        remainder = remove_variables(monomial, *edge)
        if remainder is not None:
            edge_pair += 1 if remainder[0] == remainder[1] else 2
    return (
        multinomial,
        edge_pair,
        643 * multinomial - TARGET_DENOMINATOR * edge_pair,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    parser.add_argument("--samples", type=int, default=30)
    args = parser.parse_args()
    if args.samples < 6:
        raise ValueError("--samples must be at least 6")

    with args.csv.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 94_414:
        raise AssertionError(f"unexpected orbit-row count {len(rows)}")

    random.seed(20260724)
    random_count = min(args.samples - 6, len(rows) - 6)
    chosen = rows[:3] + rows[-3:] + random.sample(rows[3:-3], random_count)
    for row in chosen:
        monomial = tuple(int(row[f"m{i}"]) for i in range(8))
        expected_target = direct_target(monomial)
        actual_target = tuple(
            int(row[name]) for name in ("multinomial", "edgepair", "target")
        )
        if actual_target != expected_target:
            raise AssertionError((monomial, actual_target, expected_target))

        expected_jacobian = direct_jacobian(monomial)
        actual_jacobian = tuple(int(row[name]) for name in JACOBIAN_COLUMNS)
        if actual_jacobian != expected_jacobian:
            raise AssertionError((monomial, actual_jacobian, expected_jacobian))

        for action in audit_actions():
            image = tuple(sorted(action[variable] for variable in monomial))
            image_target = direct_target(image)
            image_jacobian = direct_jacobian(image)
            if image_target != expected_target or image_jacobian != expected_jacobian:
                raise AssertionError(
                    ("coefficient is not orbit invariant", monomial, image)
                )

    print(f"AUDITED {len(chosen)} DEGREE-EIGHT ORBIT ROWS")


if __name__ == "__main__":
    main()
