#!/usr/bin/env python3
"""Independently spot-audit generated degree-eight KKT/Jacobian rows.

The audit reconstructs F's 64,296 square-free hyperedges and obtains the
five line-covariant Jacobians, all 21 linear-multiplier KKT columns, and all
141 degree-two-multiplier derivative inequalities directly from
S*dF/dx_v-6F. It deliberately does not import or reproduce the C++
generator's edge-subset coefficient routine. It also reconstructs the 16
coordinates of the support-tangent Hessian quadratic form independently.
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
BASE_JACOBIAN_COLUMNS = (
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


def pair_orbits() -> tuple[tuple[tuple[int, int], ...], ...]:
    """Compute ordered cell-pair orbits from independent group generators."""
    actions = audit_actions()
    unseen = {(left, kkt) for left in range(VARIABLES) for kkt in range(VARIABLES)}
    result = []
    while unseen:
        representative = min(unseen)
        orbit = {representative}
        frontier = [representative]
        while frontier:
            left, kkt = frontier.pop()
            for action in actions:
                image = (action[left], action[kkt])
                if image not in orbit:
                    orbit.add(image)
                    frontier.append(image)
        unseen.difference_update(orbit)
        result.append(tuple(sorted(orbit)))
    if len(result) != 21:
        raise AssertionError(f"unexpected ordered-pair orbit count {len(result)}")
    return tuple(result)


def symmetric_pair_orbits() -> tuple[tuple[tuple[int, int], ...], ...]:
    """Compute face-group orbits of unordered variable pairs."""
    actions = audit_actions()
    unseen = {
        (left, right)
        for left in range(VARIABLES)
        for right in range(left, VARIABLES)
    }
    result = []
    while unseen:
        representative = min(unseen)
        orbit = {representative}
        frontier = [representative]
        while frontier:
            left, right = frontier.pop()
            for action in actions:
                image = tuple(sorted((action[left], action[right])))
                if image not in orbit:
                    orbit.add(image)
                    frontier.append(image)
        unseen.difference_update(orbit)
        result.append(tuple(sorted(orbit)))
    if len(result) != 16:
        raise AssertionError(f"unexpected symmetric-pair orbit count {len(result)}")
    return tuple(result)


def triple_orbits() -> tuple[tuple[tuple[int, int, int], ...], ...]:
    """Compute orbits of an unordered multiplier pair and a KKT index."""
    actions = audit_actions()
    unseen = {
        (left, right, kkt)
        for left in range(VARIABLES)
        for right in range(left, VARIABLES)
        for kkt in range(VARIABLES)
    }
    result = []
    while unseen:
        representative = min(unseen)
        orbit = {representative}
        frontier = [representative]
        while frontier:
            left, right, kkt = frontier.pop()
            for action in actions:
                image_left, image_right = sorted((action[left], action[right]))
                image = (image_left, image_right, action[kkt])
                if image not in orbit:
                    orbit.add(image)
                    frontier.append(image)
        unseen.difference_update(orbit)
        result.append(tuple(sorted(orbit)))
    if len(result) != 141:
        raise AssertionError(f"unexpected inequality-triple orbit count {len(result)}")
    return tuple(result)


def direct_kkt_pairs(monomial: tuple[int, ...]) -> tuple[int, ...]:
    pair_index = {
        pair: orbit for orbit, pairs in enumerate(PAIR_ORBITS) for pair in pairs
    }
    values = [0] * len(PAIR_ORBITS)
    for left in range(VARIABLES):
        for kkt in range(VARIABLES):
            remainder = remove_variables(monomial, left, kkt)
            if remainder is None:
                continue
            values[pair_index[(left, kkt)]] += kkt_coefficient(kkt, remainder)
    return tuple(values)


def direct_kkt_inequalities(monomial: tuple[int, ...]) -> tuple[int, ...]:
    triple_index = {
        triple: orbit
        for orbit, triples in enumerate(TRIPLE_ORBITS)
        for triple in triples
    }
    values = [0] * len(TRIPLE_ORBITS)
    for left in range(VARIABLES):
        for right in range(left, VARIABLES):
            remainder = remove_variables(monomial, left, right)
            if remainder is None:
                continue
            for kkt in range(VARIABLES):
                values[triple_index[(left, right, kkt)]] -= kkt_coefficient(
                    kkt, remainder
                )
    return tuple(values)


def audit_actions() -> tuple[tuple[int, ...], ...]:
    """Return generators that test the independent face symmetries."""
    specifications = (
        ((0, 1, 3, 2, 4, 5), (0, 1, 2, 3, 4, 5), False),
        ((0, 1, 3, 4, 5, 2), (0, 1, 2, 3, 4, 5), False),
        ((0, 1, 2, 3, 4, 5), (0, 1, 3, 2, 4, 5), False),
        ((0, 1, 2, 3, 4, 5), (0, 1, 3, 4, 5, 2), False),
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


PAIR_ORBITS = pair_orbits()
PAIR_REPRESENTATIVES = tuple(orbit[0] for orbit in PAIR_ORBITS)
KKT_PAIR_COLUMNS = tuple(
    f"kkt_l{left}_v{kkt}" for left, kkt in PAIR_REPRESENTATIVES
)
SYMMETRIC_PAIR_ORBITS = symmetric_pair_orbits()
SYMMETRIC_PAIR_REPRESENTATIVES = tuple(
    orbit[0] for orbit in SYMMETRIC_PAIR_ORBITS
)
HESSIAN_COLUMNS = tuple(
    f"hess_l{left}_w{right}" for left, right in SYMMETRIC_PAIR_REPRESENTATIVES
)
TRIPLE_ORBITS = triple_orbits()
TRIPLE_REPRESENTATIVES = tuple(orbit[0] for orbit in TRIPLE_ORBITS)
KKT_INEQUALITY_COLUMNS = tuple(
    f"ineq_l{left}_w{right}_v{kkt}"
    for left, right, kkt in TRIPLE_REPRESENTATIVES
)


def direct_hessian(monomial: tuple[int, ...]) -> tuple[int, ...]:
    """Coefficients of the support-tangent second-order quadratic form."""
    pair_index = {
        pair: orbit
        for orbit, pairs in enumerate(SYMMETRIC_PAIR_ORBITS)
        for pair in pairs
    }
    values = [0] * len(SYMMETRIC_PAIR_ORBITS)

    def add_q_difference(i: int, p: int, j: int, q: int, scale: int) -> None:
        values[pair_index[tuple(sorted((i, j)))]] += scale
        values[pair_index[tuple(sorted((i, q)))]] -= scale
        values[pair_index[tuple(sorted((p, j)))]] -= scale
        values[pair_index[tuple(sorted((p, q)))]] += scale

    support = tuple(sorted(set(monomial)))
    for edge in itertools.combinations(support, 6):
        if edge not in EDGES:
            continue
        remainder = remove_variables(monomial, *edge)
        if remainder is None or len(remainder) != 2:
            raise AssertionError("invalid degree-eight Hessian remainder")
        for i, j in itertools.combinations(edge, 2):
            add_q_difference(i, remainder[0], j, remainder[1], -2)
            if remainder[0] != remainder[1]:
                add_q_difference(i, remainder[1], j, remainder[0], -2)
    return tuple(values)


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
        actual_jacobian = tuple(int(row[name]) for name in BASE_JACOBIAN_COLUMNS)
        if actual_jacobian != expected_jacobian:
            raise AssertionError((monomial, actual_jacobian, expected_jacobian))

        expected_kkt_pairs = direct_kkt_pairs(monomial)
        actual_kkt_pairs = tuple(int(row[name]) for name in KKT_PAIR_COLUMNS)
        if actual_kkt_pairs != expected_kkt_pairs:
            raise AssertionError(
                (monomial, actual_kkt_pairs, expected_kkt_pairs)
            )

        expected_inequalities = direct_kkt_inequalities(monomial)
        actual_inequalities = tuple(
            int(row[name]) for name in KKT_INEQUALITY_COLUMNS
        )
        if actual_inequalities != expected_inequalities:
            raise AssertionError(
                (monomial, actual_inequalities, expected_inequalities)
            )

        expected_hessian = direct_hessian(monomial)
        actual_hessian = tuple(int(row[name]) for name in HESSIAN_COLUMNS)
        if actual_hessian != expected_hessian:
            raise AssertionError((monomial, actual_hessian, expected_hessian))

        for action in audit_actions():
            image = tuple(sorted(action[variable] for variable in monomial))
            image_target = direct_target(image)
            image_jacobian = direct_jacobian(image)
            image_kkt_pairs = direct_kkt_pairs(image)
            image_inequalities = direct_kkt_inequalities(image)
            image_hessian = direct_hessian(image)
            if (
                image_target != expected_target
                or image_jacobian != expected_jacobian
                or image_kkt_pairs != expected_kkt_pairs
                or image_inequalities != expected_inequalities
                or image_hessian != expected_hessian
            ):
                raise AssertionError(
                    ("coefficient is not orbit invariant", monomial, image)
                )

    print(f"AUDITED {len(chosen)} DEGREE-EIGHT ORBIT ROWS")


if __name__ == "__main__":
    main()
