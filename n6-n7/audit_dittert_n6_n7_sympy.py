#!/usr/bin/env python3
"""Separate SymPy/NumPy audit of the reconstructed Dittert n=6,7 package.

The formulas are rebuilt directly from the attributed proof architecture,
then converted to exact Fraction Bernstein tensors by an implementation that
does not import verify_dittert_n6_n7.py.  This is implementation diversity,
not a substitute for independent human review of the analytic reductions.

Source method: Hongyuan Lu, revision 2.0, upstream commit
56397b70299278b338a286b90361180833dbf983.  See ATTRIBUTION.md.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import deque
from fractions import Fraction as F
from math import comb, factorial
from typing import Any, Iterable, Sequence

import numpy as np
import sympy as sp


UPSTREAM_COMMIT = "56397b70299278b338a286b90361180833dbf983"


class AuditError(RuntimeError):
    """Raised when a separately reconstructed obligation fails."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AuditError(message)


def as_fraction(value: sp.Rational | int) -> F:
    rational = sp.Rational(value)
    return F(int(rational.p), int(rational.q))


def v(index: int) -> sp.Rational:
    require(index >= 0, f"invalid v-index: {index}")
    return sp.Rational(1) if index == 0 else sp.Rational(factorial(index), index**index)


def gamma(number: int) -> sp.Rational:
    return sp.Rational(factorial(number), number**number)


def gurvits_factor(index: int) -> sp.Rational:
    require(index >= 1, f"invalid Gurvits-factor index: {index}")
    return sp.Rational(1) if index == 1 else sp.Rational((index - 1) ** (index - 1), index ** (index - 1))


def kappa(number: int) -> sp.Rational:
    return v(number - 1) * gurvits_factor(number - 1)


def sharp(number: int, a: int, b: int) -> sp.Rational:
    p = number - a - b
    require(a >= 1 and b >= 1 and p >= 1, f"invalid Hall type {(number,a,b,p)}")
    return v(number - a) * v(number - b) / v(p)


def exact_bernstein_tensor(
    expression: sp.Expr,
    variables: Sequence[sp.Symbol],
    widths: Sequence[sp.Rational] | None = None,
) -> np.ndarray:
    """Expand with SymPy, then convert power coefficients on a rational box."""

    require(len(variables) >= 1, "no polynomial variables supplied")
    if widths is not None:
        require(len(widths) == len(variables), "box-width mismatch")
        substitutions = {
            variable: sp.Rational(width) * variable
            for variable, width in zip(variables, widths)
        }
        expression = expression.subs(substitutions)
    polynomial = sp.Poly(sp.expand(expression), *variables, domain=sp.QQ)
    require(not polynomial.is_zero, "zero polynomial cannot be certified")
    degrees = tuple(polynomial.degree(variable) for variable in variables)
    shape = tuple(degree + 1 for degree in degrees)
    tensor = np.empty(shape, dtype=object)
    tensor.fill(F(0))
    for monomial, coefficient in polynomial.terms():
        tensor[monomial] = as_fraction(coefficient)

    # On [0,1], x^j = sum_{i=j}^d C(i,j)/C(d,j) B_i^d(x).
    for axis, degree in enumerate(degrees):
        if degree == 0:
            continue
        moved = np.moveaxis(tensor, axis, -1)
        rows = moved.reshape((-1, degree + 1))
        converted = np.empty_like(rows)
        weights = [
            [F(comb(target, source), comb(degree, source)) for source in range(target + 1)]
            for target in range(degree + 1)
        ]
        for row_index in range(rows.shape[0]):
            for target in range(degree + 1):
                converted[row_index, target] = sum(
                    (
                        rows[row_index, source] * weights[target][source]
                        for source in range(target + 1)
                    ),
                    F(0),
                )
        tensor = np.moveaxis(converted.reshape(moved.shape), -1, axis)
    return tensor


def split_half(tensor: np.ndarray, axis: int) -> tuple[np.ndarray, np.ndarray]:
    require(0 <= axis < tensor.ndim, f"invalid tensor axis: {axis}")
    degree = tensor.shape[axis] - 1
    require(degree >= 1, f"cannot split degree-zero axis {axis}")
    moved = np.moveaxis(tensor, axis, -1)
    rows = moved.reshape((-1, degree + 1))
    left_rows = np.empty_like(rows)
    right_rows = np.empty_like(rows)
    for row_index in range(rows.shape[0]):
        levels = [list(rows[row_index])]
        for _ in range(degree):
            previous = levels[-1]
            levels.append(
                [
                    (previous[index] + previous[index + 1]) / 2
                    for index in range(len(previous) - 1)
                ]
            )
        left_rows[row_index] = [levels[level][0] for level in range(degree + 1)]
        right_rows[row_index] = [
            levels[degree - index][index] for index in range(degree + 1)
        ]
    left = np.moveaxis(left_rows.reshape(moved.shape), -1, axis)
    right = np.moveaxis(right_rows.reshape(moved.shape), -1, axis)
    return left, right


def widest_control_axis(tensor: np.ndarray) -> int:
    best_axis: int | None = None
    best_variation = F(-1)
    for axis in range(tensor.ndim):
        if tensor.shape[axis] <= 1:
            continue
        variation = max((abs(value) for value in np.diff(tensor, axis=axis).flat), default=F(0))
        if variation > best_variation:
            best_axis = axis
            best_variation = variation
    require(best_axis is not None, "no positive-degree audit axis")
    return best_axis


def certify_positive(tensor: np.ndarray, context: str, limit: int = 40) -> tuple[int, int, int, F]:
    stack = [(tensor, 0, "root")]
    nodes = leaves = depth_seen = 0
    minimum: F | None = None
    while stack:
        current, depth, path = stack.pop()
        nodes += 1
        depth_seen = max(depth_seen, depth)
        lower = min(current.flat)
        upper = max(current.flat)
        if lower > 0:
            leaves += 1
            minimum = lower if minimum is None else min(minimum, lower)
            continue
        require(upper > 0, f"{context}: nonpositive box at {path}: {(lower,upper)}")
        require(depth < limit, f"{context}: depth limit at {path}: {(lower,upper)}")
        axis = widest_control_axis(current)
        left, right = split_half(current, axis)
        stack.append((right, depth + 1, f"{path}/R{axis}"))
        stack.append((left, depth + 1, f"{path}/L{axis}"))
    require(minimum is not None, f"{context}: no positive leaves")
    return nodes, leaves, depth_seen, minimum


def n7_alpha(size: int) -> sp.Rational:
    eta = sp.Rational(1, 47)
    if size == 0:
        return sp.Rational(0)
    if 2 * size < 7:
        shifted = sp.Rational(size, 7) + eta
        return 14 * shifted * (1 - shifted)
    return sp.Rational(2 * size * (7 - size), 7)


def second_margin(number: int, lower: sp.Rational, coefficient: sp.Rational, lam: sp.Rational) -> sp.Rational:
    g = gamma(number)
    return sp.factor(
        lower
        - g
        - number**2 * lower**2 / (4 * (lam * lower + (1 - g) / coefficient))
    )


def audit_n7_scalars() -> dict[str, Any]:
    g = gamma(7)
    eta = sp.Rational(1, 47)
    require(eta**2 - g / (14 * (1 - g)) == sp.Rational(23263, 1808073127), "n=7 localization")
    ordinary = []
    for a in range(1, 7):
        for b in range(a, 7):
            p = 7 - a - b
            if p >= 2:
                coefficient = (n7_alpha(a) + n7_alpha(b)) / p**2
                ordinary.append(second_margin(7, sharp(7, a, b), coefficient, sp.Rational(329, 24)))
    require(len(ordinary) == 6 and min(ordinary) == sp.Rational(217499955444827479495, 21713873952987016007066496), "n=7 ordinary margins")
    bridge_pairs = {(a, 6 - a) for a in range(1, 4)}
    mixed_configurations = [
        (a, b, side, subset)
        for a, b in sorted(bridge_pairs)
        for side, subset in (("e<=0", b), ("f<=0", a))
    ]
    require(
        len({(a, b, side) for a, b, side, _ in mixed_configurations}) == 6,
        "n=7 mixed sign configurations",
    )
    mixed_margins: dict[tuple[int, int, int], sp.Rational] = {}
    for a, b, side, subset in mixed_configurations:
        margin = second_margin(7, sharp(7, a, b), n7_alpha(subset), sp.Rational(63, 4))
        key = (a, b, subset)
        if key in mixed_margins:
            require(
                mixed_margins[key] == margin,
                f"n=7 symmetric mixed margin {(a,b,side,subset)}",
            )
        else:
            mixed_margins[key] = margin
    require(
        len(mixed_margins) == 5
        and min(mixed_margins.values()) == sp.Rational(165035926385, 3897251304526692),
        "n=7 distinct mixed margins",
    )
    small = sp.Rational(1, 3) * (1 - g) ** 2 * g - sp.Rational(49, 2) * kappa(7) ** 2
    require(small == sp.Rational(22176489486262543850191055, 20672701805255574480144334848) > 0, "n=7 small entropy")
    t = sp.symbols("t")
    large = sp.Rational(2, 3) * (1 - g) ** 2 * (1 - t) ** 6 - g * (7 - 21 * t + 35 * t**2) ** 2
    large_tensor = exact_bernstein_tensor(large, (t,), (sp.Rational(3, 20),))
    large_minimum = min(large_tensor.flat)
    require(large_minimum == F(155130361249919329, 1328763571296000000) > 0, "n=7 large entropy")
    return {
        "ordinary_cases": len(ordinary),
        "mixed_configurations": len(mixed_configurations),
        "mixed_distinct_margins": len(mixed_margins),
        "large_minimum": str(large_minimum),
    }


def n7_bridge_expressions(a: int, b: int, e: sp.Symbol, f: sp.Symbol) -> tuple[sp.Expr, sp.Expr, sp.Expr]:
    require(a + b == 6 and a >= 1 and b >= 1, f"invalid n=7 bridge {(a,b)}")
    m, ell, d = 7 - a, 7 - b, min(a, b)
    pa = (1 + e / a) ** a * (1 - e / (7 - a)) ** (7 - a)
    pb = (1 + f / b) ** b * (1 - f / (7 - b)) ** (7 - b)
    upper_permanent = gamma(7) - (2 - pa - pb)
    a0 = sharp(7, a, b) * (1 - e - f) ** 7
    delta = (m - e) * (ell - f) * (1 - e - f)
    squeeze = (
        pa * e / (m - e)
        + pb * f / (ell - f)
        - ((e + f + d) * upper_permanent - d * a0) / (1 - e - f)
    )
    numerator = sp.cancel(delta * squeeze)
    require(sp.denom(numerator) == 1, f"n=7 bridge {(a,b)} numerator did not clear")
    direct = a0 - upper_permanent
    entropy = 2 * a0 * numerator**2 - 3 * (upper_permanent - a0) ** 2 * delta**2
    return sp.expand(direct), sp.expand(numerator), sp.expand(entropy)


EXPECTED_N7_TREES = {
    (1, 5): (39, 10, 10, 8),
    (2, 4): (35, 9, 9, 6),
    (3, 3): (47, 11, 13, 8),
}


def audit_n7_bridges() -> dict[str, Any]:
    bridge_pairs = {(a, 6 - a) for a in range(1, 4)}
    require(
        set(EXPECTED_N7_TREES) == bridge_pairs,
        f"n=7 audit bridge case set incomplete: {sorted(EXPECTED_N7_TREES)}",
    )
    e, f = sp.symbols("e f")
    output: dict[str, Any] = {}
    for pair in sorted(bridge_pairs):
        expected = EXPECTED_N7_TREES[pair]
        tensors = tuple(
            exact_bernstein_tensor(
                expression,
                (e, f),
                (sp.Rational(3, 20), sp.Rational(3, 20)),
            )
            for expression in n7_bridge_expressions(*pair, e, f)
        )
        queue = deque([(tensors, 0, 0, "root")])
        nodes = direct_leaves = entropy_leaves = max_depth = 0
        while queue:
            current, e_depth, f_depth, path = queue.popleft()
            nodes += 1
            depth = e_depth + f_depth
            max_depth = max(max_depth, depth)
            if min(current[0].flat) > 0:
                direct_leaves += 1
                continue
            if min(current[1].flat) > 0 and min(current[2].flat) > 0:
                entropy_leaves += 1
                continue
            require(depth < 12, f"n=7 bridge {pair} unresolved at {path}")
            axis = 0 if e_depth <= f_depth else 1
            halves = [split_half(tensor, axis) for tensor in current]
            next_e = e_depth + (axis == 0)
            next_f = f_depth + (axis == 1)
            queue.append((tuple(pair_[0] for pair_ in halves), next_e, next_f, path + "/L"))
            queue.append((tuple(pair_[1] for pair_ in halves), next_e, next_f, path + "/R"))
        actual = (nodes, direct_leaves, entropy_leaves, max_depth)
        require(actual == expected, f"n=7 bridge {pair}: actual={actual}, expected={expected}")
        output[f"{pair[0]},{pair[1]}"] = {
            "nodes": nodes,
            "direct_leaves": direct_leaves,
            "entropy_leaves": entropy_leaves,
            "depth": max_depth,
        }
    return output


N6_E = sp.Rational(11, 50)
N6_GAMMA = sp.Rational(5, 324)
N6_KAPPA = sp.Rational(6144, 390625)


def n6_entropy_coefficients(a: int, b: int) -> tuple[sp.Rational, sp.Rational]:
    p = 6 - a - b
    if p == 1:
        return sp.Rational(1, 2) + sp.Rational(1, 3 * (6 - a)), sp.Rational(1, 2) + sp.Rational(1, 3 * (6 - b))
    coefficient = sp.Rational(p * p, 2 * (a * a + b * b))
    return coefficient, coefficient


def n6_side_expression(
    complement: int,
    group: int,
    support: int,
    excess: sp.Expr,
    spread: sp.Symbol,
    denominator: sp.Expr,
    b_numerator: sp.Expr,
    a0: sp.Expr,
    d: int,
    zeta: int,
    entropy_coefficient: sp.Rational,
) -> sp.Expr:
    total = group - excess
    prefactor = (1 + excess / complement) ** complement
    if support == group:
        high = total / group
        product_value = prefactor * high**group
        product_over_high = prefactor * high ** (group - 1)
        entropy = sp.Rational(0)
    else:
        high = total / group * (1 + spread * sp.Rational(group - support, support))
        low = total / group * (1 - spread)
        product_value = prefactor * high**support * low ** (group - support)
        product_over_high = prefactor * high ** (support - 1) * low ** (group - support)
        entropy = sp.Rational(1, support) - sp.Rational(1, group)
    return sp.expand(
        product_value * b_numerator
        - denominator * product_over_high
        - entropy_coefficient * a0 * (d + zeta * denominator) * entropy
    )


def n6_family_expressions(a: int, b: int, variables: Sequence[sp.Symbol]) -> Iterable[tuple[int, int, sp.Expr]]:
    x, z, row_spread, column_spread = variables
    p = 6 - a - b
    require(a >= 1 and b >= a and p >= 1, f"invalid n=6 family {(a,b,p)}")
    d = min(a, b)
    row_group, column_group = 6 - a, 6 - b
    zeta = 14 if p >= 2 else 8
    total_excess = 2 * N6_E * x
    row_excess = total_excess - N6_E + z * (2 * N6_E - total_excess)
    column_excess = N6_E - z * (2 * N6_E - total_excess)
    denominator = p - total_excess
    a0 = sharp(6, a, b) * denominator**6 / p**6
    row_entropy, column_entropy = n6_entropy_coefficients(a, b)
    b_numerator = p + d + zeta * denominator
    common = (
        (total_excess + d) * (N6_GAMMA - 2)
        - d * a0
        + zeta * denominator * (N6_GAMMA - 2 - a0)
    )
    rows = {
        support: n6_side_expression(
            a,
            row_group,
            support,
            row_excess,
            row_spread,
            denominator,
            b_numerator,
            a0,
            d,
            zeta,
            row_entropy,
        )
        for support in range(1, row_group + 1)
    }
    columns = {
        support: n6_side_expression(
            b,
            column_group,
            support,
            column_excess,
            column_spread,
            denominator,
            b_numerator,
            a0,
            d,
            zeta,
            column_entropy,
        )
        for support in range(1, column_group + 1)
    }
    for row_support, row in rows.items():
        for column_support, column in columns.items():
            yield row_support, column_support, sp.expand(-(common + row + column))


EXPECTED_N6_FAMILIES = {
    (1, 1): (25, 165, 6),
    (1, 2): (20, 276, 7),
    (1, 3): (15, 483, 14),
    (2, 2): (16, 416, 13),
    (1, 4): (10, 352, 14),
    (2, 3): (12, 558, 15),
}


def audit_n6_two_sided() -> dict[str, Any]:
    hall_types = {
        (a, b)
        for a in range(1, 6)
        for b in range(a, 6)
        if 6 - a - b >= 1
    }
    require(
        set(EXPECTED_N6_FAMILIES) == hall_types,
        f"n=6 audit Hall-type set incomplete: {sorted(EXPECTED_N6_FAMILIES)}",
    )
    variables = sp.symbols("x z u v")
    output: dict[str, Any] = {}
    total_cases = 0
    for pair in sorted(hall_types):
        expected = EXPECTED_N6_FAMILIES[pair]
        cases = nodes = max_depth = 0
        minimum: F | None = None
        for row_support, column_support, expression in n6_family_expressions(*pair, variables):
            tensor = exact_bernstein_tensor(expression, variables)
            result = certify_positive(
                tensor,
                f"n=6 family {pair}, supports {(row_support,column_support)}",
            )
            cases += 1
            nodes += result[0]
            max_depth = max(max_depth, result[2])
            minimum = result[3] if minimum is None else min(minimum, result[3])
        actual = (cases, nodes, max_depth)
        require(actual == expected, f"n=6 family {pair}: actual={actual}, expected={expected}")
        require(minimum is not None and minimum > 0, f"n=6 family {pair}: no positive minimum")
        output[f"{pair[0]},{pair[1]}"] = {
            "polynomials": cases,
            "nodes": nodes,
            "depth": max_depth,
            "minimum": str(minimum),
        }
        total_cases += cases
    require(total_cases == 98, f"n=6 audit total {total_cases} != 98")
    return output


EXPECTED_N6_SMALL = {
    1: (3, 2, 1),
    2: (5, 3, 2),
    3: (7, 4, 3),
    4: (9, 5, 4),
    5: (11, 6, 5),
}


def audit_n6_one_sided() -> dict[str, Any]:
    t = sp.symbols("t")
    energy = sp.Rational(39750390625, 5253139008)
    output: dict[str, Any] = {}
    for b in range(1, 6):
        p = 6 - b
        q = 1 - t
        column = (1 + sp.Rational(p, b) * t) ** b * q**p
        small = q**2 * (1 - column + N6_KAPPA * q**6 - N6_GAMMA) + energy * t**2
        large_numerator = 1 - column + sp.Rational(3, 32) * t * q**2 + N6_GAMMA * (q**6 - 1)
        require(sp.expand(large_numerator).subs(t, 0) == 0, f"n=6 large b={b} lacks t factor")
        large = sp.cancel(large_numerator / t)
        width = N6_E / p
        small_result = certify_positive(
            exact_bernstein_tensor(small, (t,), (width,)),
            f"n=6 small b={b}",
            20,
        )
        large_result = certify_positive(
            exact_bernstein_tensor(large, (t,), (width,)),
            f"n=6 large b={b}",
            20,
        )
        require(small_result[:3] == EXPECTED_N6_SMALL[b], f"n=6 small b={b}: {small_result[:3]}")
        require(large_result[:3] == (1, 1, 0), f"n=6 large b={b}: {large_result[:3]}")
        require(large_result[3] == F(1, 864), f"n=6 large b={b} minimum: {large_result[3]}")
        output[str(b)] = {
            "small": [small_result[0], small_result[1], small_result[2], str(small_result[3])],
            "large": [large_result[0], large_result[1], large_result[2], str(large_result[3])],
        }
    return output


def audit_n6_scalars() -> dict[str, str]:
    require(gamma(6) == N6_GAMMA, "n=6 gamma")
    require(kappa(6) == N6_KAPPA > N6_GAMMA, "n=6 kappa")
    require(sp.Rational(15, 319) < sp.Rational(7, 32) ** 2 < N6_E**2, "n=6 localization")
    energy_gap = (1 - N6_GAMMA) * sp.Rational(25, 32) ** 2 / 2 - sp.Rational(3, 10)
    large_gap = (1 - N6_GAMMA) ** 2 / 108 - sp.Rational(9, 1024)
    require(energy_gap == sp.Rational(1547, 3317760) > 0, "n=6 energy gap")
    require(large_gap == sp.Rational(33853, 181398528) > 0, "n=6 large gap")
    return {"energy_gap": str(energy_gap), "large_gap": str(large_gap)}


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="emit the exact audit result as JSON")
    arguments = parser.parse_args(argv)
    require(sys.version_info >= (3, 10), "Python 3.10 or newer is required")
    result = {
        "upstream_commit": UPSTREAM_COMMIT,
        "n6": {
            "scalars": audit_n6_scalars(),
            "two_sided": audit_n6_two_sided(),
            "one_sided": audit_n6_one_sided(),
        },
        "n7": {
            "scalars": audit_n7_scalars(),
            "bridges": audit_n7_bridges(),
        },
    }
    if arguments.json:
        print(json.dumps(result, sort_keys=True, separators=(",", ":")))
        return
    n6_two_sided = sum(family["polynomials"] for family in result["n6"]["two_sided"].values())
    n6_one_sided = sum(len(family) for family in result["n6"]["one_sided"].values())
    n7_scalars = result["n7"]["scalars"]
    print(f"n=6 audit: {n6_two_sided} four-variable and {n6_one_sided} univariate certificates passed")
    print(
        f"n=7 audit: {n7_scalars['ordinary_cases']} ordinary margins, "
        f"{n7_scalars['mixed_distinct_margins']} distinct mixed margins for "
        f"{n7_scalars['mixed_configurations']} sign configurations, and "
        f"{len(result['n7']['bridges'])} bridge trees passed"
    )
    print("INDEPENDENT SYMPY/NUMPY N=6,7 AUDIT CERTIFIED")


if __name__ == "__main__":
    main()
