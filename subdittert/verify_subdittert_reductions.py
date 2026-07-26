#!/usr/bin/env python3
"""Exact checker for the first Cheon--Hwang sub-Dittert reductions.

The checker has five logically distinct layers.

1. It verifies the exact two-level elementary-symmetric polynomial and the
   derivative identity behind the proved subset-deficit lemma.
2. It verifies two independent formulas for the subpermanent sum at the
   barycentre of the one-zero face of the Birkhoff polytope.
3. It lifts the order-(n-1) subpermanent sum to a permanent with two
   independent zeroes and gives exact face and Hall-cut certificates for
   18 <= n <= 80.
4. It lifts the order-(n-2) sum to a permanent with a 2-by-2 zero block and
   one independent zero, then gives exact face and Hall-cut certificates for
   18 <= n <= 40.
5. Conditional on the one-zero barycentre minimizing every subpermanent sum
   on its face, it evaluates the Bernoulli scaling margin on every Hall cut
   for 17 <= n <= 40.

The fifth layer is deliberately labelled CONDITIONAL in the output.  The
one-zero face-minimization statement is proved at k=2 and k=n, but is not
proved here for 2 < k < n.  The face floors in layers three and four are
proved; applying their Hall margins to the full matrix problem still requires
the positive-scaling structural hypothesis stated in the note.  No
floating-point value is used in a proof decision, and executable ``assert``
statements are deliberately avoided so that ordinary and optimized Python
runs perform identical checks.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb, factorial
from typing import Sequence

Poly = tuple[Fraction, ...]  # coefficients in increasing powers
BiPoly = dict[tuple[int, int], Fraction]

MAX_IDENTITY_N = 24
MAX_FACE_FORMULA_N = 9
MAX_FACE_GAP_N = 80
PENULTIMATE_MIN_N = 18
PENULTIMATE_MAX_N = 80
ANTEPENULTIMATE_MIN_N = 18
ANTEPENULTIMATE_MAX_N = 40
MARGIN_MIN_N = 17
MARGIN_MAX_N = 40


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def trim(poly: Sequence[Fraction]) -> Poly:
    result = list(poly)
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return tuple(result) if result else (Fraction(0),)


def poly_add(left: Poly, right: Poly) -> Poly:
    result = [Fraction(0) for _ in range(max(len(left), len(right)))]
    for index, value in enumerate(left):
        result[index] += value
    for index, value in enumerate(right):
        result[index] += value
    return trim(result)


def poly_sub(left: Poly, right: Poly) -> Poly:
    return poly_add(left, tuple(-value for value in right))


def poly_scale(poly: Poly, scalar: Fraction | int) -> Poly:
    return trim(tuple(Fraction(scalar) * value for value in poly))


def poly_mul(left: Poly, right: Poly) -> Poly:
    result = [Fraction(0) for _ in range(len(left) + len(right) - 1)]
    for i, x_value in enumerate(left):
        for j, y_value in enumerate(right):
            result[i + j] += x_value * y_value
    return trim(result)


def poly_pow(poly: Poly, exponent: int) -> Poly:
    require(exponent >= 0, "negative polynomial exponent")
    result: Poly = (Fraction(1),)
    base = poly
    remaining = exponent
    while remaining:
        if remaining & 1:
            result = poly_mul(result, base)
        base = poly_mul(base, base)
        remaining >>= 1
    return result


def poly_derivative(poly: Poly) -> Poly:
    return trim(tuple(Fraction(index) * poly[index] for index in range(1, len(poly))))


def poly_eval(poly: Poly, value: Fraction) -> Fraction:
    result = Fraction(0)
    for coefficient in reversed(poly):
        result = result * value + coefficient
    return result


def poly_divmod(dividend: Poly, divisor: Poly) -> tuple[Poly, Poly]:
    dividend = trim(dividend)
    divisor = trim(divisor)
    if divisor == (0,):
        raise ZeroDivisionError("polynomial division by zero")
    if len(dividend) < len(divisor):
        return (Fraction(0),), dividend
    remainder = list(dividend)
    quotient = [Fraction(0) for _ in range(len(dividend) - len(divisor) + 1)]
    divisor_degree = len(divisor) - 1
    while True:
        remainder = list(trim(remainder))
        if remainder == [Fraction(0)] or len(remainder) - 1 < divisor_degree:
            break
        shift = len(remainder) - 1 - divisor_degree
        coefficient = remainder[-1] / divisor[-1]
        quotient[shift] += coefficient
        for index, divisor_coefficient in enumerate(divisor):
            remainder[shift + index] -= coefficient * divisor_coefficient
    return trim(quotient), trim(remainder)


def sturm_sequence(poly: Poly) -> list[Poly]:
    poly = trim(poly)
    require(poly != (0,), "zero polynomial has no Sturm sequence")
    sequence = [poly, poly_derivative(poly)]
    if sequence[-1] == (0,):
        return sequence[:-1]
    while True:
        _, remainder = poly_divmod(sequence[-2], sequence[-1])
        if remainder == (0,):
            return sequence
        sequence.append(poly_scale(remainder, -1))


def sign_variations(values: Sequence[Fraction]) -> int:
    signs = [(value > 0) - (value < 0) for value in values if value]
    return sum(left != right for left, right in zip(signs, signs[1:]))


def sturm_root_count(poly: Poly, left: Fraction, right: Fraction) -> int:
    require(left < right, "bad Sturm interval")
    require(poly_eval(poly, left) != 0, "left Sturm endpoint is a root")
    require(poly_eval(poly, right) != 0, "right Sturm endpoint is a root")
    sequence = sturm_sequence(poly)
    left_variations = sign_variations(tuple(poly_eval(item, left) for item in sequence))
    right_variations = sign_variations(tuple(poly_eval(item, right) for item in sequence))
    return left_variations - right_variations


def linear(constant: int | Fraction, slope: int | Fraction) -> Poly:
    return (Fraction(constant), Fraction(slope))


def monomial(power: int) -> Poly:
    return tuple([Fraction(0)] * power + [Fraction(1)])


def bipoly_add(left: BiPoly, right: BiPoly) -> BiPoly:
    result = dict(left)
    for key, value in right.items():
        result[key] = result.get(key, Fraction(0)) + value
    return {key: value for key, value in result.items() if value}


def bipoly_scale(poly: BiPoly, scalar: Fraction | int) -> BiPoly:
    return {
        key: value * Fraction(scalar)
        for key, value in poly.items()
        if value * Fraction(scalar)
    }


def bipoly_mul(left: BiPoly, right: BiPoly) -> BiPoly:
    result: BiPoly = {}
    for (left_x, left_y), left_value in left.items():
        for (right_x, right_y), right_value in right.items():
            key = (left_x + right_x, left_y + right_y)
            result[key] = result.get(key, Fraction(0)) + left_value * right_value
    return {key: value for key, value in result.items() if value}


def bipoly_pow(poly: BiPoly, exponent: int) -> BiPoly:
    require(exponent >= 0, "negative bivariate polynomial exponent")
    result: BiPoly = {(0, 0): Fraction(1)}
    base = poly
    remaining = exponent
    while remaining:
        if remaining & 1:
            result = bipoly_mul(result, base)
        base = bipoly_mul(base, base)
        remaining >>= 1
    return result


def bipoly_eval(poly: BiPoly, x_value: Fraction, y_value: Fraction) -> Fraction:
    return sum(
        coefficient * x_value**x_power * y_value**y_power
        for (x_power, y_power), coefficient in poly.items()
    )


def bipoly_affine_substitute(
    poly: BiPoly,
    x_left: Fraction,
    x_width: Fraction,
    y_left: Fraction,
    y_width: Fraction,
) -> BiPoly:
    """Substitute x=x_left+x_width*u and y=y_left+y_width*v."""
    result: BiPoly = {}
    for (x_power, y_power), coefficient in poly.items():
        for u_power in range(x_power + 1):
            x_coefficient = (
                Fraction(comb(x_power, u_power))
                * x_left ** (x_power - u_power)
                * x_width**u_power
            )
            for v_power in range(y_power + 1):
                key = (u_power, v_power)
                term = (
                    coefficient
                    * x_coefficient
                    * comb(y_power, v_power)
                    * y_left ** (y_power - v_power)
                    * y_width**v_power
                )
                result[key] = result.get(key, Fraction(0)) + term
    return {key: value for key, value in result.items() if value}


def tensor_bernstein_coefficients(
    poly: BiPoly,
    x_left: Fraction,
    x_width: Fraction,
    y_left: Fraction,
    y_width: Fraction,
) -> tuple[tuple[Fraction, ...], ...]:
    transformed = bipoly_affine_substitute(
        poly, x_left, x_width, y_left, y_width
    )
    x_degree = max(x_power for x_power, _ in transformed)
    y_degree = max(y_power for _, y_power in transformed)
    return tuple(
        tuple(
            sum(
                coefficient
                * Fraction(comb(i, x_power), comb(x_degree, x_power))
                * Fraction(comb(j, y_power), comb(y_degree, y_power))
                for (x_power, y_power), coefficient in transformed.items()
                if x_power <= i and y_power <= j
            )
            for j in range(y_degree + 1)
        )
        for i in range(x_degree + 1)
    )


def tensor_bernstein_eval(
    coefficients: tuple[tuple[Fraction, ...], ...],
    first_value: Fraction,
    second_value: Fraction,
) -> Fraction:
    first_degree = len(coefficients) - 1
    second_degree = len(coefficients[0]) - 1
    return sum(
        coefficient
        * comb(first_degree, first_index)
        * first_value**first_index
        * (1 - first_value) ** (first_degree - first_index)
        * comb(second_degree, second_index)
        * second_value**second_index
        * (1 - second_value) ** (second_degree - second_index)
        for first_index, row in enumerate(coefficients)
        for second_index, coefficient in enumerate(row)
    )


def split_bernstein_sequence(
    sequence: Sequence[Fraction],
) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
    levels = [tuple(sequence)]
    while len(levels[-1]) > 1:
        previous = levels[-1]
        levels.append(
            tuple(
                (previous[index] + previous[index + 1]) / 2
                for index in range(len(previous) - 1)
            )
        )
    degree = len(sequence) - 1
    left = tuple(levels[index][0] for index in range(degree + 1))
    right = tuple(levels[degree - index][index] for index in range(degree + 1))
    return left, right


def split_bernstein_first(
    coefficients: tuple[tuple[Fraction, ...], ...],
) -> tuple[
    tuple[tuple[Fraction, ...], ...], tuple[tuple[Fraction, ...], ...]
]:
    left_columns: list[tuple[Fraction, ...]] = []
    right_columns: list[tuple[Fraction, ...]] = []
    for column in zip(*coefficients):
        left, right = split_bernstein_sequence(column)
        left_columns.append(left)
        right_columns.append(right)
    return tuple(zip(*left_columns)), tuple(zip(*right_columns))


def split_bernstein_second(
    coefficients: tuple[tuple[Fraction, ...], ...],
) -> tuple[
    tuple[tuple[Fraction, ...], ...], tuple[tuple[Fraction, ...], ...]
]:
    left_rows: list[tuple[Fraction, ...]] = []
    right_rows: list[tuple[Fraction, ...]] = []
    for row in coefficients:
        left, right = split_bernstein_sequence(row)
        left_rows.append(left)
        right_rows.append(right)
    return tuple(left_rows), tuple(right_rows)


def certify_tensor_bernstein_positive(
    coefficients: tuple[tuple[Fraction, ...], ...], depth: int, label: str
) -> tuple[int, Fraction]:
    minimum = min(min(row) for row in coefficients)
    if minimum > 0:
        return 1, minimum
    require(depth > 0, f"{label}: unresolved Bernstein box")
    low_first, high_first = split_bernstein_first(coefficients)
    children: list[tuple[tuple[Fraction, ...], ...]] = []
    for first_part in (low_first, high_first):
        low_second, high_second = split_bernstein_second(first_part)
        children.extend((low_second, high_second))
    results = [
        certify_tensor_bernstein_positive(child, depth - 1, label)
        for child in children
    ]
    return sum(result[0] for result in results), min(result[1] for result in results)


def esym_two_level(n: int, k: int, d: int) -> Poly:
    """Normalized e_k for d copies of 1+e/d and n-d copies of 1-e/(n-d)."""
    require(2 <= k <= n, "bad elementary-symmetric order")
    require(1 <= d < n, "bad subset size")
    other = n - d
    result: Poly = (Fraction(0),)
    lower = max(0, k - other)
    upper = min(k, d)
    for chosen in range(lower, upper + 1):
        weight = Fraction(comb(d, chosen) * comb(other, k - chosen), comb(n, k))
        term = poly_mul(
            poly_pow(linear(1, Fraction(1, d)), chosen),
            poly_pow(linear(1, Fraction(-1, other)), k - chosen),
        )
        result = poly_add(result, poly_scale(term, weight))
    return result


def derivative_base_mean(n: int, k: int, d: int) -> Poly:
    """Normalized e_{k-2} after deleting one variable from each level."""
    order = k - 2
    if order == 0:
        return (Fraction(1),)
    other = n - d
    available_high = d - 1
    available_low = other - 1
    result: Poly = (Fraction(0),)
    lower = max(0, order - available_low)
    upper = min(order, available_high)
    for chosen in range(lower, upper + 1):
        weight = Fraction(
            comb(available_high, chosen) * comb(available_low, order - chosen),
            comb(n - 2, order),
        )
        term = poly_mul(
            poly_pow(linear(1, Fraction(1, d)), chosen),
            poly_pow(linear(1, Fraction(-1, other)), order - chosen),
        )
        result = poly_add(result, poly_scale(term, weight))
    return result


def verify_subset_deficit_identities() -> int:
    cases = 0
    for n in range(3, MAX_IDENTITY_N + 1):
        for k in range(2, n + 1):
            for d in range(1, n):
                cases += 1
                high_mean = esym_two_level(n, k, d)
                base_mean = derivative_base_mean(n, k, d)
                require(high_mean[0] == 1, f"two-level value at zero failed: {(n, k, d)}")
                require(
                    len(high_mean) == 1 or high_mean[1] == 0,
                    f"two-level first derivative at zero failed: {(n, k, d)}",
                )

                # H'(e) = -k(k-1)e E_{k-2}(base)/((n-1)d(n-d)).
                expected = poly_mul(
                    (Fraction(0), Fraction(-k * (k - 1), (n - 1) * d * (n - d))),
                    base_mean,
                )
                require(
                    poly_derivative(high_mean) == expected,
                    f"two-level derivative factorization failed: {(n, k, d)}",
                )

                exact_quadratic = Fraction(k * (k - 1), 2 * (n - 1) * d * (n - d))
                require(
                    len(high_mean) >= 3 and -high_mean[2] == exact_quadratic,
                    f"two-level Hessian coefficient failed: {(n, k, d)}",
                )
    return cases


def gamma(n: int, k: int) -> Fraction:
    return Fraction(factorial(k), n**k)


def kappa(n: int) -> Fraction:
    return Fraction(factorial(n - 2)) * Fraction(n - 2, (n - 1) ** 2) ** (n - 2)


def one_zero_barycentre(n: int) -> tuple[tuple[Fraction, ...], ...]:
    edge = Fraction(1, n - 1)
    interior = Fraction(n - 2, (n - 1) ** 2)
    return tuple(
        tuple(
            Fraction(0)
            if row == column == 0
            else edge
            if row == 0 or column == 0
            else interior
            for column in range(n)
        )
        for row in range(n)
    )


def matching_sums(matrix: tuple[tuple[Fraction, ...], ...]) -> tuple[Fraction, ...]:
    """All square subpermanent sums, by exact row/column-mask dynamic programming."""
    n = len(matrix)
    states: dict[int, Fraction] = {0: Fraction(1)}
    for row in range(n):
        updated = dict(states)  # skip this row
        for mask, value in states.items():
            for column in range(n):
                if mask & (1 << column):
                    continue
                next_mask = mask | (1 << column)
                updated[next_mask] = updated.get(next_mask, Fraction(0)) + value * matrix[row][column]
        states = updated
    result = [Fraction(0) for _ in range(n + 1)]
    for mask, value in states.items():
        result[mask.bit_count()] += value
    return tuple(result)


def friedland_lift(
    matrix: tuple[tuple[Fraction, ...], ...], k: int
) -> tuple[tuple[Fraction, ...], ...]:
    """Doubly stochastic lift whose permanent encodes sigma_k(matrix)."""
    n = len(matrix)
    require(all(len(row) == n for row in matrix), "lift requires a square matrix")
    require(1 <= k <= n, "bad lift order")
    extra = n - k
    scale = Fraction(k, n)
    bridge = Fraction(1, n)
    top = tuple(
        tuple(scale * value for value in row) + tuple(bridge for _ in range(extra))
        for row in matrix
    )
    bottom = tuple(
        tuple(bridge for _ in range(n)) + tuple(Fraction(0) for _ in range(extra))
        for _ in range(extra)
    )
    return top + bottom


def verify_lift_identity() -> int:
    """Cross-check the subpermanent-to-permanent identity by exact DP."""
    cases = 0
    for n in range(3, 7):
        matrix = one_zero_barycentre(n)
        matrix_sums = matching_sums(matrix)
        for k in range(2, n):
            cases += 1
            extra = n - k
            lifted = friedland_lift(matrix, k)
            lifted_permanent = matching_sums(lifted)[len(lifted)]
            expected = (
                Fraction(factorial(extra) ** 2 * k**k, n ** (2 * n - k))
                * matrix_sums[k]
            )
            require(lifted_permanent == expected, f"Friedland lift failed: {(n, k)}")
    return cases


def one_zero_barycentre_subpermanent(n: int, k: int) -> Fraction:
    """Normalized k-subpermanent sum at the barycentre of b_11=0."""
    require(2 <= k <= n, "bad subpermanent order")
    edge = Fraction(1, n - 1)
    interior = Fraction(n - 2, (n - 1) ** 2)
    total = Fraction(0)

    # Neither exceptional row nor exceptional column is selected.
    if k <= n - 1:
        total += comb(n - 1, k) ** 2 * factorial(k) * interior**k

        # Exactly one of the exceptional row and column is selected.
        total += (
            2
            * comb(n - 1, k - 1)
            * comb(n - 1, k)
            * factorial(k)
            * edge
            * interior ** (k - 1)
        )

    # Both are selected, and the forbidden exceptional edge is avoided.
    total += (
        comb(n - 1, k - 1) ** 2
        * (k - 1) ** 2
        * factorial(k - 2)
        * edge**2
        * interior ** (k - 2)
    )
    return total / comb(n, k) ** 2


def verify_one_zero_face_formula() -> tuple[int, int]:
    formula_cases = 0
    for n in range(3, MAX_FACE_FORMULA_N + 1):
        direct = matching_sums(one_zero_barycentre(n))
        for k in range(2, n + 1):
            formula_cases += 1
            normalized_direct = direct[k] / comb(n, k) ** 2
            require(
                normalized_direct == one_zero_barycentre_subpermanent(n, k),
                f"one-zero matching count failed: {(n, k)}",
            )

    gap_cases = 0
    for n in range(3, MAX_FACE_GAP_N + 1):
        for k in range(2, n + 1):
            gap_cases += 1
            require(
                one_zero_barycentre_subpermanent(n, k) > gamma(n, k),
                f"one-zero barycentre lacks a strict Tverberg gap: {(n, k)}",
            )
    return formula_cases, gap_cases


def two_zero_permanent_polynomial(n: int) -> Poly:
    """Permanent on the equalized face with two independent prescribed zeroes."""
    m = n - 2
    x_value = monomial(1)
    a_value = poly_scale(linear(2 - m, m * m), Fraction(1, 2))
    b_value = poly_scale(linear(1, -m), Fraction(1, 2))
    bracket = poly_add(
        poly_mul(poly_mul(x_value, x_value), poly_mul(a_value, a_value)),
        poly_add(
            poly_scale(
                poly_mul(poly_mul(x_value, a_value), poly_mul(b_value, b_value)),
                2 * m,
            ),
            poly_scale(poly_pow(b_value, 4), m * (m - 1)),
        ),
    )
    return poly_scale(poly_mul(monomial(m - 2), bracket), factorial(m))


def two_zero_equalized_matrix(
    n: int, x_value: Fraction
) -> tuple[tuple[Fraction, ...], ...]:
    """Equalized doubly stochastic matrix with zeroes (1,2) and (2,1)."""
    m = n - 2
    exceptional_diagonal = Fraction(2 - m, 2) + Fraction(m * m, 2) * x_value
    bridge = Fraction(1 - m * x_value, 2)
    rows = [
        [exceptional_diagonal, Fraction(0)] + [bridge] * m,
        [Fraction(0), exceptional_diagonal] + [bridge] * m,
    ]
    rows.extend([[bridge, bridge] + [x_value] * m for _ in range(m)])
    return tuple(tuple(row) for row in rows)


def verify_two_zero_permanent_formula() -> int:
    """Cross-check P_n by literal exact permanent evaluation at enough points."""
    cases = 0
    for n in range(6, 9):
        m = n - 2
        polynomial = two_zero_permanent_polynomial(n)
        left = Fraction(m - 2, m * m)
        right = Fraction(1, m)
        for point_index in range(n + 1):
            cases += 1
            x_value = left + Fraction(point_index, n) * (right - left)
            matrix = two_zero_equalized_matrix(n, x_value)
            require(all(sum(row) == 1 for row in matrix), f"n={n}: bad face row")
            require(
                all(
                    sum(matrix[row][column] for row in range(n)) == 1
                    for column in range(n)
                ),
                f"n={n}: bad face column",
            )
            require(matrix[0][1] == matrix[1][0] == 0, f"n={n}: lost face zero")
            direct = matching_sums(matrix)[n]
            require(
                direct == poly_eval(polynomial, x_value),
                f"two-zero permanent formula failed: {(n, point_index)}",
            )
    return cases


def two_zero_face_floor(n: int) -> Fraction:
    return kappa(n) * (1 + Fraction(1, 2 * n * n))


def verify_penultimate_two_zero_faces() -> int:
    """Extend the exact two-zero face certificate to lift sizes 19 through 81."""
    cases = 0
    for lift_order in range(PENULTIMATE_MIN_N + 1, PENULTIMATE_MAX_N + 2):
        cases += 1
        m = lift_order - 2
        require(
            -1 + Fraction(2, m) + Fraction(4, m * m) < 0,
            f"lift n={lift_order}: equalization sign",
        )
        permanent = two_zero_permanent_polynomial(lift_order)
        floor = two_zero_face_floor(lift_order)
        difference = poly_sub(permanent, (floor,))
        left = Fraction(m - 2, m * m)
        right = Fraction(1, m)
        require(
            poly_eval(difference, left) > 0,
            f"lift n={lift_order}: two-zero left endpoint",
        )
        require(
            poly_eval(difference, right) > 0,
            f"lift n={lift_order}: two-zero right endpoint",
        )
        require(
            sturm_root_count(difference, left, right) == 0,
            f"lift n={lift_order}: two-zero face roots",
        )
    return cases


def penultimate_lift_floor(n: int) -> Fraction:
    """Normalized sigma_(n-1) floor obtained from the order-(n+1) lift."""
    result = gamma(n, n - 1) * (1 + Fraction(1, 2 * (n + 1) ** 2))
    translated = (
        two_zero_face_floor(n + 1)
        * Fraction(n ** (n - 1), (n - 1) ** (n - 1))
    )
    require(result == translated, f"n={n}: penultimate lift translation")
    return result


def antepenultimate_face_polynomial(
    n: int, p_value: BiPoly, q_value: BiPoly
) -> BiPoly:
    """Permanent after averaging the 2x2-zero-block-plus-one-zero face."""
    r = n - 1
    one: BiPoly = {(0, 0): Fraction(1)}
    x_value = bipoly_scale(
        bipoly_add({(0, 0): Fraction(r - 3)}, bipoly_scale(p_value, 2)),
        Fraction(1, r * r),
    )
    yz_numerator = bipoly_add(
        bipoly_add(one, bipoly_scale(p_value, -1)), q_value
    )
    first_linear = bipoly_add(
        bipoly_add(one, bipoly_scale(p_value, -2)), bipoly_scale(q_value, 4)
    )
    mixed_linear = bipoly_add(
        p_value,
        bipoly_mul(
            bipoly_add(bipoly_scale(p_value, 2), {(0, 0): Fraction(-6)}),
            q_value,
        ),
    )
    first_coefficient = Fraction(factorial(r) ** 2, factorial(r - 3) * r**6)
    second_coefficient = Fraction(
        2 * factorial(r) ** 2, factorial(r - 2) * r**4
    )
    third_coefficient = Fraction(
        4 * factorial(r) ** 2, factorial(r - 1) * r**2
    )
    first_term = bipoly_scale(
        bipoly_mul(
            bipoly_mul(bipoly_pow(x_value, r - 3), first_linear),
            bipoly_pow(yz_numerator, 2),
        ),
        first_coefficient,
    )
    second_term = bipoly_scale(
        bipoly_mul(
            bipoly_mul(bipoly_pow(x_value, r - 2), yz_numerator),
            mixed_linear,
        ),
        second_coefficient,
    )
    third_term = bipoly_scale(
        bipoly_mul(
            bipoly_mul(bipoly_pow(x_value, r - 1), q_value), yz_numerator
        ),
        third_coefficient,
    )
    return bipoly_add(bipoly_add(first_term, second_term), third_term)


def antepenultimate_face_matrix(
    n: int, b_value: Fraction, d_value: Fraction
) -> tuple[tuple[Fraction, ...], ...]:
    """Averaged lift face with a 2x2 zero block and one independent zero."""
    r = n - 1
    a_value = Fraction(1 - 2 * b_value, r)
    c_value = Fraction(1 - 2 * d_value, r)
    x_value = Fraction(r - 3 + 2 * (b_value + d_value), r * r)
    y_value = Fraction(1 - b_value, r)
    z_value = Fraction(1 - d_value, r)
    rows = [[Fraction(0)] + [a_value] * r + [b_value] * 2]
    rows.extend([[c_value] + [x_value] * r + [y_value] * 2 for _ in range(r)])
    rows.extend([[d_value] + [z_value] * r + [Fraction(0)] * 2 for _ in range(2)])
    return tuple(tuple(row) for row in rows)


def verify_antepenultimate_face_formula() -> int:
    """Reconstruct the two-parameter face polynomial by literal permanents."""
    b_variable: BiPoly = {(1, 0): Fraction(1)}
    d_variable: BiPoly = {(0, 1): Fraction(1)}
    polynomial = None
    cases = 0
    for n in range(4, 7):
        polynomial = antepenultimate_face_polynomial(
            n, bipoly_add(b_variable, d_variable), bipoly_mul(b_variable, d_variable)
        )
        order = n + 2
        for b_index in range(n + 1):
            for d_index in range(n + 1):
                cases += 1
                b_value = Fraction(b_index, 2 * n)
                d_value = Fraction(d_index, 2 * n)
                matrix = antepenultimate_face_matrix(n, b_value, d_value)
                require(
                    all(sum(row) == 1 for row in matrix),
                    f"n={n}: antepenultimate face row sum",
                )
                require(
                    all(
                        sum(matrix[row][column] for row in range(order)) == 1
                        for column in range(order)
                    ),
                    f"n={n}: antepenultimate face column sum",
                )
                require(
                    matrix[0][0] == 0
                    and all(
                        matrix[row][column] == 0
                        for row in range(n, n + 2)
                        for column in range(n, n + 2)
                    ),
                    f"n={n}: antepenultimate face zero pattern",
                )
                direct = matching_sums(matrix)[order]
                require(
                    direct == bipoly_eval(polynomial, b_value, d_value),
                    f"antepenultimate permanent formula failed: {(n, b_index, d_index)}",
                )
    return cases


def antepenultimate_base_permanent(n: int) -> Fraction:
    """Permanent of the lift of the uniform matrix at k=n-2."""
    return Fraction(
        factorial(n - 2) * (n - 2) ** (n - 2) * (n - 1) ** 2,
        n ** (2 * n - 2),
    )


def antepenultimate_face_floor_permanent(n: int) -> Fraction:
    return antepenultimate_base_permanent(n) * (1 + Fraction(1, 3 * n * n))


def antepenultimate_face_domain_polynomials(n: int) -> tuple[BiPoly, BiPoly]:
    """Pull the feasible (p,q) lens back to two p,w rectangles."""
    p_value: BiPoly = {(1, 0): Fraction(1)}
    w_value: BiPoly = {(0, 1): Fraction(1)}
    p_minus_one = bipoly_add(p_value, {(0, 0): Fraction(-1)})
    lower_q = bipoly_scale(
        bipoly_mul(w_value, bipoly_pow(p_value, 2)), Fraction(1, 4)
    )
    upper_q = bipoly_scale(
        bipoly_add(
            bipoly_add(bipoly_scale(p_value, 2), {(0, 0): Fraction(-1)}),
            bipoly_mul(w_value, bipoly_pow(p_minus_one, 2)),
        ),
        Fraction(1, 4),
    )
    negative_floor: BiPoly = {
        (0, 0): -antepenultimate_face_floor_permanent(n)
    }
    lower = bipoly_add(
        antepenultimate_face_polynomial(n, p_value, lower_q), negative_floor
    )
    upper = bipoly_add(
        antepenultimate_face_polynomial(n, p_value, upper_q), negative_floor
    )
    return lower, upper


def verify_antepenultimate_face_floors() -> tuple[int, int]:
    cases = 0
    leaves = 0
    for n in range(ANTEPENULTIMATE_MIN_N, ANTEPENULTIMATE_MAX_N + 1):
        cases += 1
        lower, upper = antepenultimate_face_domain_polynomials(n)
        lower_coefficients = tensor_bernstein_coefficients(
            lower, Fraction(0), Fraction(1, 2), Fraction(0), Fraction(1)
        )
        upper_coefficients = tensor_bernstein_coefficients(
            upper, Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(1)
        )
        probe_first = Fraction(1, 3)
        probe_second = Fraction(2, 5)
        require(
            tensor_bernstein_eval(
                lower_coefficients, probe_first, probe_second
            )
            == bipoly_eval(lower, probe_first / 2, probe_second),
            f"n={n}: lower Bernstein reconstruction",
        )
        require(
            tensor_bernstein_eval(
                upper_coefficients, probe_first, probe_second
            )
            == bipoly_eval(upper, Fraction(1, 2) + probe_first / 2, probe_second),
            f"n={n}: upper Bernstein reconstruction",
        )
        low_first, high_first = split_bernstein_first(lower_coefficients)
        low_low, low_high = split_bernstein_second(low_first)
        high_low, high_high = split_bernstein_second(high_first)
        split_checks = (
            (low_low, probe_first / 2, probe_second / 2),
            (low_high, probe_first / 2, Fraction(1, 2) + probe_second / 2),
            (high_low, Fraction(1, 2) + probe_first / 2, probe_second / 2),
            (
                high_high,
                Fraction(1, 2) + probe_first / 2,
                Fraction(1, 2) + probe_second / 2,
            ),
        )
        for child, parent_first, parent_second in split_checks:
            require(
                tensor_bernstein_eval(child, probe_first, probe_second)
                == tensor_bernstein_eval(
                    lower_coefficients, parent_first, parent_second
                ),
                f"n={n}: Bernstein subdivision reconstruction",
            )
        lower_leaves, _ = certify_tensor_bernstein_positive(
            lower_coefficients, 2, f"n={n}, lower lens"
        )
        upper_leaves, _ = certify_tensor_bernstein_positive(
            upper_coefficients, 2, f"n={n}, upper lens"
        )
        require(
            lower_leaves + upper_leaves == 8,
            f"n={n}: antepenultimate Bernstein partition changed",
        )
        leaves += lower_leaves + upper_leaves
    return cases, leaves


def antepenultimate_lift_floor(n: int) -> Fraction:
    """Normalized sigma_(n-2) floor translated from the order-(n+2) lift."""
    result = gamma(n, n - 2) * (1 + Fraction(1, 3 * n * n))
    translated = (
        antepenultimate_face_floor_permanent(n)
        * Fraction(n**n, (n - 1) ** 2 * (n - 2) ** (n - 2))
    )
    require(result == translated, f"n={n}: antepenultimate lift translation")
    return result


def conservative_deficit_coefficient(n: int, k: int, d: int) -> Fraction:
    """Coefficient valid once a positive d-subset excess has been localized below 1."""
    return Fraction(k * (k - 1), 6 * (n - 1) * d * (n - d))


def bernoulli_margin(n: int, k: int, coefficient: Fraction) -> Fraction:
    floor = one_zero_barycentre_subpermanent(n, k)
    return floor - gamma(n, k) - Fraction(k * k, 4) * floor * floor / coefficient


def margin_with_floor(n: int, k: int, coefficient: Fraction, floor: Fraction) -> Fraction:
    return floor - gamma(n, k) - Fraction(k * k, 4) * floor * floor / coefficient


def hall_cuts(n: int) -> tuple[tuple[int, int, int], ...]:
    cuts: list[tuple[int, int, int]] = [(n - 1, 0, 1)]  # marginal cut
    for a in range(1, n - 1):
        for b in range(1, min(a, n - a - 1) + 1):
            p = n - a - b
            if p >= 1:
                cuts.append((a, b, p))
    return tuple(cuts)


def cut_coefficient(n: int, k: int, a: int, b: int, p: int) -> Fraction | None:
    target = gamma(n, k)
    row_coefficient = conservative_deficit_coefficient(n, k, a)
    if row_coefficient <= target:
        return None  # the e<1 localization has not been certified
    if b == 0:
        require((a, p) == (n - 1, 1), "unexpected marginal cut")
        return row_coefficient
    column_coefficient = conservative_deficit_coefficient(n, k, b)
    if column_coefficient <= target:
        return None
    return Fraction(p * p, 1) / (1 / row_coefficient + 1 / column_coefficient)


def all_conditional_margins_close(n: int, k: int) -> bool:
    for a, b, p in hall_cuts(n):
        coefficient = cut_coefficient(n, k, a, b, p)
        if coefficient is None or bernoulli_margin(n, k, coefficient) <= 0:
            return False
    return True


def verify_penultimate_margin_table() -> tuple[int, int]:
    require(
        not all(
            (coefficient := cut_coefficient(17, 16, a, b, p)) is not None
            and margin_with_floor(17, 16, coefficient, penultimate_lift_floor(17)) > 0
            for a, b, p in hall_cuts(17)
        ),
        "the conservative penultimate margin unexpectedly closes n=17",
    )
    cut_checks = 0
    for n in range(PENULTIMATE_MIN_N, PENULTIMATE_MAX_N + 1):
        k = n - 1
        floor = penultimate_lift_floor(n)
        for a, b, p in hall_cuts(n):
            cut_checks += 1
            coefficient = cut_coefficient(n, k, a, b, p)
            require(coefficient is not None, f"n={n}: penultimate localization")
            require(
                margin_with_floor(n, k, coefficient, floor) > 0,
                f"n={n}, cut={(a, b, p)}: penultimate margin",
            )
    return PENULTIMATE_MAX_N - PENULTIMATE_MIN_N + 1, cut_checks


def verify_antepenultimate_margin_table() -> tuple[int, int]:
    expected_bad_17 = {
        (8, 8, 1),
        (9, 7, 1),
        (10, 6, 1),
        (11, 5, 1),
        (12, 4, 1),
    }
    bad_17: set[tuple[int, int, int]] = set()
    candidate_17 = antepenultimate_lift_floor(17)
    for cut in hall_cuts(17):
        coefficient = cut_coefficient(17, 15, *cut)
        if (
            coefficient is None
            or margin_with_floor(17, 15, coefficient, candidate_17) <= 0
        ):
            bad_17.add(cut)
    require(
        bad_17 == expected_bad_17,
        f"the conservative antepenultimate n=17 boundary changed: {bad_17}",
    )

    cut_checks = 0
    for n in range(ANTEPENULTIMATE_MIN_N, ANTEPENULTIMATE_MAX_N + 1):
        k = n - 2
        floor = antepenultimate_lift_floor(n)
        for a, b, p in hall_cuts(n):
            cut_checks += 1
            coefficient = cut_coefficient(n, k, a, b, p)
            require(coefficient is not None, f"n={n}: antepenultimate localization")
            require(
                margin_with_floor(n, k, coefficient, floor) > 0,
                f"n={n}, cut={(a, b, p)}: antepenultimate margin",
            )
    return (
        ANTEPENULTIMATE_MAX_N - ANTEPENULTIMATE_MIN_N + 1,
        cut_checks,
    )


EXPECTED_FIRST_CLOSED_K = {
    17: 16,
    18: 14,
    19: 14,
    20: 13,
    21: 13,
    22: 12,
    23: 12,
    24: 12,
    25: 12,
    26: 12,
    27: 11,
    28: 11,
    29: 11,
    30: 11,
    31: 11,
    32: 11,
    33: 11,
    34: 11,
    35: 11,
    36: 11,
    37: 11,
    38: 11,
    39: 11,
    40: 10,
}


def verify_conditional_margin_table() -> tuple[int, int]:
    closed_pairs = 0
    cut_checks = 0
    require(
        not any(all_conditional_margins_close(16, k) for k in range(3, 17)),
        "the conservative table unexpectedly starts below n=17",
    )
    for n in range(MARGIN_MIN_N, MARGIN_MAX_N + 1):
        closed = [k for k in range(3, n + 1) if all_conditional_margins_close(n, k)]
        expected_first = EXPECTED_FIRST_CLOSED_K[n]
        require(
            closed == list(range(expected_first, n + 1)),
            f"conditional closed band changed at n={n}: {closed}",
        )
        closed_pairs += len(closed)
        for k in closed:
            cut_checks += len(hall_cuts(n))
    return closed_pairs, cut_checks


def main() -> None:
    identity_cases = verify_subset_deficit_identities()
    lift_identity_cases = verify_lift_identity()
    formula_cases, gap_cases = verify_one_zero_face_formula()
    two_zero_formula_cases = verify_two_zero_permanent_formula()
    lifted_face_cases = verify_penultimate_two_zero_faces()
    penultimate_pairs, penultimate_cuts = verify_penultimate_margin_table()
    antepenultimate_formula_cases = verify_antepenultimate_face_formula()
    antepenultimate_face_cases, antepenultimate_leaves = (
        verify_antepenultimate_face_floors()
    )
    antepenultimate_pairs, antepenultimate_cuts = (
        verify_antepenultimate_margin_table()
    )
    closed_pairs, cut_checks = verify_conditional_margin_table()

    print(f"elementary-symmetric derivative identities: {identity_cases}")
    print(f"subpermanent-to-permanent lift identities: {lift_identity_cases}")
    print(f"one-zero barycentre matching formulas: {formula_cases}")
    print(f"strict barycentre-vs-uniform comparisons: {gap_cases}")
    print(f"two-zero permanent formula checks: {two_zero_formula_cases}")
    print(f"proved penultimate two-zero lift faces: {lifted_face_cases}")
    print(
        "proved penultimate conditional-structure margins: "
        f"{penultimate_pairs} (n,k) pairs, {penultimate_cuts} Hall cuts"
    )
    print(
        "antepenultimate literal permanent formulas: "
        f"{antepenultimate_formula_cases}"
    )
    print(
        "proved antepenultimate lift faces: "
        f"{antepenultimate_face_cases} cases, {antepenultimate_leaves} Bernstein leaves"
    )
    print(
        "proved antepenultimate conditional-structure margins: "
        f"{antepenultimate_pairs} (n,k) pairs, {antepenultimate_cuts} Hall cuts"
    )
    print(
        "conditional one-zero-face margin table: "
        f"{closed_pairs} (n,k) pairs, {cut_checks} Hall cuts"
    )
    print("PROVED SUBSET-DEFICIT REDUCTION CERTIFIED")
    print("PROVED PENULTIMATE FACE MARGINS CERTIFIED")
    print("PROVED ANTEPENULTIMATE FACE MARGINS CERTIFIED")
    print("CONDITIONAL SUB-DITTERT MARGINS CERTIFIED")
    print("SUB-DITTERT REDUCTIONS CERTIFIED")


if __name__ == "__main__":
    main()
