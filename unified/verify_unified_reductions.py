#!/usr/bin/env python3
"""Exact checker for the common reductions in the unified proof note.

Only integer and fractions.Fraction arithmetic is used for proof decisions.
The program deliberately avoids executable ``assert`` statements, so running
it with ``python -O`` performs exactly the same checks.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb, factorial
from typing import Iterable, Sequence

Poly = tuple[Fraction, ...]  # coefficients in increasing powers
BiPoly = dict[tuple[int, int], Fraction]  # coefficients of s^i p^j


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


def poly_mul(left: Poly, right: Poly) -> Poly:
    result = [Fraction(0) for _ in range(len(left) + len(right) - 1)]
    for i, x_value in enumerate(left):
        for j, y_value in enumerate(right):
            result[i + j] += x_value * y_value
    return trim(result)


def poly_scale(poly: Poly, scalar: Fraction | int) -> Poly:
    return trim(tuple(Fraction(scalar) * value for value in poly))


def poly_pow(poly: Poly, exponent: int) -> Poly:
    if exponent < 0:
        raise ValueError("negative polynomial exponent")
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
    return trim(tuple(Fraction(i) * poly[i] for i in range(1, len(poly))))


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
    if poly == (0,):
        raise ValueError("zero polynomial has no Sturm sequence")
    sequence = [poly, poly_derivative(poly)]
    if sequence[-1] == (0,):
        return sequence[:-1]
    while True:
        _, remainder = poly_divmod(sequence[-2], sequence[-1])
        if remainder == (0,):
            return sequence
        sequence.append(poly_scale(remainder, -1))


def sign(value: Fraction) -> int:
    return (value > 0) - (value < 0)


def sign_variations(values: Iterable[Fraction]) -> int:
    signs = [sign(value) for value in values if value]
    return sum(left != right for left, right in zip(signs, signs[1:]))


def sturm_root_count(poly: Poly, left: Fraction, right: Fraction) -> int:
    require(left < right, "bad Sturm interval")
    require(
        poly_eval(poly, left) != 0 and poly_eval(poly, right) != 0,
        "a Sturm endpoint is a root",
    )
    sequence = sturm_sequence(poly)
    return sign_variations(poly_eval(item, left) for item in sequence) - sign_variations(
        poly_eval(item, right) for item in sequence
    )


def monomial(power: int) -> Poly:
    return tuple([Fraction(0)] * power + [Fraction(1)])


def linear(constant: int | Fraction, slope: int | Fraction) -> Poly:
    return (Fraction(constant), Fraction(slope))


def compose_affine(poly: Poly, left: Fraction, width: Fraction) -> Poly:
    result: Poly = (Fraction(0),)
    for coefficient in reversed(poly):
        result = poly_add(poly_mul(result, (left, width)), (coefficient,))
    return result


def power_to_bernstein(poly: Poly, left: Fraction, right: Fraction) -> Poly:
    degree = len(poly) - 1
    power = compose_affine(poly, left, right - left)
    power += (Fraction(0),) * (degree + 1 - len(power))
    return tuple(
        sum(
            power[k] * Fraction(comb(index, k), comb(degree, k))
            for k in range(index + 1)
        )
        for index in range(degree + 1)
    )


def gamma(n: int) -> Fraction:
    return Fraction(1) if n == 0 else Fraction(factorial(n), n**n)


def kappa(n: int) -> Fraction:
    return Fraction(factorial(n - 2)) * Fraction(n - 2, (n - 1) ** 2) ** (n - 2)


def face_lower_bound(n: int) -> Fraction:
    return kappa(n) * (1 + Fraction(1, 2 * n * n))


def decimal_string(value: Fraction, digits: int = 12) -> str:
    prefix = "-" if value < 0 else ""
    value = abs(value)
    whole, remainder = divmod(value.numerator, value.denominator)
    decimals: list[str] = []
    for _ in range(digits):
        remainder *= 10
        digit, remainder = divmod(remainder, value.denominator)
        decimals.append(str(digit))
    return f"{prefix}{whole}." + "".join(decimals)


def bipoly_add(left: BiPoly, right: BiPoly) -> BiPoly:
    result = dict(left)
    for key, value in right.items():
        result[key] = result.get(key, Fraction(0)) + value
        if result[key] == 0:
            del result[key]
    return result


def bipoly_scale(poly: BiPoly, scalar: Fraction | int) -> BiPoly:
    return {key: Fraction(scalar) * value for key, value in poly.items() if value}


def bipoly_mul(left: BiPoly, right: BiPoly) -> BiPoly:
    result: BiPoly = {}
    for (i, j), x_value in left.items():
        for (k, ell), y_value in right.items():
            key = (i + k, j + ell)
            result[key] = result.get(key, Fraction(0)) + x_value * y_value
    return {key: value for key, value in result.items() if value}


def bipoly_diff_p(poly: BiPoly) -> BiPoly:
    return {(i, j - 1): j * value for (i, j), value in poly.items() if j}


def verify_two_zero_equalization(n: int) -> None:
    m = n - 2
    one: BiPoly = {(0, 0): Fraction(1)}
    s_value: BiPoly = {(1, 0): Fraction(1)}
    p_value: BiPoly = {(0, 1): Fraction(1)}
    x_value = bipoly_scale(
        bipoly_add(one, bipoly_scale(s_value, -1)), Fraction(1, m)
    )
    x1x2: BiPoly = {
        (0, 0): Fraction(1),
        (1, 0): Fraction(-m),
        (0, 1): Fraction(m * m),
    }
    mixed: BiPoly = {
        (2, 0): Fraction(1),
        (0, 1): Fraction(-2),
        (1, 1): Fraction(-m),
    }
    expression = bipoly_mul(bipoly_mul(x_value, x_value), x1x2)
    expression = bipoly_add(
        expression, bipoly_scale(bipoly_mul(x_value, mixed), m)
    )
    expression = bipoly_add(
        expression, bipoly_scale(bipoly_mul(p_value, p_value), m * (m - 1))
    )
    expected: BiPoly = {
        (0, 1): Fraction(2 * m * (m - 1)),
        (2, 0): Fraction(m + 1),
        (1, 0): Fraction(-m),
        (0, 0): Fraction(-1),
    }
    require(bipoly_diff_p(expression) == expected, f"n={n}: equalization identity")
    require(-1 + Fraction(2, m) + Fraction(4, m * m) < 0, f"n={n}: equalization sign")


def two_zero_permanent_polynomial(n: int) -> Poly:
    """Permanent on the equalized two-independent-zero face."""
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


def verify_face_family() -> Fraction:
    """Certify the same strict face gap for every 6 <= n <= 16."""
    smallest_gap: Fraction | None = None
    z_value = monomial(1)
    for n in range(6, 17):
        m = n - 2
        verify_two_zero_equalization(n)

        # Check the compact derivative factorization used in the note.
        q_value = poly_add(
            poly_scale(
                poly_mul(poly_pow(linear(1, -1), 2), poly_pow(linear(2, -m), 2)),
                4,
            ),
            poly_add(
                poly_scale(
                    poly_mul(
                        poly_mul(linear(1, -1), linear(2, -m)),
                        poly_pow(z_value, 2),
                    ),
                    4 * m * m,
                ),
                poly_scale(poly_pow(z_value, 4), m**3 * (m - 1)),
            ),
        )
        derivative_bracket = poly_sub(
            poly_mul(linear(1, -1), poly_derivative(q_value)),
            poly_scale(q_value, m - 2),
        )
        cubic = (
            Fraction(-8),
            Fraction(8 * (m + 2)),
            Fraction(-4 * (m + 1) * (m + 2)),
            Fraction(m * (m * m + 3 * m + 4)),
        )
        expected = poly_scale(poly_mul(linear(-4, m + 2), cubic), -m)
        require(derivative_bracket == expected, f"n={n}: derivative factorization")
        discriminant = -32 * (m - 1) * (m + 2) * (m * m + 2 * m + 4)
        require(discriminant < 0, f"n={n}: cubic derivative discriminant")
        require(poly_eval(cubic, 0) == -8, f"n={n}: cubic left endpoint")
        require(poly_eval(cubic, Fraction(2, m)) == Fraction(8, m), f"n={n}: cubic right endpoint")

        permanent = two_zero_permanent_polynomial(n)
        lower = face_lower_bound(n)
        difference = poly_sub(permanent, (lower,))
        left = Fraction(m - 2, m * m)
        right = Fraction(1, m)
        require(poly_eval(difference, left) > 0, f"n={n}: face left endpoint")
        require(poly_eval(difference, right) > 0, f"n={n}: face right endpoint")
        require(sturm_root_count(difference, left, right) == 0, f"n={n}: face roots")
        require(lower > gamma(n), f"n={n}: face bound is not strict")
        gap = lower - gamma(n)
        if smallest_gap is None or gap < smallest_gap:
            smallest_gap = gap
    require(smallest_gap is not None, "empty face family")
    return smallest_gap


def verify_subset_deficit_constants() -> None:
    """Check the rational constants behind the common subset-deficit lemma."""
    gamma_8 = gamma(8)
    for n in range(8, 17):
        require(n * gamma(n) <= 8 * gamma_8, f"n={n}: n*gamma_n monotonicity")
    require(Fraction(8) * gamma_8 / (2 * (1 - gamma_8)) < Fraction(1, 100), "Pinsker localization")
    require(gamma_8 / (1 - gamma_8) < Fraction(1, 400), "log localization")
    taylor_factor = Fraction(1987, 2187)
    require(taylor_factor == 1 - Fraction(200, 2187), "Taylor remainder constant")
    require(taylor_factor * Fraction(400, 401) > Fraction(7, 8), "subset coefficient")


def staircase_permanent(n: int, a: int, b: int) -> Fraction:
    p = n - a - b
    return gamma(n - a) * gamma(n - b) / gamma(p)


def verify_proper_cuts() -> dict[int, Fraction]:
    """Replace the old cut-by-cut bounds by one formula and three n=8 rows."""
    expected_minima = {
        8: Fraction(332_327_103_594_878_571_525, 25_110_935_159_513_601_068_367_872),
        9: Fraction(31_608_564_744_935_134_096_385, 5_646_733_123_551_136_024_526_585_856),
        10: Fraction(
            14_442_987_620_156_285_031_450_708_337,
            7_359_576_089_447_257_554_565_005_764_062_500,
        ),
        11: Fraction(
            514_919_568_949_017_703_661_841_411_828_123,
            791_547_381_622_314_453_125_000_000_000_000_000_000,
        ),
        12: Fraction(
            312_835_063_594_659_931_964_288_095_794_389_184_779_825,
            1_474_291_777_947_101_468_478_073_340_623_697_958_112_048_201_728,
        ),
        13: Fraction(
            11_892_260_953_480_379_967_741_067_076_276_530_852_683_725,
            172_017_983_524_758_395_797_400_535_345_077_814_564_876_164_530_176,
        ),
    }
    minima: dict[int, Fraction] = {}
    for n in range(8, 14):
        minimum: Fraction | None = None
        minimum_pair: tuple[int, int] | None = None
        for a in range(1, n):
            for b in range(1, n - a):
                p = n - a - b
                if n == 8 and p == 1:
                    continue
                nu = staircase_permanent(n, a, b)
                supported_permutations = Fraction(
                    factorial(n - b) * factorial(n - a), factorial(p)
                )
                permutation_weight = (
                    Fraction(1, (n - b) ** a)
                    * Fraction(1, (n - a) ** b)
                    * Fraction(p**p, ((n - a) * (n - b)) ** p)
                )
                require(
                    supported_permutations * permutation_weight == nu,
                    f"n={n}, a={a}, b={b}: staircase count",
                )
                line_weight = a * (n - a) + b * (n - b)
                margin = nu - gamma(n) - Fraction(4 * n * line_weight, 7 * p * p) * nu * nu
                require(margin > 0, f"n={n}, a={a}, b={b}: proper-cut margin")
                if minimum is None or margin < minimum:
                    minimum = margin
                    minimum_pair = (a, b)
        require(minimum is not None, f"n={n}: no proper cuts")
        require(minimum_pair == (1, 1), f"n={n}: unexpected worst proper cut {minimum_pair}")
        require(minimum == expected_minima[n], f"n={n}: proper-cut minimum changed")
        minima[n] = minimum

    # The three p=1 cases in dimension eight use a quadratic Bernoulli term.
    s_value = monomial(1)
    bernoulli_remainder = poly_sub(
        poly_pow(linear(1, -1), 8),
        (Fraction(1), Fraction(-8), Fraction(20)),
    )
    quotient, remainder = poly_divmod(bernoulli_remainder, poly_pow(s_value, 2))
    require(remainder == (0,), "n=8 Bernoulli factorization")
    require(min(power_to_bernstein(quotient, 0, Fraction(3, 20))) >= 0, "n=8 Bernoulli inequality")
    expected_single_bridge = {
        (1, 6): Fraction(782_147_962_755, 16_918_482_361_647_104),
        (2, 5): Fraction(2_120_605, 27_614_380_032),
        (3, 4): Fraction(44_191_521, 586_956_800_000),
    }
    for a, b in ((1, 6), (2, 5), (3, 4)):
        nu = staircase_permanent(8, a, b)
        line_weight = a * (8 - a) + b * (8 - b)
        coefficient = Fraction(7 * 8, 16 * line_weight)
        require(gamma(8) / coefficient < Fraction(9, 400), f"n=8, ({a},{b}): s localization")
        margin = nu - gamma(8) - Fraction(16) * nu * nu / (20 * nu + coefficient)
        require(margin > 0, f"n=8, ({a},{b}): single-bridge margin")
        require(margin == expected_single_bridge[(a, b)], f"n=8, ({a},{b}): margin changed")
    return minima


def verify_marginal_10_13() -> dict[int, Fraction]:
    gamma_10 = gamma(10)
    c0 = Fraction(91, 192) * (1 + (1 - gamma_10) ** 2)
    expected_c0 = Fraction(444_174_726_130_499, 468_750_000_000_000)
    require(c0 == expected_c0, "marginal c0 identity")
    require(gamma_10 * 2500 < c0, "marginal localization a<1/50")
    margins: dict[int, Fraction] = {}
    for n in range(10, 14):
        taylor_coefficient = Fraction(n * (n - 1), 2) * Fraction(49, 50) ** (n - 2)
        require(taylor_coefficient >= 38, f"n={n}: marginal Taylor coefficient")
        lower = face_lower_bound(n)
        margin = lower - gamma(n) - Fraction(n * n) * lower * lower / (4 * (c0 + 38 * lower))
        require(margin > 0, f"n={n}: unified marginal margin")
        margins[n] = margin
    return margins


def support_base_polynomials(n: int) -> tuple[Poly, Poly, Poly, Poly, Poly]:
    gamma_n = gamma(n)
    e_value = linear(1, -(2 - gamma_n))
    h_numerator = poly_scale(monomial(1), 1 - gamma_n)
    t_value = poly_sub(e_value, poly_scale(h_numerator, Fraction(1, n - 1)))
    e_power = poly_pow(e_value, n - 1)
    q_numerator = poly_sub(poly_scale(e_power, 2 - gamma_n), poly_pow(t_value, n - 1))
    return e_value, h_numerator, t_value, e_power, q_numerator


def marginal_numerator(n: int, lower_bound: Fraction) -> tuple[Poly, Poly]:
    gamma_n = gamma(n)
    one_minus_a = linear(1, -1)
    row_bound = poly_mul(one_minus_a, poly_pow(linear(1, Fraction(1, n - 1)), n - 1))
    denominator = linear(1, -(2 - gamma_n))
    h_numerator = poly_scale(monomial(1), 1 - gamma_n)
    column_numerator = poly_mul(
        poly_add(denominator, h_numerator),
        poly_pow(poly_sub(poly_scale(denominator, n - 1), h_numerator), n - 1),
    )
    common = poly_scale(poly_pow(denominator, n), (n - 1) ** (n - 1))
    deficit = poly_sub(poly_scale(common, 2), poly_add(poly_mul(row_bound, common), column_numerator))
    deficit_minus_gamma = poly_sub(deficit, poly_scale(common, gamma_n))
    contradiction = poly_add(
        deficit_minus_gamma,
        poly_scale(poly_mul(poly_pow(one_minus_a, n), common), lower_bound),
    )
    return contradiction, deficit_minus_gamma


def support_gap(n: int, zero_count: int, lower_bound: Fraction, case_bound: Fraction) -> Poly:
    gamma_n = gamma(n)
    support_size = n - zero_count
    one_minus_a = linear(1, -1)
    e_value, h_numerator, t_value, e_power, q_numerator = support_base_polynomials(n)
    r_numerator = poly_sub(
        poly_mul(
            poly_add((2 - gamma_n,), poly_scale(poly_pow(one_minus_a, n), case_bound)),
            poly_pow(e_value, n),
        ),
        poly_mul(poly_add(e_value, h_numerator), poly_pow(t_value, n - 1)),
    )
    weighted_q = poly_sub(
        poly_mul(linear(n - 1, 1), q_numerator),
        poly_scale(e_power, support_size - 1),
    )
    left_side = poly_scale(
        poly_mul(poly_pow(q_numerator, n - 1), r_numerator),
        zero_count**zero_count,
    )
    right_side = poly_mul(
        poly_mul(one_minus_a, poly_pow(e_value, n + (n - 1) * (support_size - 1))),
        poly_pow(weighted_q, zero_count),
    )
    return poly_sub(left_side, right_side)


def verify_small_marginals() -> dict[str, Fraction]:
    """Certify the two residual support lemmas for n=8 and n=9."""
    minima: dict[str, Fraction] = {}
    for n, split, right in ((8, Fraction(1, 400), Fraction(1, 20)), (9, Fraction(1, 500), Fraction(3, 100))):
        lower = face_lower_bound(n)
        near_zero, deficit_minus_gamma = marginal_numerator(n, lower)
        require(poly_eval(near_zero, 0) > 0 and poly_eval(near_zero, split) > 0, f"n={n}: near-zero endpoints")
        require(sturm_root_count(near_zero, 0, split) == 0, f"n={n}: near-zero roots")
        require(poly_eval(deficit_minus_gamma, right) > 0, f"n={n}: feasible marginal localization")
        e_value, _, _, e_power, q_numerator = support_base_polynomials(n)
        require(poly_eval(e_value, right) > 0, f"n={n}: support denominator")
        require(poly_eval(poly_sub(q_numerator, e_power), split) > 0, f"n={n}: q>1")

        zero_counts = range(1, 7) if n == 8 else (7,)
        for zero_count in zero_counts:
            if n == 8:
                staircase_bound = gamma(n - zero_count) * gamma(n - 1) / gamma(n - zero_count - 1)
                case_bound = max(lower, staircase_bound)
            else:
                # For n=9 the support maximization is monotone in its size;
                # the sparsest column z=7 is therefore the only endpoint case.
                case_bound = lower
            gap = support_gap(n, zero_count, lower, case_bound)
            coefficients = power_to_bernstein(gap, split, right)
            minimum = min(coefficients)
            require(minimum > 0, f"n={n}, z={zero_count}: support gap")
            minima[f"n{n}z{zero_count}"] = minimum
    return minima


def verify_global_14_16() -> dict[int, Fraction]:
    margins: dict[int, Fraction] = {}
    for n in range(14, 17):
        lower = face_lower_bound(n)
        require(Fraction(n) * gamma(n) / (1 - gamma(n)) < 1, f"n={n}: scaling precondition")
        margin = lower - gamma(n) - Fraction(n**3) * lower * lower / (4 * (1 - gamma(n)))
        require(margin > 0, f"n={n}: joint-deficit margin")
        margins[n] = margin
    return margins


def verify_n6_reduction() -> Fraction:
    """Eliminate all 25 Hall cases of type (a,b,p)=(1,1,4)."""
    d_half_q = poly_sub(
        (Fraction(1),),
        poly_mul(linear(1, Fraction(1, 2)), poly_pow(linear(1, Fraction(-1, 10)), 5)),
    )
    contradiction = poly_add(
        poly_sub(poly_scale(poly_pow(linear(1, Fraction(-1, 4)), 6), face_lower_bound(6)), (gamma(6),)),
        poly_scale(d_half_q, 2),
    )
    denominator = 1_012_500_000
    integral_coefficients = tuple(value * denominator for value in contradiction)
    expected = (
        521_432,
        -24_219_648,
        318_887_280,
        -86_045_760,
        10_058_580,
        -580_608,
        14_067,
    )
    require(integral_coefficients == expected, "n=6 contradiction polynomial identity")
    require(poly_eval(contradiction, 0) > 0, "n=6 contradiction at zero")
    right = Fraction(11, 25)
    require(poly_eval(contradiction, right) > 0, "n=6 contradiction at localization endpoint")
    require(sturm_root_count(contradiction, 0, right) == 0, "n=6 contradiction roots")

    # d''(e)=6(e-5)^3(e-1)/625 is positive throughout the used range e<1.
    deficit = poly_sub((Fraction(1),), poly_mul(linear(1, 1), poly_pow(linear(1, Fraction(-1, 5)), 5)))
    expected_second = poly_scale(poly_mul(poly_pow(linear(-5, 1), 3), linear(-1, 1)), Fraction(6, 625))
    require(poly_derivative(poly_derivative(deficit)) == expected_second, "n=6 deficit convexity identity")
    require(poly_eval(expected_second, Fraction(11, 50)) > 0, "n=6 deficit convexity range")
    return min(poly_eval(contradiction, 0), poly_eval(contradiction, right))


def main() -> None:
    smallest_face_gap = verify_face_family()
    verify_subset_deficit_constants()
    cut_margins = verify_proper_cuts()
    marginal_margins = verify_marginal_10_13()
    support_margins = verify_small_marginals()
    global_margins = verify_global_14_16()
    n6_margin = verify_n6_reduction()

    print("common two-zero face family: n=6..16 certified")
    print(f"smallest L_n-gamma_n: {decimal_string(smallest_face_gap)}")
    print("common subset-deficit lemma: constants certified")
    print("proper Hall cuts: n=8..13 certified")
    print(f"smallest proper-cut margin: {decimal_string(min(cut_margins.values()))}")
    print("marginal cuts: n=10..13 certified by one formula")
    print(f"smallest marginal margin: {decimal_string(min(marginal_margins.values()))}")
    print("residual support lemmas: n=8,9 certified")
    print(f"smallest support Bernstein coefficient: {decimal_string(min(support_margins.values()))}")
    print("joint-deficit scaling: n=14..16 certified")
    print(f"smallest joint-deficit margin: {decimal_string(min(global_margins.values()))}")
    print(f"n=6 Hall type (1,1,4) scalar margin: {decimal_string(n6_margin)}")
    print("UNIFIED REDUCTIONS CERTIFIED")


if __name__ == "__main__":
    main()
