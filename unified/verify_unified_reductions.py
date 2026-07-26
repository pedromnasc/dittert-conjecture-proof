#!/usr/bin/env python3
"""Exact checker for the reusable scaling architecture of the unified note.

Every finite obligation of the note reduces to one scaling functional

    Psi(u) = M (1-u)^n - gamma_n + Delta(u),

where ``M`` is a lower bound for the permanent of the dominated doubly
stochastic matrix and ``Delta`` is a lower bound for the row/column deficit.
The admissible choices of ``Delta`` are checked here:

* the Bernoulli bound ``C u^2``, which closes every Hall cut for ``n >= 11``;
* its sharp quadratic refinement, which closes 49 of the 51 Hall cuts in
  dimensions ``8 <= n <= 10``;
* the exact arithmetic-geometric bound, which closes the near-zero part of
  those two rows and the dimension-six Hall type ``(1,1,4)``; and
* the support-cap bound, which closes the remainder of the two rows.

Only integer and fractions.Fraction arithmetic is used for proof decisions.
The program deliberately avoids executable ``assert`` statements, so running
it with ``python -O`` performs exactly the same checks.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb, factorial, isqrt
from typing import Iterable, Iterator, Sequence

Poly = tuple[Fraction, ...]  # coefficients in increasing powers
BiPoly = dict[tuple[int, int], Fraction]  # coefficients of s^i p^j

LOCALISATION_DENOMINATOR = 10**6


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


def ceil_sqrt(value: Fraction, denominator: int = LOCALISATION_DENOMINATOR) -> Fraction:
    """Smallest multiple of 1/denominator whose square is at least ``value``."""
    require(value >= 0, "negative radicand")
    numerator = isqrt(
        (value.numerator * denominator * denominator) // value.denominator
    ) + 2
    while Fraction(numerator - 1, denominator) ** 2 >= value:
        numerator -= 1
    result = Fraction(numerator, denominator)
    require(result * result >= value, "rational square root is not an upper bound")
    return result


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


# ---------------------------------------------------------------------------
# Section 3: the permanent floor M
# ---------------------------------------------------------------------------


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
    """Certify the strict two-zero face gap for every 6 <= n <= 10."""
    smallest_gap: Fraction | None = None
    z_value = monomial(1)
    for n in range(6, 11):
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
        require(
            poly_eval(cubic, Fraction(2, m)) == Fraction(8, m),
            f"n={n}: cubic right endpoint",
        )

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


def staircase_permanent(n: int, a: int, b: int) -> Fraction:
    """Hwang's minimum permanent on the staircase face with an a x b zero block."""
    p = n - a - b
    return gamma(n - a) * gamma(n - b) / gamma(p)


def verify_staircase_structure() -> None:
    """The staircase floor is a permutation count, and (1,1) is its minimum.

    The ratio nu(a+1,b)/nu(a,b) equals tau(n-a)/tau(n-a-b) with
    tau(k) = (1 + 1/(k-1))^(k-1) increasing, so nu is smallest at a=b=1.
    """
    def tau(k: int) -> Fraction:
        return Fraction(k, k - 1) ** (k - 1)

    for k in range(2, 17):
        require(tau(k) < tau(k + 1), f"tau is not increasing at k={k}")
    for n in range(6, 17):
        for a in range(1, n):
            for b in range(1, min(a, n - a - 1) + 1):
                p = n - a - b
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
                if a + 1 + b <= n - 1:
                    ratio = staircase_permanent(n, a + 1, b) / nu
                    require(
                        ratio == tau(n - a) / tau(p),
                        f"n={n}, a={a}, b={b}: staircase ratio identity",
                    )
                require(
                    nu >= staircase_permanent(n, 1, 1),
                    f"n={n}, a={a}, b={b}: staircase minimum is not (1,1)",
                )
        if n <= 10:
            require(
                staircase_permanent(n, 1, 1) < face_lower_bound(n),
                f"n={n}: the finite-core (1,1) floor comparison",
            )


# ---------------------------------------------------------------------------
# Section 4: the deficit coefficient C
# ---------------------------------------------------------------------------


def verify_subset_deficit_constants() -> None:
    """Check the constants behind the subset-deficit lemma for all n >= 8."""
    gamma_8 = gamma(8)
    for n in range(8, 18):
        require(n * gamma(n) <= 8 * gamma_8, f"n={n}: n*gamma_n monotonicity")
    # If q_n=n*gamma_n, then q_{n+1}/q_n=(n/(n+1))^(n-1)<1.
    for n in range(8, 18):
        require(
            Fraction((n + 1) * gamma(n + 1), n * gamma(n))
            == Fraction(n, n + 1) ** (n - 1),
            f"n={n}: n*gamma_n ratio identity",
        )
    require(
        Fraction(8) * gamma_8 / (2 * (1 - gamma_8)) < Fraction(1, 100),
        "Pinsker localization",
    )
    require(gamma_8 / (1 - gamma_8) < Fraction(1, 400), "log localization")
    taylor_factor = Fraction(1987, 2187)
    require(taylor_factor == 1 - Fraction(200, 2187), "Taylor remainder constant")
    require(taylor_factor * Fraction(400, 401) > Fraction(7, 8), "subset coefficient")


# ---------------------------------------------------------------------------
# Section 5: the scaling functional and the one-formula cut table
# ---------------------------------------------------------------------------


def cut_rows(n: int) -> Iterator[tuple[int, int]]:
    """Every Hall cut up to transposition.

    ``(a,b)`` records the number of omitted rows and columns, so that
    ``p = n-a-b >= 1`` is Li's positive right-hand side.  A marginal cut has
    ``b = 0``; its minimum over subsets is always attained by a single
    smallest line, hence ``a = n-1`` is the only marginal row.
    """
    for a in range(1, n):
        for b in range(0, min(a, n - a - 1) + 1):
            if b == 0 and a != n - 1:
                continue
            yield a, b


def permanent_floor(n: int, a: int, b: int) -> Fraction:
    """Lower bound for per(B): the dominated matrix keeps two independent
    zeroes, and a tight proper cut adds Hwang's staircase block."""
    return max(staircase_permanent(n, a, b), face_lower_bound(n))


def deficit_coefficient(n: int, a: int, b: int) -> Fraction:
    """Constant C with delta >= C u^2, u = 1 - lambda."""
    p = n - a - b
    line_weight = a * (n - a) + b * (n - b)
    coefficient = Fraction(7 * n * p * p, 16 * line_weight)
    if b == 0:
        # Support stationarity at the smallest row forces an excessive column.
        coefficient *= 1 + (1 - gamma(n)) ** 2
    return coefficient


def localisation(n: int, a: int, b: int) -> Fraction:
    """Rational upper bound for u, from C u^2 <= delta <= gamma_n."""
    return ceil_sqrt(gamma(n) / deficit_coefficient(n, a, b))


def quadratic_remainder(n: int, bound: Fraction) -> Fraction:
    """Largest beta with (1-u)^n >= 1 - n u + beta u^2 on [0, bound].

    phi(u) = ((1-u)^n - 1 + n u)/u^2 = n(n-1) int_0^1 (1-t)(1-ut)^{n-2} dt
    is decreasing, so the extremal constant is phi(bound).
    """
    return ((1 - bound) ** n - 1 + n * bound) / (bound * bound)


def quadratic_remainder_polynomial(n: int) -> Poly:
    """phi as an exact polynomial of degree n-2."""
    quotient, remainder = poly_divmod(
        poly_add(poly_pow(linear(1, -1), n), linear(-1, n)),
        poly_pow(monomial(1), 2),
    )
    require(remainder == (Fraction(0),), f"n={n}: phi is not a polynomial")
    return quotient


def scaling_margin(n: int, a: int, b: int) -> Fraction:
    """Minimum of the scaling functional with the quadratic deficit bound."""
    floor_value = permanent_floor(n, a, b)
    coefficient = deficit_coefficient(n, a, b)
    beta = quadratic_remainder(n, localisation(n, a, b))
    effective = coefficient + beta * floor_value
    return (
        floor_value
        - gamma(n)
        - Fraction(n * n) * floor_value * floor_value / (4 * effective)
    )


def bernoulli_margin(
    n: int, a: int, b: int, floor_value: Fraction | None = None
) -> Fraction:
    """Reusable margin from only (1-u)^n >= 1-nu and delta >= C*u^2."""
    if floor_value is None:
        floor_value = staircase_permanent(n, a, b) if b else kappa(n)
    coefficient = deficit_coefficient(n, a, b)
    return (
        floor_value
        - gamma(n)
        - Fraction(n * n) * floor_value * floor_value / (4 * coefficient)
    )


def verify_quadratic_remainder_family() -> None:
    """Certify the decrease of phi on every localisation interval in use."""
    for n in range(6, 11):
        phi = quadratic_remainder_polynomial(n)
        require(
            poly_eval(phi, Fraction(0)) == Fraction(comb(n, 2)),
            f"n={n}: phi(0) is not binomial(n,2)",
        )
        for a, b in cut_rows(n):
            if n < 8:
                continue
            bound = localisation(n, a, b)
            require(0 < bound < 1, f"n={n}, ({a},{b}): empty localisation")
            require(
                poly_eval(phi, bound) == quadratic_remainder(n, bound),
                f"n={n}, ({a},{b}): phi identity",
            )
            derivative = power_to_bernstein(
                poly_derivative(phi), Fraction(0), bound
            )
            require(
                max(derivative) < 0, f"n={n}, ({a},{b}): phi is not decreasing"
            )


def verify_cut_table() -> tuple[int, dict[int, tuple[Fraction, int, int]]]:
    """The sharp low-dimensional formula over all cuts for 8 <= n <= 10."""
    # Bracketing pins: each worst margin lies strictly inside its interval.
    expected_worst = {
        8: ((7, 0), Fraction(-48, 10**6), Fraction(-47, 10**6)),
        9: ((8, 0), Fraction(-51, 10**7), Fraction(-50, 10**7)),
        10: ((9, 0), Fraction(59, 10**8), Fraction(60, 10**8)),
    }
    residual = {(8, 7, 0), (9, 8, 0)}
    row_count = 0
    worst: dict[int, tuple[Fraction, int, int]] = {}
    for n in range(8, 11):
        for a, b in cut_rows(n):
            row_count += 1
            margin = scaling_margin(n, a, b)
            if (n, a, b) in residual:
                require(margin < 0, f"n={n}, ({a},{b}): residual row unexpectedly closed")
            else:
                require(margin > 0, f"n={n}, ({a},{b}): scaling margin")
            if n not in worst or margin < worst[n][0]:
                worst[n] = (margin, a, b)
        pair, low, high = expected_worst[n]
        margin, a, b = worst[n]
        require((a, b) == pair, f"n={n}: worst row moved to {(a, b)}")
        require(low < margin < high, f"n={n}: worst margin left its bracket")

    # The two open rows are exactly the marginal cuts of dimensions 8 and 9.
    for n, a, b in residual:
        require((a, b) == (n - 1, 0), f"n={n}: residual row is not marginal")
    return row_count, worst


def high_proper_envelope(n: int) -> Fraction:
    """Maximum of nu*S/p^2 over proper cuts, in balanced closed form."""
    if n % 2 == 0:
        k = n // 2
        return (2 * k * k - 1) * gamma(k) * gamma(k + 1)
    k = (n - 1) // 2
    return 2 * k * (k + 1) * gamma(k + 1) ** 2


def verify_high_dimension_bernoulli() -> dict[str, Fraction]:
    """Certify the finite pins in the analytic proof covering every n >= 11."""
    results: dict[str, Fraction] = {}

    def tau(k: int) -> Fraction:
        return Fraction(k, k - 1) ** (k - 1)

    for n in range(3, 26):
        require(
            kappa(n) / gamma(n) == tau(n) / tau(n - 1),
            f"n={n}: one-zero ratio identity",
        )

    # The marginal cut at n=11 is the sole endpoint calculation.
    marginal_11 = bernoulli_margin(11, 10, 0, kappa(11))
    require(marginal_11 > 0, "n=11: marginal Bernoulli margin")
    require(
        Fraction(59, 10**9) < marginal_11 < Fraction(60, 10**9),
        "n=11: marginal endpoint left its bracket",
    )
    results["marginal_n11"] = marginal_11

    # For n>=12, r=kappa_n/gamma_n obeys r^2<=121/120.  The remaining
    # comparison decreases with n, so its n=12 endpoint is decisive.
    require(Fraction(23, 12) > Fraction(12, 11) ** 3, "marginal monotonicity pin")
    marginal_left = Fraction(5 * 121, 120) * 12 * 11**3 * gamma(12)
    marginal_right = 7 * (1 - gamma(12))
    require(
        marginal_left == Fraction(310023175, 71663616),
        "n=12: marginal left endpoint identity",
    )
    require(
        marginal_right == Fraction(250809181, 35831808),
        "n=12: marginal right endpoint identity",
    )
    require(marginal_left < marginal_right, "n=12: marginal endpoint inequality")
    results["marginal_n12_gap"] = marginal_right - marginal_left
    for n in range(12, 26):
        require(
            bernoulli_margin(n, n - 1, 0, kappa(n)) > 0,
            f"n={n}: marginal analytic-range diagnostic",
        )

    # In the short bridge 11<=n<=16, exact forward differences show that the
    # proper-cut margin increases with either cut coordinate.  Thus only the
    # six (1,1) endpoint margins remain.  From n=17 onward an analytic balanced
    # envelope applies.
    proper_minimum: Fraction | None = None
    for n in range(11, 17):
        endpoint = bernoulli_margin(
            n, 1, 1, staircase_permanent(n, 1, 1)
        )
        require(endpoint > 0, f"n={n}: high-range proper endpoint margin")
        for a, b in cut_rows(n):
            if b == 0:
                continue
            margin = bernoulli_margin(n, a, b, staircase_permanent(n, a, b))
            if a + b + 1 <= n - 1:
                next_a = bernoulli_margin(
                    n, a + 1, b, staircase_permanent(n, a + 1, b)
                )
                require(
                    next_a > margin,
                    f"n={n}, ({a},{b}): proper a-monotonicity",
                )
            if b < a and a + b + 1 <= n - 1:
                next_b = bernoulli_margin(
                    n, a, b + 1, staircase_permanent(n, a, b + 1)
                )
                require(
                    next_b > margin,
                    f"n={n}, ({a},{b}): proper b-monotonicity",
                )
        if proper_minimum is None or endpoint < proper_minimum:
            proper_minimum = endpoint
    require(proper_minimum is not None, "empty high-range bridge")
    results["proper_n11_n16"] = proper_minimum

    # For n>=17, H_n=max nu*S/p^2 and H_n<7/(8n^3).  Both parity ratios
    # are <3/5; multiplying by ((n+1)/n)^3 preserves strict decrease.
    h_17 = high_proper_envelope(17)
    envelope_gap = Fraction(7, 8 * 17**3) - h_17
    require(envelope_gap > 0, "n=17: balanced proper-cut envelope")
    require(10 * 2**2 - 21 * 2 + 10 > 0, "proper logarithmic gap pin")
    require(6**2 - 5 * 6 - 3 > 0, "even-to-odd envelope ratio pin")
    require(2 * 5**2 - 8 * 5 - 5 > 0, "odd-to-even envelope ratio pin")
    require(
        Fraction(3, 5) * Fraction(18, 17) ** 3 < 1,
        "n^3*H_n monotonicity pin",
    )
    previous_scaled: Fraction | None = None
    for n in range(17, 25):
        actual = max(
            staircase_permanent(n, a, b)
            * (a * (n - a) + b * (n - b))
            / (n - a - b) ** 2
            for a, b in cut_rows(n)
            if b
        )
        envelope = high_proper_envelope(n)
        require(actual == envelope, f"n={n}: balanced envelope diagnostic")
        scaled = n**3 * envelope
        if previous_scaled is not None:
            require(scaled < previous_scaled, f"n={n}: scaled envelope diagnostic")
        previous_scaled = scaled
    results["proper_n17_envelope_gap"] = envelope_gap
    return results


def verify_sharp_constant_is_needed() -> tuple[int, int]:
    """The Bernoulli-style constant binomial(n,2)(1-ubar)^(n-2) is too weak.

    It leaves the three dimension-eight rows with p=1 open, which is exactly
    the set that needed a separate binomial certificate before the sharp
    Taylor constant phi(ubar) was used.
    """
    opened: set[tuple[int, int, int]] = set()
    for n in range(8, 11):
        for a, b in cut_rows(n):
            floor_value = permanent_floor(n, a, b)
            coefficient = deficit_coefficient(n, a, b)
            beta = Fraction(comb(n, 2)) * (1 - localisation(n, a, b)) ** (n - 2)
            margin = (
                floor_value
                - gamma(n)
                - Fraction(n * n)
                * floor_value
                * floor_value
                / (4 * (coefficient + beta * floor_value))
            )
            if margin <= 0:
                opened.add((n, a, b))
    extra = opened - {(8, 7, 0), (9, 8, 0)}
    require(
        extra == {(8, 6, 1), (8, 5, 2), (8, 4, 3)},
        f"crude Bernoulli constant opens an unexpected set: {sorted(extra)}",
    )
    for _, a, b in extra:
        require(8 - a - b == 1, f"n=8, ({a},{b}): expected a p=1 row")
    return len(opened), len(extra)


def verify_residual_shortfall() -> dict[int, Fraction]:
    """How much more deficit the two open rows would need."""
    shortfall: dict[int, Fraction] = {}
    brackets = {8: (Fraction(218, 100), Fraction(220, 100)),
                9: (Fraction(140, 100), Fraction(141, 100))}
    for n in (8, 9):
        a, b = n - 1, 0
        floor_value = permanent_floor(n, a, b)
        coefficient = deficit_coefficient(n, a, b)
        beta = quadratic_remainder(n, localisation(n, a, b))
        needed = (
            Fraction(n * n) * floor_value * floor_value / (4 * (floor_value - gamma(n)))
            - beta * floor_value
        )
        factor = needed / coefficient
        low, high = brackets[n]
        require(low < factor < high, f"n={n}: residual shortfall left its bracket")
        shortfall[n] = factor
    return shortfall


def verify_proper_cut_headroom() -> dict[int, Fraction]:
    """Record the finite core's worst proper cut, always of type (1,1)."""
    headroom: dict[int, Fraction] = {}
    for n in range(8, 11):
        worst: tuple[Fraction, int, int] | None = None
        for a, b in cut_rows(n):
            if b == 0:
                continue
            margin = scaling_margin(n, a, b)
            if worst is None or margin < worst[0]:
                worst = (margin, a, b)
        require(worst is not None, f"n={n}: no proper cut")
        require(worst[1:] == (1, 1), f"n={n}: worst proper cut moved to {worst[1:]}")
        require(worst[0] > 0, f"n={n}: worst proper cut margin")
        headroom[n] = worst[0]
    return headroom


# ---------------------------------------------------------------------------
# Section 6: the two residual marginal rows, n = 8 and n = 9
# ---------------------------------------------------------------------------


def support_base_polynomials(n: int) -> tuple[Poly, Poly, Poly, Poly, Poly]:
    gamma_n = gamma(n)
    e_value = linear(1, -(2 - gamma_n))
    h_numerator = poly_scale(monomial(1), 1 - gamma_n)
    t_value = poly_sub(e_value, poly_scale(h_numerator, Fraction(1, n - 1)))
    e_power = poly_pow(e_value, n - 1)
    q_numerator = poly_sub(poly_scale(e_power, 2 - gamma_n), poly_pow(t_value, n - 1))
    return e_value, h_numerator, t_value, e_power, q_numerator


def exact_deficit_functional(n: int, lower_bound: Fraction) -> tuple[Poly, Poly]:
    """The scaling functional with the exact arithmetic-geometric deficit.

    Numerator of  L (1-u)^n - gamma_n + 2 - f_n(u) - g_n(h(u)).
    """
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
    deficit = poly_sub(
        poly_scale(common, 2), poly_add(poly_mul(row_bound, common), column_numerator)
    )
    deficit_minus_gamma = poly_sub(deficit, poly_scale(common, gamma_n))
    functional = poly_add(
        deficit_minus_gamma,
        poly_scale(poly_mul(poly_pow(one_minus_a, n), common), lower_bound),
    )
    return functional, deficit_minus_gamma


def support_cap_functional(
    n: int, zero_count: int, case_bound: Fraction
) -> Poly:
    """The scaling functional with the support-cap deficit, cleared of
    positive denominators."""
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


def verify_residual_marginals() -> dict[str, Fraction]:
    """Close the two open rows with the sharper deficit bounds."""
    minima: dict[str, Fraction] = {}
    for n, split, right in (
        (8, Fraction(1, 400), Fraction(1, 20)),
        (9, Fraction(1, 500), Fraction(3, 100)),
    ):
        lower = face_lower_bound(n)
        near_zero, deficit_minus_gamma = exact_deficit_functional(n, lower)
        require(
            poly_eval(near_zero, 0) > 0 and poly_eval(near_zero, split) > 0,
            f"n={n}: near-zero endpoints",
        )
        require(sturm_root_count(near_zero, 0, split) == 0, f"n={n}: near-zero roots")
        require(
            poly_eval(deficit_minus_gamma, right) > 0,
            f"n={n}: feasible marginal localization",
        )
        e_value, _, _, e_power, q_numerator = support_base_polynomials(n)
        require(poly_eval(e_value, right) > 0, f"n={n}: support denominator")
        require(poly_eval(poly_sub(q_numerator, e_power), split) > 0, f"n={n}: q>1")

        zero_counts = range(1, 7) if n == 8 else (7,)
        for zero_count in zero_counts:
            if n == 8:
                staircase_bound = (
                    gamma(n - zero_count)
                    * gamma(n - 1)
                    / gamma(n - zero_count - 1)
                )
                case_bound = max(lower, staircase_bound)
            else:
                # For n=9 the support maximization is monotone in its size;
                # the sparsest column z=7 is therefore the only endpoint case.
                case_bound = lower
            gap = support_cap_functional(n, zero_count, case_bound)
            minimum = min(power_to_bernstein(gap, split, right))
            require(minimum > 0, f"n={n}, z={zero_count}: support gap")
            minima[f"n{n}z{zero_count}"] = minimum
    return minima


# ---------------------------------------------------------------------------
# Section 7: dimension six, Hall type (1,1,4)
# ---------------------------------------------------------------------------


def verify_n6_type_114() -> Fraction:
    """The exact deficit closes all 25 Hall cases of type (a,b,p)=(1,1,4)."""
    d_half_q = poly_sub(
        (Fraction(1),),
        poly_mul(linear(1, Fraction(1, 2)), poly_pow(linear(1, Fraction(-1, 10)), 5)),
    )
    functional = poly_add(
        poly_sub(
            poly_scale(poly_pow(linear(1, Fraction(-1, 4)), 6), face_lower_bound(6)),
            (gamma(6),),
        ),
        poly_scale(d_half_q, 2),
    )
    denominator = 1_012_500_000
    integral_coefficients = tuple(value * denominator for value in functional)
    expected = (
        521_432,
        -24_219_648,
        318_887_280,
        -86_045_760,
        10_058_580,
        -580_608,
        14_067,
    )
    require(integral_coefficients == expected, "n=6 functional identity")
    require(poly_eval(functional, 0) > 0, "n=6 functional at zero")
    right = Fraction(11, 25)
    require(poly_eval(functional, right) > 0, "n=6 functional at localization endpoint")
    require(sturm_root_count(functional, 0, right) == 0, "n=6 functional roots")

    # d''(e)=6(e-5)^3(e-1)/625 is positive throughout the used range e<1.
    deficit = poly_sub(
        (Fraction(1),), poly_mul(linear(1, 1), poly_pow(linear(1, Fraction(-1, 5)), 5))
    )
    expected_second = poly_scale(
        poly_mul(poly_pow(linear(-5, 1), 3), linear(-1, 1)), Fraction(6, 625)
    )
    require(
        poly_derivative(poly_derivative(deficit)) == expected_second,
        "n=6 deficit convexity identity",
    )
    require(
        poly_eval(expected_second, Fraction(11, 50)) > 0, "n=6 deficit convexity range"
    )

    # The quadratic tier is genuinely weaker here: it misses this row.
    require(scaling_margin(6, 1, 1) < 0, "n=6 quadratic tier unexpectedly sufficient")
    return min(poly_eval(functional, 0), poly_eval(functional, right))


def main() -> None:
    smallest_face_gap = verify_face_family()
    verify_staircase_structure()
    verify_subset_deficit_constants()
    verify_quadratic_remainder_family()
    row_count, worst = verify_cut_table()
    high = verify_high_dimension_bernoulli()
    crude_open, crude_extra = verify_sharp_constant_is_needed()
    shortfall = verify_residual_shortfall()
    headroom = verify_proper_cut_headroom()
    residual_minima = verify_residual_marginals()
    n6_margin = verify_n6_type_114()

    closed = sum(1 for margin, _, _ in worst.values() if margin > 0)
    print("common two-zero face family: n=6..10 certified")
    print(f"smallest L_n-gamma_n: {decimal_string(smallest_face_gap)}")
    print("staircase floor: permutation identity and (1,1) minimum certified")
    print("common subset-deficit lemma: n>=8 constants certified")
    print("quadratic remainder: phi decreasing on every localisation interval")
    print(f"sharp low-dimensional formula over {row_count} Hall cuts, n=8..10")
    print(f"  rows closed: {row_count - 2}; rows left open: 2 (n=8 and n=9 marginal)")
    print(f"  dimensions whose worst row is closed outright: {closed} of {len(worst)}")
    print(f"smallest closed margin: {decimal_string(min(m for m, _, _ in worst.values() if m > 0))}")
    print(f"smallest proper-cut margin: {decimal_string(min(headroom.values()))}")
    print("Bernoulli exclusion theorem: every Hall cut for n>=11 certified")
    print(f"  n=11 marginal endpoint: {decimal_string(high['marginal_n11'])}")
    print(
        "  n=17 proper envelope gap: "
        f"{decimal_string(high['proper_n17_envelope_gap'])}"
    )
    print(
        f"crude Bernoulli constant would leave {crude_open} rows open "
        f"({crude_extra} of them the old n=8 p=1 certificates)"
    )
    print(
        "residual deficit shortfall: "
        + ", ".join(
            f"n={n} factor {decimal_string(value, 3)}" for n, value in shortfall.items()
        )
    )
    print("residual marginal rows: n=8,9 closed by the sharper deficit bounds")
    print(
        "smallest support Bernstein coefficient: "
        f"{decimal_string(min(residual_minima.values()))}"
    )
    print(f"n=6 Hall type (1,1,4) exact-deficit margin: {decimal_string(n6_margin)}")
    print("UNIFIED REDUCTIONS CERTIFIED")


if __name__ == "__main__":
    main()
