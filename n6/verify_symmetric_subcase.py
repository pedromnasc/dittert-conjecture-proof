#!/usr/bin/env python3
"""Exact verifier for the fully face-symmetric n=6 two-zero slice.

The proof uses exact rational Bernstein coefficients, a resultant, Sturm root
counts, and rational interval arithmetic. It closes this two-parameter
subcase only; it is not a verifier for the full n=6 conjecture.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass
from math import comb

import sympy as sp


h, q, t = sp.symbols("h q t")
TARGET = sp.Rational(643, 324)
LOWER_PERMANENT = sp.Rational(2, 125)

s = h - 4 * q
g = (3 - h - 4 * q) / 8
ell = (3 - h) / 2
permanent = sp.expand(
    24 * g**2 * (s**2 * g**2 + 8 * s * q**2 * g + 12 * q**4)
)
phi = sp.expand(2 * h**2 * ell**4 - permanent)


class VerificationError(RuntimeError):
    """Raised when an exact proof check fails."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise VerificationError(message)


@dataclass(frozen=True)
class Interval:
    lo: sp.Rational
    hi: sp.Rational

    def __post_init__(self) -> None:
        if self.lo > self.hi:
            raise VerificationError("reversed interval")

    def __neg__(self) -> "Interval":
        return Interval(-self.hi, -self.lo)

    def __add__(self, other: "Interval") -> "Interval":
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __mul__(self, other: "Interval") -> "Interval":
        values = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        return Interval(min(values), max(values))

    def reciprocal(self) -> "Interval":
        if self.lo <= 0 <= self.hi:
            raise VerificationError("interval reciprocal contains zero")
        values = (1 / self.lo, 1 / self.hi)
        return Interval(min(values), max(values))

    def __truediv__(self, other: "Interval") -> "Interval":
        return self * other.reciprocal()


def rational(value: sp.Expr) -> sp.Rational:
    value = sp.cancel(value)
    if not value.is_Rational:
        raise VerificationError(f"expected a rational number, got {value!r}")
    return sp.Rational(value)


def polynomial_interval(
    expression: sp.Expr, variable: sp.Symbol, interval: Interval
) -> Interval:
    polynomial = sp.Poly(sp.expand(expression), variable, domain=sp.QQ)
    result = Interval(sp.Rational(0), sp.Rational(0))
    for coefficient in polynomial.all_coeffs():
        value = rational(coefficient)
        result = result * interval + Interval(value, value)
    return result


def bernstein_coefficients(
    expression: sp.Expr,
    variable: sp.Symbol,
    left: sp.Rational,
    right: sp.Rational,
) -> tuple[sp.Rational, ...]:
    """Return exact Bernstein coefficients on [left,right]."""
    transformed = sp.Poly(
        sp.expand(expression.subs(variable, left + (right - left) * t)),
        t,
        domain=sp.QQ,
    )
    degree = transformed.degree()
    power = [rational(transformed.nth(k)) for k in range(degree + 1)]
    return tuple(
        rational(
            sum(
                power[k] * sp.Rational(comb(i, k), comb(degree, k))
                for k in range(i + 1)
            )
        )
        for i in range(degree + 1)
    )


def certify_positive_bernstein(
    expression: sp.Expr,
    variable: sp.Symbol,
    left: sp.Rational,
    right: sp.Rational,
    *,
    max_depth: int = 20,
) -> tuple[int, sp.Rational]:
    """Prove strict positivity by exact adaptive Bernstein subdivision."""
    stack: list[tuple[sp.Rational, sp.Rational, int]] = [(left, right, 0)]
    leaves = 0
    smallest: sp.Rational | None = None
    while stack:
        a, b, depth = stack.pop()
        coefficients = bernstein_coefficients(expression, variable, a, b)
        local_minimum = min(coefficients)
        if local_minimum > 0:
            leaves += 1
            smallest = (
                local_minimum if smallest is None else min(smallest, local_minimum)
            )
            continue
        if depth >= max_depth:
            raise VerificationError(
                f"Bernstein proof did not close on [{a},{b}]; min={local_minimum}"
            )
        midpoint = (a + b) / 2
        stack.append((midpoint, b, depth + 1))
        stack.append((a, midpoint, depth + 1))
    require(smallest is not None and smallest > 0, "empty Bernstein proof")
    return leaves, smallest


def refine_unique_root(
    polynomial: sp.Poly,
    left: sp.Rational,
    right: sp.Rational,
    *,
    steps: int = 90,
) -> Interval:
    require(
        polynomial.count_roots(left, right) == 1,
        f"interval [{left},{right}] does not contain one root",
    )
    a, b = left, right
    for _ in range(steps):
        midpoint = (a + b) / 2
        value = polynomial.eval(midpoint)
        if value == 0:
            return Interval(midpoint, midpoint)
        if polynomial.count_roots(a, midpoint) == 1:
            b = midpoint
        else:
            require(
                polynomial.count_roots(midpoint, b) == 1,
                "root bisection lost the unique root",
            )
            a = midpoint
    return Interval(a, b)


def float_interval(interval: Interval) -> str:
    return f"[{float(interval.lo):.15g}, {float(interval.hi):.15g}]"


def verify_permanent_formula() -> None:
    """Check both the seven-parameter and specialized permanent formulae."""
    a, b, c, d, e, f, gg = sp.symbols("a b c d e f gg")
    matrix = (
        (0, a, b, b, b, b),
        (c, 0, d, d, d, d),
        (e, f, gg, gg, gg, gg),
        (e, f, gg, gg, gg, gg),
        (e, f, gg, gg, gg, gg),
        (e, f, gg, gg, gg, gg),
    )
    direct = sp.expand(
        sum(
            sp.prod(matrix[row][permutation[row]] for row in range(6))
            for permutation in itertools.permutations(range(6))
        )
    )
    seven_parameter = 24 * gg**2 * (
        a * c * gg**2
        + 4 * a * d * e * gg
        + 4 * b * c * f * gg
        + 12 * b * d * e * f
    )
    require(
        sp.expand(direct - seven_parameter) == 0,
        "seven-parameter permanent formula failed",
    )
    specialized = seven_parameter.subs(
        {a: s, c: s, b: q, d: q, e: q, f: q, gg: g}
    )
    require(
        sp.expand(specialized - permanent) == 0,
        "symmetric permanent specialization failed",
    )


def main() -> None:
    verify_permanent_formula()

    expected_edges = (
        sp.Rational(61, 512) * h**2 * (h - 3) ** 4,
        h**2
        * (2 * h**2 - 39 * h + 72)
        * (14 * h**2 - 57 * h + 72)
        / 512,
        sp.Rational(1, 8) * h**2 * (h - 3) ** 4,
    )
    edge_values = (
        sp.expand(phi.subs(q, 0)),
        sp.expand(phi.subs(q, h / 4)),
        sp.expand(phi.subs(q, (3 - h) / 4)),
    )
    require(
        all(sp.expand(actual - expected) == 0 for actual, expected in zip(edge_values, expected_edges)),
        "boundary formula mismatch",
    )

    boundary_cases = (
        ("q=0", sp.expand(TARGET - edge_values[0]), sp.Rational(0), sp.Rational(3)),
        (
            "s=0 (q=h/4)",
            sp.expand(TARGET - edge_values[1]),
            sp.Rational(0),
            sp.Rational(3, 2),
        ),
        (
            "g=0 (q=(3-h)/4)",
            sp.expand(TARGET - edge_values[2]),
            sp.Rational(3, 2),
            sp.Rational(3),
        ),
    )
    print("Exact boundary certificates")
    for name, gap, left, right in boundary_cases:
        leaves, smallest = certify_positive_bernstein(gap, h, left, right)
        print(
            f"  {name}: interval=[{left},{right}], leaves={leaves}, "
            f"smallest-Bernstein={smallest}"
        )

    ds_gap = sp.expand(permanent.subs(h, 1) - LOWER_PERMANENT)
    leaves, smallest = certify_positive_bernstein(
        ds_gap, q, sp.Rational(0), sp.Rational(1, 4)
    )
    require(
        LOWER_PERMANENT > sp.Rational(5, 324),
        "the doubly stochastic permanent bound is too weak",
    )
    print(
        "Doubly stochastic line h=1: "
        f"permanent>2/125, leaves={leaves}, smallest-Bernstein={smallest}"
    )

    dq_numerator = sp.Poly(
        sp.together(sp.diff(phi, q)).as_numer_denom()[0], h, q, domain=sp.QQ
    ).as_expr()
    boundary_factor = h + 4 * q - 3
    quotient, remainder = sp.div(dq_numerator, boundary_factor, q)
    require(
        sp.expand(remainder) == 0,
        "dPhi/dq did not contain the expected g=0 factor",
    )
    q_equation = sp.expand(quotient)
    h_equation = sp.Poly(
        sp.together(sp.diff(phi, h)).as_numer_denom()[0], h, q, domain=sp.QQ
    ).as_expr()

    t10 = sp.Poly(
        1002514678489 * h**10
        - 19035055144536 * h**9
        + 153186541337628 * h**8
        - 675291993976008 * h**7
        + 1753374752927190 * h**6
        - 2662742430802440 * h**5
        + 2162169334038780 * h**4
        - 700279172502264 * h**3
        - 12860556478119 * h**2
        - 8894196576 * h
        + 459165024,
        h,
        domain=sp.QQ,
    )

    resultant = sp.factor(sp.resultant(h_equation, q_equation, q))
    expected_nonconstant = h * (h - 3) ** 6 * (h - 1) ** 3 * t10.as_expr()
    ratio = sp.cancel(resultant / expected_nonconstant)
    require(
        bool(ratio.is_Rational and ratio != 0),
        f"unexpected resultant factorization: {resultant}",
    )
    print(f"Interior resultant factorization constant={ratio}")

    brackets = (
        (sp.Rational(1, 200), sp.Rational(51, 10000)),
        (sp.Rational(1007, 1000), sp.Rational(126, 125)),
        (sp.Rational(1399, 500), sp.Rational(2799, 1000)),
    )
    require(t10.count_roots(0, 3) == 3, "T10 root count on (0,3) failed")
    for left, right in brackets:
        require(
            t10.count_roots(left, right) == 1,
            f"bad T10 root bracket [{left},{right}]",
        )

    linear_candidates = [
        sp.Poly(item, q, domain=sp.QQ[h])
        for item in sp.subresultants(h_equation, q_equation, q)
        if sp.degree(item, q) == 1
    ]
    require(bool(linear_candidates), "no linear subresultant found")
    linear = linear_candidates[-1]
    coefficient_q = sp.expand(linear.coeff_monomial(q))
    coefficient_0 = sp.expand(linear.coeff_monomial(1))

    print("Exact exclusion of the three nontrivial resultant roots")
    for index, (left, right) in enumerate(brackets, start=1):
        root_interval = refine_unique_root(t10, left, right)
        a_interval = polynomial_interval(coefficient_q, h, root_interval)
        b_interval = polynomial_interval(coefficient_0, h, root_interval)
        require(
            not (a_interval.lo <= 0 <= a_interval.hi),
            "linear subresultant coefficient could vanish",
        )
        q_interval = (-b_interval) / a_interval
        if root_interval.hi < sp.Rational(3, 2):
            feasible_cap = root_interval.hi / 4
            cap_name = "h/4"
        elif root_interval.lo > sp.Rational(3, 2):
            feasible_cap = (3 - root_interval.lo) / 4
            cap_name = "(3-h)/4"
        else:
            raise VerificationError("root interval straddles h=3/2")
        require(
            q_interval.lo > feasible_cap,
            f"root {index} not excluded: q={q_interval}, cap={feasible_cap}",
        )
        print(
            f"  root {index}: h in {float_interval(root_interval)}, "
            f"q in {float_interval(q_interval)}, q>{cap_name} "
            "(exact lower/cap comparison certified)"
        )

    print("SYMMETRIC TWO-ZERO SUBCASE CERTIFIED")


if __name__ == "__main__":
    main()
