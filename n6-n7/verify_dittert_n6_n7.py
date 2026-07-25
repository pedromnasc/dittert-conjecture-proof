#!/usr/bin/env python3
"""Exact reconstruction of Lu's finite certificates for Dittert n=6 and n=7.

This is a new implementation written for the pedromnasc reconstruction
package.  It follows the formulas in Hongyuan Lu's revision-2 manuscript at
commit 56397b70299278b338a286b90361180833dbf983.  See ATTRIBUTION.md.

Only Python's standard library is used.  Polynomial coefficients,
power-to-Bernstein conversion, de Casteljau subdivision, scalar comparisons,
and all pass/fail decisions use fractions.Fraction.  Validation deliberately
uses explicit exceptions rather than ``assert`` so that ``python -O`` cannot
remove a proof check.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod
from typing import Any, Iterator, Mapping, Sequence


CERTIFICATE_VERSION = "pedromnasc-reconstruction-1"
UPSTREAM_COMMIT = "56397b70299278b338a286b90361180833dbf983"


class VerificationError(RuntimeError):
    """Raised when an exact proof obligation fails."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise VerificationError(message)


Monomial = tuple[int, ...]


class Polynomial:
    """Small immutable-by-convention sparse polynomial over the rationals."""

    __slots__ = ("nvars", "terms")

    def __init__(
        self,
        nvars: int,
        terms: Mapping[Monomial, F | int] | None = None,
    ) -> None:
        require(nvars >= 1, f"invalid variable count: {nvars}")
        cleaned: dict[Monomial, F] = {}
        if terms:
            for monomial, coefficient in terms.items():
                require(
                    len(monomial) == nvars and all(power >= 0 for power in monomial),
                    f"invalid monomial {monomial} for {nvars} variables",
                )
                rational = F(coefficient)
                if rational:
                    cleaned[tuple(monomial)] = rational
        self.nvars = nvars
        self.terms = cleaned

    @classmethod
    def constant(cls, nvars: int, value: F | int) -> "Polynomial":
        rational = F(value)
        if not rational:
            return cls(nvars)
        return cls(nvars, {(0,) * nvars: rational})

    @classmethod
    def variable(cls, nvars: int, axis: int) -> "Polynomial":
        require(0 <= axis < nvars, f"invalid variable axis {axis}/{nvars}")
        monomial = [0] * nvars
        monomial[axis] = 1
        return cls(nvars, {tuple(monomial): F(1)})

    def _same_ring(self, other: "Polynomial") -> None:
        require(self.nvars == other.nvars, "polynomial variable-count mismatch")

    def __add__(self, other: "Polynomial") -> "Polynomial":
        self._same_ring(other)
        result = dict(self.terms)
        for monomial, coefficient in other.terms.items():
            updated = result.get(monomial, F(0)) + coefficient
            if updated:
                result[monomial] = updated
            else:
                result.pop(monomial, None)
        return Polynomial(self.nvars, result)

    def __neg__(self) -> "Polynomial":
        return Polynomial(self.nvars, {monomial: -coefficient for monomial, coefficient in self.terms.items()})

    def __sub__(self, other: "Polynomial") -> "Polynomial":
        return self + (-other)

    def __mul__(self, other: "Polynomial") -> "Polynomial":
        self._same_ring(other)
        if not self.terms or not other.terms:
            return Polynomial(self.nvars)
        result: dict[Monomial, F] = {}
        for left_monomial, left_coefficient in self.terms.items():
            for right_monomial, right_coefficient in other.terms.items():
                monomial = tuple(
                    left_power + right_power
                    for left_power, right_power in zip(left_monomial, right_monomial)
                )
                result[monomial] = result.get(monomial, F(0)) + left_coefficient * right_coefficient
        return Polynomial(self.nvars, result)

    def __pow__(self, exponent: int) -> "Polynomial":
        require(exponent >= 0, f"negative polynomial exponent: {exponent}")
        result = Polynomial.constant(self.nvars, 1)
        base = self
        remaining = exponent
        while remaining:
            if remaining & 1:
                result = result * base
            remaining //= 2
            if remaining:
                base = base * base
        return result

    def scaled(self, scalar: F | int) -> "Polynomial":
        rational = F(scalar)
        if not rational:
            return Polynomial(self.nvars)
        return Polynomial(
            self.nvars,
            {monomial: rational * coefficient for monomial, coefficient in self.terms.items()},
        )

    def degrees(self) -> tuple[int, ...]:
        return tuple(
            max((monomial[axis] for monomial in self.terms), default=0)
            for axis in range(self.nvars)
        )

    def evaluate(self, values: Sequence[F | int]) -> F:
        require(len(values) == self.nvars, "evaluation dimension mismatch")
        rational_values = tuple(F(value) for value in values)
        total = F(0)
        for monomial, coefficient in self.terms.items():
            term = coefficient
            for value, exponent in zip(rational_values, monomial):
                term *= value**exponent
            total += term
        return total


def pconst(nvars: int, value: F | int) -> Polynomial:
    return Polynomial.constant(nvars, value)


def affine(nvars: int, constant: F | int, *coefficients: F | int) -> Polynomial:
    require(len(coefficients) == nvars, "affine coefficient-count mismatch")
    result = pconst(nvars, constant)
    for axis, coefficient in enumerate(coefficients):
        if coefficient:
            result = result + Polynomial.variable(nvars, axis).scaled(coefficient)
    return result


def rescale_from_zero(poly: Polynomial, widths: Sequence[F | int]) -> Polynomial:
    """Return p(width_1*x_1,...,width_m*x_m)."""

    require(len(widths) == poly.nvars, "box-width dimension mismatch")
    rational_widths = tuple(F(width) for width in widths)
    require(all(width > 0 for width in rational_widths), "box widths must be positive")
    return Polynomial(
        poly.nvars,
        {
            monomial: coefficient
            * prod(width**exponent for width, exponent in zip(rational_widths, monomial))
            for monomial, coefficient in poly.terms.items()
        },
    )


def divide_by_variable(poly: Polynomial, axis: int) -> Polynomial:
    require(0 <= axis < poly.nvars, f"invalid division axis: {axis}")
    shifted: dict[Monomial, F] = {}
    for monomial, coefficient in poly.terms.items():
        require(
            monomial[axis] >= 1,
            f"polynomial is not divisible by variable {axis}: term={monomial}",
        )
        target = list(monomial)
        target[axis] -= 1
        shifted[tuple(target)] = coefficient
    require(shifted, "division produced the zero polynomial")
    return Polynomial(poly.nvars, shifted)


@dataclass(frozen=True)
class DenseTensor:
    shape: tuple[int, ...]
    data: tuple[F, ...]

    def __post_init__(self) -> None:
        require(self.shape and all(size >= 1 for size in self.shape), f"invalid tensor shape: {self.shape}")
        require(len(self.data) == prod(self.shape), "tensor data-size mismatch")


def tensor_strides(shape: Sequence[int]) -> tuple[int, ...]:
    return tuple(prod(shape[axis + 1 :]) for axis in range(len(shape)))


def line_bases(shape: Sequence[int], axis: int) -> Iterator[int]:
    strides = tensor_strides(shape)
    other_axes = [candidate for candidate in range(len(shape)) if candidate != axis]
    ranges = [range(shape[candidate]) for candidate in other_axes]
    for indices in product(*ranges):
        yield sum(index * strides[candidate] for candidate, index in zip(other_axes, indices))


def power_to_bernstein(poly: Polynomial) -> DenseTensor:
    """Convert a power-basis polynomial on [0,1]^m to tensor Bernstein form."""

    require(poly.terms, "cannot certify the zero polynomial")
    degrees = poly.degrees()
    shape = tuple(degree + 1 for degree in degrees)
    strides = tensor_strides(shape)
    data = [F(0)] * prod(shape)
    for monomial, coefficient in poly.terms.items():
        offset = sum(power * stride for power, stride in zip(monomial, strides))
        data[offset] = coefficient

    for axis, degree in enumerate(degrees):
        if degree == 0:
            continue
        stride = strides[axis]
        ratios = [
            [F(comb(target, source), comb(degree, source)) for source in range(target + 1)]
            for target in range(degree + 1)
        ]
        for base in line_bases(shape, axis):
            line = [data[base + source * stride] for source in range(degree + 1)]
            converted = [
                sum(
                    (line[source] * ratios[target][source] for source in range(target + 1)),
                    F(0),
                )
                for target in range(degree + 1)
            ]
            for target, coefficient in enumerate(converted):
                data[base + target * stride] = coefficient
    return DenseTensor(shape, tuple(data))


def split_tensor_half(tensor: DenseTensor, axis: int) -> tuple[DenseTensor, DenseTensor]:
    require(0 <= axis < len(tensor.shape), f"invalid split axis: {axis}")
    degree = tensor.shape[axis] - 1
    require(degree >= 1, f"cannot split degree-zero axis {axis}")
    strides = tensor_strides(tensor.shape)
    stride = strides[axis]
    left = [F(0)] * len(tensor.data)
    right = [F(0)] * len(tensor.data)
    for base in line_bases(tensor.shape, axis):
        temporary = [tensor.data[base + index * stride] for index in range(degree + 1)]
        left[base] = temporary[0]
        right[base + degree * stride] = temporary[-1]
        for level in range(1, degree + 1):
            temporary = [
                (temporary[index] + temporary[index + 1]) / 2
                for index in range(len(temporary) - 1)
            ]
            left[base + level * stride] = temporary[0]
            right[base + (degree - level) * stride] = temporary[-1]
    return DenseTensor(tensor.shape, tuple(left)), DenseTensor(tensor.shape, tuple(right))


def choose_split_axis(tensor: DenseTensor) -> int:
    strides = tensor_strides(tensor.shape)
    best_axis: int | None = None
    best_score = F(-1)
    for axis, size in enumerate(tensor.shape):
        if size <= 1:
            continue
        stride = strides[axis]
        score = F(0)
        for base in line_bases(tensor.shape, axis):
            for index in range(size - 1):
                difference = abs(
                    tensor.data[base + (index + 1) * stride]
                    - tensor.data[base + index * stride]
                )
                if difference > score:
                    score = difference
        if score > best_score:
            best_score = score
            best_axis = axis
    require(best_axis is not None, "no positive-degree axis available for subdivision")
    return best_axis


@dataclass(frozen=True)
class CertificateStats:
    nodes: int
    leaves: int
    depth: int
    minimum: F

    def json(self) -> dict[str, Any]:
        return {
            "nodes": self.nodes,
            "leaves": self.leaves,
            "depth": self.depth,
            "minimum": str(self.minimum),
        }


def certify_positive(tensor: DenseTensor, *, context: str, depth_limit: int = 40) -> CertificateStats:
    stack = [(tensor, 0, "root")]
    nodes = leaves = maximum_depth = 0
    minimum: F | None = None
    while stack:
        current, depth, path = stack.pop()
        nodes += 1
        maximum_depth = max(maximum_depth, depth)
        lower = min(current.data)
        upper = max(current.data)
        if lower > 0:
            leaves += 1
            minimum = lower if minimum is None else min(minimum, lower)
            continue
        require(
            upper > 0,
            f"{context}: nonpositive Bernstein box at {path}: min={lower}, max={upper}",
        )
        require(
            depth < depth_limit,
            f"{context}: depth limit {depth_limit} reached at {path}: min={lower}, max={upper}",
        )
        axis = choose_split_axis(current)
        left, right = split_tensor_half(current, axis)
        stack.append((right, depth + 1, f"{path}/x{axis}R"))
        stack.append((left, depth + 1, f"{path}/x{axis}L"))
    require(minimum is not None, f"{context}: no terminal box was certified")
    return CertificateStats(nodes, leaves, maximum_depth, minimum)


def v(number: int) -> F:
    require(number >= 0, f"invalid v-index: {number}")
    return F(1) if number == 0 else F(factorial(number), number**number)


def gurvits_factor(number: int) -> F:
    require(number >= 1, f"invalid Gurvits-factor index: {number}")
    return F(1) if number == 1 else F((number - 1) ** (number - 1), number ** (number - 1))


def gamma(number: int) -> F:
    require(number >= 1, f"invalid dimension: {number}")
    return F(factorial(number), number**number)


def kappa(number: int) -> F:
    require(number >= 3, f"invalid kappa dimension: {number}")
    return v(number - 1) * gurvits_factor(number - 1)


def sharp_block(number: int, a: int, b: int) -> F:
    p = number - a - b
    require(a >= 1 and b >= 1 and p >= 1, f"invalid Hall type n={number}, a={a}, b={b}")
    return v(number - a) * v(number - b) / v(p)


def second_order_margin(number: int, lower: F, coefficient: F, lam: F) -> F:
    g = gamma(number)
    return lower - g - F(number * number) * lower * lower / (
        4 * (lam * lower + (1 - g) / coefficient)
    )


# ---------------------------------------------------------------------------
# Dimension seven
# ---------------------------------------------------------------------------


GAMMA7 = gamma(7)
ETA7 = F(1, 47)
N7_BOX = F(3, 20)


def alpha7(size: int) -> F:
    require(0 <= size <= 6, f"invalid n=7 subset size: {size}")
    if size == 0:
        return F(0)
    if 2 * size < 7:
        shifted = F(size, 7) + ETA7
        return 14 * shifted * (1 - shifted)
    return F(2 * size * (7 - size), 7)


def n7_product_envelope(group_size: int, variable: Polynomial) -> Polynomial:
    require(1 <= group_size <= 6, f"invalid n=7 group size: {group_size}")
    one = pconst(variable.nvars, 1)
    return (one + variable.scaled(F(1, group_size))) ** group_size * (
        one - variable.scaled(F(1, 7 - group_size))
    ) ** (7 - group_size)


def build_n7_single_bridge_polynomials(a: int, b: int) -> tuple[Polynomial, Polynomial, Polynomial]:
    require(a >= 1 and b >= 1 and a + b == 6, f"invalid n=7 single bridge {(a, b)}")
    nvars = 2
    e = Polynomial.variable(nvars, 0)
    f = Polynomial.variable(nvars, 1)
    m = 7 - a
    ell = 7 - b
    d = min(a, b)
    pa = n7_product_envelope(a, e)
    pb = n7_product_envelope(b, f)
    deficit = pconst(nvars, 2) - pa - pb
    upper_permanent = pconst(nvars, GAMMA7) - deficit
    one_minus_sum = affine(nvars, 1, -1, -1)
    a0 = (one_minus_sum**7).scaled(sharp_block(7, a, b))
    m_minus_e = affine(nvars, m, -1, 0)
    ell_minus_f = affine(nvars, ell, 0, -1)
    denominator = m_minus_e * ell_minus_f * one_minus_sum
    numerator = (
        pa * e * ell_minus_f * one_minus_sum
        + pb * f * m_minus_e * one_minus_sum
        - (
            affine(nvars, d, 1, 1) * upper_permanent - a0.scaled(d)
        )
        * m_minus_e
        * ell_minus_f
    )
    direct = a0 - upper_permanent
    entropy = (a0 * (numerator**2)).scaled(2) - (
        (upper_permanent - a0) ** 2 * (denominator**2)
    ).scaled(3)
    require(direct.degrees() == (7, 7), f"n=7 {(a,b)} direct bidegree mismatch: {direct.degrees()}")
    require(numerator.degrees() == (8, 8), f"n=7 {(a,b)} numerator bidegree mismatch: {numerator.degrees()}")
    require(entropy.degrees() == (23, 23), f"n=7 {(a,b)} entropy bidegree mismatch: {entropy.degrees()}")
    return direct, numerator, entropy


@dataclass(frozen=True)
class AlternativeStats:
    nodes: int
    direct_leaves: int
    entropy_leaves: int
    depth: int
    minimum_direct: F
    minimum_entropy: F

    def json(self) -> dict[str, Any]:
        return {
            "nodes": self.nodes,
            "direct_leaves": self.direct_leaves,
            "entropy_leaves": self.entropy_leaves,
            "depth": self.depth,
            "minimum_direct": str(self.minimum_direct),
            "minimum_entropy": str(self.minimum_entropy),
        }


def certify_n7_alternative(a: int, b: int) -> AlternativeStats:
    polynomials = build_n7_single_bridge_polynomials(a, b)
    initial = tuple(
        power_to_bernstein(rescale_from_zero(poly, (N7_BOX, N7_BOX)))
        for poly in polynomials
    )
    queue: list[tuple[tuple[DenseTensor, DenseTensor, DenseTensor], int, int, str]] = [
        (initial, 0, 0, "root")
    ]
    cursor = 0
    nodes = direct_leaves = entropy_leaves = maximum_depth = 0
    minimum_direct: F | None = None
    minimum_entropy: F | None = None
    while cursor < len(queue):
        tensors, x_depth, y_depth, path = queue[cursor]
        cursor += 1
        nodes += 1
        depth = x_depth + y_depth
        maximum_depth = max(maximum_depth, depth)
        direct_minimum = min(tensors[0].data)
        if direct_minimum > 0:
            direct_leaves += 1
            minimum_direct = (
                direct_minimum if minimum_direct is None else min(minimum_direct, direct_minimum)
            )
            continue
        numerator_minimum = min(tensors[1].data)
        entropy_minimum = min(tensors[2].data)
        if numerator_minimum > 0 and entropy_minimum > 0:
            entropy_leaves += 1
            local = min(numerator_minimum, entropy_minimum)
            minimum_entropy = local if minimum_entropy is None else min(minimum_entropy, local)
            continue
        require(
            depth < 12,
            f"n=7 bridge {(a,b)} unresolved at {path}, depth={depth}, "
            f"minima={(direct_minimum, numerator_minimum, entropy_minimum)}",
        )
        axis = 0 if x_depth <= y_depth else 1
        halves = [split_tensor_half(tensor, axis) for tensor in tensors]
        left = tuple(pair[0] for pair in halves)
        right = tuple(pair[1] for pair in halves)
        next_x = x_depth + (1 if axis == 0 else 0)
        next_y = y_depth + (1 if axis == 1 else 0)
        axis_name = "e" if axis == 0 else "f"
        queue.append((left, next_x, next_y, f"{path}/{axis_name}L"))
        queue.append((right, next_x, next_y, f"{path}/{axis_name}R"))
    require(minimum_direct is not None, f"n=7 bridge {(a,b)} has no direct leaves")
    require(minimum_entropy is not None, f"n=7 bridge {(a,b)} has no entropy leaves")
    return AlternativeStats(
        nodes,
        direct_leaves,
        entropy_leaves,
        maximum_depth,
        minimum_direct,
        minimum_entropy,
    )


EXPECTED_N7_ALTERNATIVES: dict[tuple[int, int], AlternativeStats] = {
    (1, 5): AlternativeStats(
        39,
        10,
        10,
        8,
        F(1087802446881147235561, 39969909374976000000000000),
        F(
            654891060528988608651256643535471159231293796311587019522844433022107899153359,
            18099073275579638591780608244086435967040183336960000000000000000000000000000000000,
        ),
    ),
    (2, 4): AlternativeStats(
        35,
        9,
        9,
        6,
        F(13937330724652965717023, 757947911110656000000000000),
        F(
            29303328235322191066495714732785078066149732218589778047600126434258839,
            349687420844207575211818565056331776000000000000000000000000000000000000000,
        ),
    ),
    (3, 3): AlternativeStats(
        47,
        11,
        13,
        8,
        F(3584705060608841581751, 41394061918789959680000000),
        F(
            21251947556739312071796581896559289483948579058395600309,
            161832511256230162908049702288909713794058324246504730001408,
        ),
    ),
}


def verify_n7() -> dict[str, Any]:
    bridge_pairs = {(a, 6 - a) for a in range(1, 4)}
    require(
        set(EXPECTED_N7_ALTERNATIVES) == bridge_pairs,
        f"n=7 single-bridge case set incomplete: {sorted(EXPECTED_N7_ALTERNATIVES)}",
    )
    localization = ETA7**2 - GAMMA7 / (14 * (1 - GAMMA7))
    half_gap = F(1, 2) - F(3, 7) - ETA7
    require(localization == F(23263, 1808073127) > 0, "n=7 localization mismatch")
    require(half_gap == F(33, 658) > 0, "n=7 half-gap mismatch")
    require(max(alpha7(size) for size in range(1, 7)) == alpha7(3), "n=7 alpha maximum mismatch")

    ordinary_t = F(5, 24)
    ordinary_lambda = F(329, 24)
    require(
        ordinary_lambda == F(comb(7, 2)) - F(comb(7, 3)) * ordinary_t,
        "n=7 ordinary binomial coefficient mismatch",
    )
    require(
        ordinary_t**2 - 7 * GAMMA7 / (1 - GAMMA7) == F(20185, 67351104) > 0,
        "n=7 ordinary range mismatch",
    )
    ordinary: list[tuple[F, int, int]] = []
    for a in range(1, 7):
        for b in range(a, 7):
            p = 7 - a - b
            if p >= 2:
                coefficient = (alpha7(a) + alpha7(b)) / (p * p)
                ordinary.append(
                    (second_order_margin(7, sharp_block(7, a, b), coefficient, ordinary_lambda), a, b)
                )
    require(len(ordinary) == 6, f"n=7 ordinary case count {len(ordinary)} != 6")
    require(all(record[0] > 0 for record in ordinary), "n=7 ordinary margin is nonpositive")
    ordinary_minimum = min(ordinary)
    require(
        ordinary_minimum
        == (
            F(217499955444827479495, 21713873952987016007066496),
            1,
            1,
        ),
        f"n=7 ordinary minimum mismatch: {ordinary_minimum}",
    )

    mixed_t = F(3, 20)
    mixed_lambda = F(63, 4)
    require(
        mixed_lambda == F(comb(7, 2)) - F(comb(7, 3)) * mixed_t,
        "n=7 mixed binomial coefficient mismatch",
    )
    require(
        mixed_t**2 - alpha7(3) * GAMMA7 / (1 - GAMMA7)
        == F(842770143, 723229250800)
        > 0,
        "n=7 mixed range mismatch",
    )
    mixed_configurations = [
        (a, b, side, subset_size)
        for a, b in sorted(bridge_pairs)
        for side, subset_size in (("e<=0", b), ("f<=0", a))
    ]
    require(
        len({(a, b, side) for a, b, side, _ in mixed_configurations}) == 6,
        "n=7 mixed sign-configuration set incomplete",
    )
    mixed_margins: dict[tuple[int, int, int], F] = {}
    for a, b, side, subset_size in mixed_configurations:
        lower = sharp_block(7, a, b)
        margin = second_order_margin(7, lower, alpha7(subset_size), mixed_lambda)
        key = (a, b, subset_size)
        if key in mixed_margins:
            require(
                mixed_margins[key] == margin,
                f"n=7 symmetric mixed margin mismatch for {(a,b,side,subset_size)}",
            )
        else:
            mixed_margins[key] = margin
    require(
        len(mixed_margins) == 5,
        f"n=7 distinct mixed-margin count {len(mixed_margins)} != 5",
    )
    require(all(margin > 0 for margin in mixed_margins.values()), "n=7 mixed margin is nonpositive")
    mixed_minimum = min(mixed_margins.values())
    require(
        mixed_minimum == F(165035926385, 3897251304526692),
        f"n=7 mixed minimum mismatch: {mixed_minimum}",
    )

    energy_gap = (1 - GAMMA7) * F(17, 20) ** 2 / 2 - F(1, 3)
    require(energy_gap == F(7258243, 282357600) > 0, "n=7 product-energy gap mismatch")
    small_entropy = F(1, 3) * (1 - GAMMA7) ** 2 * GAMMA7 - F(49, 2) * kappa(7) ** 2
    require(
        small_entropy
        == F(
            22176489486262543850191055,
            20672701805255574480144334848,
        )
        > 0,
        "n=7 small-entropy certificate mismatch",
    )

    one_variable = 1
    t = Polynomial.variable(one_variable, 0)
    one = pconst(one_variable, 1)
    quadratic = pconst(one_variable, 7) - t.scaled(21) + (t**2).scaled(35)
    large_polynomial = ((one - t) ** 6).scaled(F(2, 3) * (1 - GAMMA7) ** 2) - (
        quadratic**2
    ).scaled(GAMMA7)
    large_tensor = power_to_bernstein(rescale_from_zero(large_polynomial, (N7_BOX,)))
    require(min(large_tensor.data) > 0, "n=7 large-entropy Bernstein coefficient is nonpositive")
    large_minimum = min(large_tensor.data)
    require(
        large_minimum == F(155130361249919329, 1328763571296000000),
        f"n=7 large-entropy minimum mismatch: {large_minimum}",
    )

    bridge_output: dict[str, Any] = {}
    for pair in sorted(bridge_pairs):
        expected = EXPECTED_N7_ALTERNATIVES[pair]
        actual = certify_n7_alternative(*pair)
        require(actual == expected, f"n=7 bridge {pair}: actual={actual}, expected={expected}")
        bridge_output[f"{pair[0]},{pair[1]}"] = actual.json()

    return {
        "localization": str(localization),
        "ordinary_cases": len(ordinary),
        "ordinary_minimum": str(ordinary_minimum[0]),
        "mixed_configurations": len(mixed_configurations),
        "mixed_distinct_margins": len(mixed_margins),
        "mixed_minimum": str(mixed_minimum),
        "energy_gap": str(energy_gap),
        "small_entropy": str(small_entropy),
        "large_entropy_minimum": str(large_minimum),
        "single_bridge_trees": bridge_output,
    }


# ---------------------------------------------------------------------------
# Dimension six
# ---------------------------------------------------------------------------


GAMMA6 = gamma(6)
KAPPA6 = kappa(6)
N6_EXCESS_BOUND = F(11, 50)
N6_SMALL_ENERGY = F(39750390625, 5253139008)


def n6_entropy_coefficients(a: int, b: int) -> tuple[F, F]:
    p = 6 - a - b
    require(a >= 1 and b >= 1 and p >= 1, f"invalid n=6 Hall type {(a,b,p)}")
    if p == 1:
        return F(1, 2) + F(1, 3 * (6 - a)), F(1, 2) + F(1, 3 * (6 - b))
    coefficient = F(p * p, 2 * (a * a + b * b))
    return coefficient, coefficient


def n6_side_polynomial(
    *,
    complement_size: int,
    group_size: int,
    support_size: int,
    excess: Polynomial,
    spread: Polynomial,
    denominator: Polynomial,
    b_numerator: Polynomial,
    a0: Polynomial,
    d: int,
    zeta: int,
    entropy_coefficient: F,
) -> Polynomial:
    """Return (p-t) times one two-level side bound."""

    require(1 <= support_size <= group_size, "invalid n=6 support size")
    one = pconst(excess.nvars, 1)
    total = pconst(excess.nvars, group_size) - excess
    prefactor = (one + excess.scaled(F(1, complement_size))) ** complement_size
    if support_size == group_size:
        high = total.scaled(F(1, group_size))
        product_value = prefactor * high**group_size
        product_over_high = prefactor * high ** (group_size - 1)
        entropy = F(0)
    else:
        high = total.scaled(F(1, group_size)) * (
            one + spread.scaled(F(group_size - support_size, support_size))
        )
        low = total.scaled(F(1, group_size)) * (one - spread)
        product_value = prefactor * high**support_size * low ** (group_size - support_size)
        product_over_high = (
            prefactor * high ** (support_size - 1) * low ** (group_size - support_size)
        )
        entropy = F(1, support_size) - F(1, group_size)
    return (
        product_value * b_numerator
        - denominator * product_over_high
        - (
            a0
            * (pconst(excess.nvars, d) + denominator.scaled(zeta))
        ).scaled(entropy_coefficient * entropy)
    )


def build_n6_two_sided_family(
    a: int,
    b: int,
) -> tuple[Polynomial, dict[int, Polynomial], dict[int, Polynomial]]:
    """Construct the common and two side pieces of one exact n=6 family."""

    require(a >= 1 and b >= a, f"n=6 Hall type must satisfy 1 <= a <= b: {(a,b)}")
    p = 6 - a - b
    require(p >= 1, f"invalid n=6 Hall type {(a,b,p)}")
    d = min(a, b)
    row_group = 6 - a
    column_group = 6 - b
    zeta = 14 if p >= 2 else 8
    nvars = 4
    x = Polynomial.variable(nvars, 0)
    z = Polynomial.variable(nvars, 1)
    row_spread = Polynomial.variable(nvars, 2)
    column_spread = Polynomial.variable(nvars, 3)
    total_excess = x.scaled(2 * N6_EXCESS_BOUND)
    movable_width = pconst(nvars, 2 * N6_EXCESS_BOUND) - total_excess
    row_excess = total_excess - pconst(nvars, N6_EXCESS_BOUND) + z * movable_width
    column_excess = pconst(nvars, N6_EXCESS_BOUND) - z * movable_width
    denominator = pconst(nvars, p) - total_excess
    a0 = (denominator**6).scaled(sharp_block(6, a, b) / p**6)
    row_entropy, column_entropy = n6_entropy_coefficients(a, b)
    b_numerator = pconst(nvars, p + d) + denominator.scaled(zeta)
    common = (
        (total_excess + pconst(nvars, d)).scaled(GAMMA6 - 2)
        - a0.scaled(d)
        + (denominator * (pconst(nvars, GAMMA6 - 2) - a0)).scaled(zeta)
    )
    rows = {
        support: n6_side_polynomial(
            complement_size=a,
            group_size=row_group,
            support_size=support,
            excess=row_excess,
            spread=row_spread,
            denominator=denominator,
            b_numerator=b_numerator,
            a0=a0,
            d=d,
            zeta=zeta,
            entropy_coefficient=row_entropy,
        )
        for support in range(1, row_group + 1)
    }
    columns = {
        support: n6_side_polynomial(
            complement_size=b,
            group_size=column_group,
            support_size=support,
            excess=column_excess,
            spread=column_spread,
            denominator=denominator,
            b_numerator=b_numerator,
            a0=a0,
            d=d,
            zeta=zeta,
            entropy_coefficient=column_entropy,
        )
        for support in range(1, column_group + 1)
    }
    return common, rows, columns


@dataclass(frozen=True)
class FamilyStats:
    polynomials: int
    certificate: CertificateStats

    def json(self) -> dict[str, Any]:
        result = self.certificate.json()
        result["polynomials"] = self.polynomials
        return result


EXPECTED_N6_TWO_SIDED: dict[tuple[int, int], FamilyStats] = {
    (1, 1): FamilyStats(25, CertificateStats(165, 95, 6, F(711760783, 88593750000))),
    (1, 2): FamilyStats(20, CertificateStats(276, 148, 7, F(9468769, 6480000000))),
    (1, 3): FamilyStats(15, CertificateStats(483, 249, 14, F(58951253, 118125000000))),
    (2, 2): FamilyStats(
        16,
        CertificateStats(416, 216, 13, F(13905244249, 32256000000000)),
    ),
    (1, 4): FamilyStats(10, CertificateStats(352, 181, 14, F(6542213, 472500000000))),
    (2, 3): FamilyStats(
        12,
        CertificateStats(
            558,
            285,
            15,
            F(206812176444269171, 2388787200000000000000),
        ),
    ),
}


def verify_n6_two_sided() -> dict[str, Any]:
    hall_types = {
        (a, b)
        for a in range(1, 6)
        for b in range(a, 6)
        if 6 - a - b >= 1
    }
    require(
        set(EXPECTED_N6_TWO_SIDED) == hall_types,
        f"n=6 two-sided Hall-type set incomplete: {sorted(EXPECTED_N6_TWO_SIDED)}",
    )
    output: dict[str, Any] = {}
    total_cases = 0
    for pair in sorted(hall_types):
        expected = EXPECTED_N6_TWO_SIDED[pair]
        a, b = pair
        common, rows, columns = build_n6_two_sided_family(a, b)
        row_group = 6 - a
        column_group = 6 - b
        require(len(rows) == row_group, f"n=6 {pair} row-support family incomplete")
        require(len(columns) == column_group, f"n=6 {pair} column-support family incomplete")
        cases = nodes = leaves = maximum_depth = 0
        minimum: F | None = None
        for row_support, row in rows.items():
            for column_support, column in columns.items():
                polynomial = -(common + row + column)
                expected_degrees = (
                    7,
                    6,
                    0 if row_support == row_group else row_group,
                    0 if column_support == column_group else column_group,
                )
                require(
                    polynomial.degrees() == expected_degrees,
                    f"n=6 {pair}, supports {(row_support,column_support)}: "
                    f"degrees={polynomial.degrees()}, expected={expected_degrees}",
                )
                stats = certify_positive(
                    power_to_bernstein(polynomial),
                    context=f"n=6 {pair}, supports {(row_support,column_support)}",
                )
                cases += 1
                nodes += stats.nodes
                leaves += stats.leaves
                maximum_depth = max(maximum_depth, stats.depth)
                minimum = stats.minimum if minimum is None else min(minimum, stats.minimum)
        require(minimum is not None, f"n=6 {pair}: no certificate minimum")
        actual = FamilyStats(cases, CertificateStats(nodes, leaves, maximum_depth, minimum))
        require(actual == expected, f"n=6 {pair}: actual={actual}, expected={expected}")
        output[f"{a},{b}"] = actual.json()
        total_cases += cases
    require(total_cases == 98, f"n=6 two-sided total {total_cases} != 98")
    return output


EXPECTED_N6_ONE_SIDED_SMALL: dict[int, CertificateStats] = {
    1: CertificateStats(3, 2, 1, F(995279, 28125000000)),
    2: CertificateStats(
        5,
        3,
        2,
        F(2374594200709185001, 36771973056000000000000),
    ),
    3: CertificateStats(
        7,
        4,
        3,
        F(506999743896537994129, 8618431185000000000000000),
    ),
    4: CertificateStats(
        9,
        5,
        4,
        F(
            1880953471440335502781485790459,
            40164800436633600000000000000000000,
        ),
    ),
    5: CertificateStats(
        11,
        6,
        5,
        F(
            60824972467849735194923936599,
            2510300027289600000000000000000000,
        ),
    ),
}
EXPECTED_N6_ONE_SIDED_LARGE = CertificateStats(1, 1, 0, F(1, 864))


def build_n6_one_sided_polynomials(b: int) -> tuple[Polynomial, Polynomial, F]:
    require(1 <= b <= 5, f"invalid n=6 one-sided complement size: {b}")
    p = 6 - b
    nvars = 1
    t = Polynomial.variable(nvars, 0)
    one = pconst(nvars, 1)
    q = one - t
    column_envelope = (one + t.scaled(F(p, b))) ** b * q**p
    small = q**2 * (
        one
        - column_envelope
        + (q**6).scaled(KAPPA6)
        - pconst(nvars, GAMMA6)
    ) + (t**2).scaled(N6_SMALL_ENERGY)
    large_numerator = (
        one
        - column_envelope
        + (t * q**2).scaled(F(3, 32))
        + (q**6 - one).scaled(GAMMA6)
    )
    large_quotient = divide_by_variable(large_numerator, 0)
    return small, large_quotient, N6_EXCESS_BOUND / p


def verify_n6_one_sided() -> dict[str, Any]:
    output: dict[str, Any] = {}
    for b in range(1, 6):
        small, large, width = build_n6_one_sided_polynomials(b)
        small_stats = certify_positive(
            power_to_bernstein(rescale_from_zero(small, (width,))),
            context=f"n=6 one-sided small b={b}",
            depth_limit=20,
        )
        large_stats = certify_positive(
            power_to_bernstein(rescale_from_zero(large, (width,))),
            context=f"n=6 one-sided large b={b}",
            depth_limit=20,
        )
        require(
            small_stats == EXPECTED_N6_ONE_SIDED_SMALL[b],
            f"n=6 one-sided small b={b}: actual={small_stats}, "
            f"expected={EXPECTED_N6_ONE_SIDED_SMALL[b]}",
        )
        require(
            large_stats == EXPECTED_N6_ONE_SIDED_LARGE,
            f"n=6 one-sided large b={b}: actual={large_stats}, "
            f"expected={EXPECTED_N6_ONE_SIDED_LARGE}",
        )
        output[str(b)] = {
            "small": small_stats.json(),
            "large": large_stats.json(),
        }
    return output


def verify_n6() -> dict[str, Any]:
    require(GAMMA6 == F(5, 324), f"n=6 gamma mismatch: {GAMMA6}")
    require(KAPPA6 == F(6144, 390625) > GAMMA6, f"n=6 kappa mismatch: {KAPPA6}")
    localization = F(15, 319)
    require(
        localization < F(7, 32) ** 2 < N6_EXCESS_BOUND**2,
        "n=6 localization chain failed",
    )
    energy_gap = (1 - GAMMA6) * F(25, 32) ** 2 / 2 - F(3, 10)
    require(energy_gap == F(1547, 3317760) > 0, "n=6 row-energy gap mismatch")
    large_gap = (1 - GAMMA6) ** 2 / 108 - F(9, 1024)
    require(large_gap == F(33853, 181398528) > 0, "n=6 large-entropy gap mismatch")
    recomputed_energy = F(3, 10) * (1 - GAMMA6) ** 2 * GAMMA6 / (2 * (KAPPA6 - GAMMA6))
    require(
        recomputed_energy == N6_SMALL_ENERGY,
        f"n=6 small-energy coefficient mismatch: {recomputed_energy}",
    )
    two_sided = verify_n6_two_sided()
    one_sided = verify_n6_one_sided()
    return {
        "gamma": str(GAMMA6),
        "kappa": str(KAPPA6),
        "localization_bound": str(localization),
        "energy_gap": str(energy_gap),
        "large_entropy_gap": str(large_gap),
        "two_sided": two_sided,
        "one_sided": one_sided,
    }


def verify_all(selection: str = "all") -> dict[str, Any]:
    require(selection in {"all", "6", "7"}, f"invalid dimension selection: {selection}")
    result: dict[str, Any] = {
        "certificate_version": CERTIFICATE_VERSION,
        "upstream_commit": UPSTREAM_COMMIT,
        "python": sys.version.split()[0],
    }
    if selection in {"all", "6"}:
        result["n6"] = verify_n6()
    if selection in {"all", "7"}:
        result["n7"] = verify_n7()
    return result


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dimension", choices=("all", "6", "7"), default="all")
    parser.add_argument("--json", action="store_true", help="emit the exact result as JSON")
    arguments = parser.parse_args(argv)
    require(sys.version_info >= (3, 10), "Python 3.10 or newer is required")
    result = verify_all(arguments.dimension)
    if arguments.json:
        print(json.dumps(result, sort_keys=True, separators=(",", ":")))
        return
    if "n6" in result:
        n6_result = result["n6"]
        four_variable = sum(
            family["polynomials"] for family in n6_result["two_sided"].values()
        )
        univariate = sum(len(family) for family in n6_result["one_sided"].values())
        print(f"n=6: {four_variable} four-variable and {univariate} univariate certificates passed")
    if "n7" in result:
        n7_result = result["n7"]
        bridge_count = len(n7_result["single_bridge_trees"])
        print(
            f"n=7: {n7_result['ordinary_cases']} ordinary margins, "
            f"{n7_result['mixed_distinct_margins']} distinct mixed margins for "
            f"{n7_result['mixed_configurations']} sign configurations, and "
            f"{bridge_count} single-bridge Bernstein trees passed"
        )
    if arguments.dimension == "all":
        print("EXACT N=6,7 RECONSTRUCTION CERTIFIED")
    else:
        print(f"EXACT N={arguments.dimension} RECONSTRUCTION CERTIFIED")


if __name__ == "__main__":
    main()
