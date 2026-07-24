#!/usr/bin/env python3
"""Quadratic-SOS multipliers for the degree-eight KKT inequalities.

At a support maximizer of the homogeneous face polynomial ``F``, every

    D_v = 6 F - S partial_v F

is nonnegative.  Hence ``ell(x)^2 D_v`` is nonnegative for every linear form
``ell``.  Averaging over the two-zero-face group gives one PSD multiplier
block for each of the three cell orbits.  This module constructs those blocks
in the 141-column invariant basis emitted by
``generate_degree8_jacobian_constraints.cpp``.

This is numerical discovery infrastructure, not a proof verifier.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np

import search_degree8_jacobian_n6 as jacobian8
import search_sos_n6 as base


NAME_PATTERN = re.compile(r"^ineq_l(\d+)_w(\d+)_v(\d+)$")


def representatives(names: tuple[str, ...]) -> tuple[tuple[int, int, int], ...]:
    result = []
    for name in names:
        match = NAME_PATTERN.fullmatch(name)
        if match is None:
            raise ValueError(f"invalid KKT inequality column name {name!r}")
        left, right, kkt = (int(value) for value in match.groups())
        if not 0 <= left <= right < base.NV or not 0 <= kkt < base.NV:
            raise ValueError(f"invalid KKT inequality representative in {name!r}")
        result.append((left, right, kkt))
    if len(result) != 141 or len(set(result)) != 141:
        raise ValueError("expected 141 distinct KKT inequality representatives")
    return tuple(result)


def multiplier_matrices(
    group: np.ndarray, names: tuple[str, ...]
) -> tuple[np.ndarray, tuple[int, ...]]:
    """Return three ``(141,34,34)`` coefficient maps and their anchors.

    For anchor ``v0`` and vector ``z``, the corresponding invariant polynomial
    is

        sum_g (sum_a z_a x_{g(a)})^2 D_{g(v0)}.

    Each output matrix ``M[o]`` gives the common coefficient
    ``z.T @ M[o] @ z`` on every triple in inequality orbit ``o``.
    """

    group = np.asarray(group, dtype=np.int16)
    if group.shape != (2304, base.NV):
        raise ValueError("unexpected face-group action table")
    reps = representatives(names)
    anchors = tuple(base.vertex_representatives(group))
    if tuple(len(set(int(value) for value in group[:, anchor])) for anchor in anchors) != (
        2,
        16,
        16,
    ):
        raise AssertionError("unexpected cell-orbit sizes")
    inverse = np.argsort(group, axis=1)
    blocks = np.zeros((len(anchors), len(reps), base.NV, base.NV), dtype=np.int32)
    for block, anchor in enumerate(anchors):
        for orbit, (left, right, kkt) in enumerate(reps):
            selected = np.flatnonzero(group[:, anchor] == kkt)
            if not len(selected):
                continue
            pre_left = inverse[selected, left]
            pre_right = inverse[selected, right]
            np.add.at(blocks[block, orbit], (pre_left, pre_right), 1)
            distinct = pre_left != pre_right
            np.add.at(
                blocks[block, orbit],
                (pre_right[distinct], pre_left[distinct]),
                1,
            )
    if not np.array_equal(blocks, blocks.transpose(0, 1, 3, 2)):
        raise AssertionError("quadratic KKT multiplier map is not symmetric")
    memberships = np.count_nonzero(
        np.count_nonzero(blocks, axis=(2, 3)) > 0, axis=0
    )
    if not np.all(memberships == 1):
        raise AssertionError("each KKT inequality orbit must belong to one cell block")
    return blocks, anchors


def orbit_triples(
    group: np.ndarray, representative: tuple[int, int, int]
) -> tuple[tuple[int, int, int], ...]:
    left, right, kkt = representative
    images = {
        (*sorted((int(action[left]), int(action[right]))), int(action[kkt]))
        for action in group
    }
    return tuple(sorted(images))


def audit_multiplier_matrices(
    group: np.ndarray,
    names: tuple[str, ...],
    blocks: np.ndarray,
    anchors: tuple[int, ...],
) -> None:
    """Check the compressed maps against literal 2,304-term group sums."""

    reps = representatives(names)
    triples = tuple(orbit_triples(group, rep) for rep in reps)
    rng = np.random.default_rng(20260724)
    x = rng.uniform(0.1, 1.0, base.NV)
    derivative_values = rng.uniform(0.1, 1.0, base.NV)
    for block, anchor in enumerate(anchors):
        vector = rng.normal(size=base.NV)
        coefficients = np.einsum(
            "i,oij,j->o", vector, blocks[block], vector, optimize=True
        )
        compressed = 0.0
        for coefficient, orbit in zip(coefficients, triples):
            if coefficient == 0:
                continue
            orbit_value = sum(
                x[left] * x[right] * derivative_values[kkt]
                for left, right, kkt in orbit
            )
            compressed += coefficient * orbit_value
        literal = 0.0
        for action in group:
            linear = float(vector @ x[action])
            literal += linear * linear * derivative_values[int(action[anchor])]
        if not np.isclose(compressed, literal, rtol=2e-13, atol=2e-10):
            raise AssertionError(
                f"quadratic KKT multiplier audit failed in block {block}: "
                f"{compressed} != {literal}"
            )


def orbit_coefficients(matrices: np.ndarray, vector: np.ndarray) -> np.ndarray:
    return np.einsum("i,oij,j->o", vector, matrices, vector, optimize=True)


def column(
    inequalities: np.ndarray, matrices: np.ndarray, vector: np.ndarray
) -> np.ndarray:
    return np.asarray(inequalities @ orbit_coefficients(matrices, vector)).ravel()


def slack(functional: np.ndarray, matrices: np.ndarray) -> np.ndarray:
    result = np.tensordot(np.asarray(functional, dtype=float), matrices, axes=(0, 0))
    return np.asarray((result + result.T) / 2, dtype=float)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    inequalities, names = jacobian8.load_inequalities(args.csv)
    group = base.variable_group()
    blocks, anchors = multiplier_matrices(group, names)
    audit_multiplier_matrices(group, names, blocks, anchors)
    print(
        "AUDITED THREE QUADRATIC-SOS KKT MULTIPLIER BLOCKS "
        f"anchors={anchors} shapes={[tuple(block.shape) for block in blocks]} "
        f"inequality_rows={len(inequalities)}"
    )


if __name__ == "__main__":
    main()
