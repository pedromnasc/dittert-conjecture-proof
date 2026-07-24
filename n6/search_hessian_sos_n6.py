#!/usr/bin/env python3
"""Support-tangent Hessian PSD block for the degree-eight n=6 search.

At a local maximizer and for every constant vector ``h``, put

    H = sum_i x_i h_i,
    Z_i = x_i (S h_i - H).

Then ``sum_i Z_i=0`` and ``Z_i=0`` on every zero coordinate, so both signs of
``Z`` are feasible infinitesimal directions inside the support. Consequently

    -Z^T Hess(F) Z >= 0.

This homogeneous degree-eight polynomial is quadratic in ``h``. Averaging a
rank-one Gram over the face group gives one invariant 34-dimensional PSD
block. The C++ generator records its coefficient map in 16 symmetric-pair
orbit coordinates; this module constructs and audits the rank-one pricing
map.

Floating-point output is discovery evidence, never a proof.
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import numpy as np

import search_sos_n6 as base


PREFIX = "hess_"
NAME_PATTERN = re.compile(r"^hess_l(\d+)_w(\d+)$")


def load(path: Path) -> tuple[np.ndarray, tuple[str, ...]]:
    values: list[list[float]] = []
    names: tuple[str, ...] | None = None
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise RuntimeError("the constraint table has no header")
        names = tuple(name for name in reader.fieldnames if name.startswith(PREFIX))
        for row in reader:
            values.append([float(row[name]) for name in names])
    if not values or names is None:
        raise RuntimeError("the constraint table is empty")
    return np.asarray(values, dtype=np.float64), names


def representatives(names: tuple[str, ...]) -> tuple[tuple[int, int], ...]:
    result = []
    for name in names:
        match = NAME_PATTERN.fullmatch(name)
        if match is None:
            raise ValueError(f"invalid Hessian column name {name!r}")
        left, right = (int(value) for value in match.groups())
        if not 0 <= left <= right < base.NV:
            raise ValueError(f"invalid Hessian representative in {name!r}")
        result.append((left, right))
    if len(result) != 16 or len(set(result)) != 16:
        raise ValueError("expected 16 distinct Hessian pair representatives")
    return tuple(result)


def gram_entry_matrices(group: np.ndarray, names: tuple[str, ...]) -> np.ndarray:
    """Map a vector to the 16 entries of its group-averaged rank-one Gram."""
    group = np.asarray(group, dtype=np.int16)
    if group.shape != (2304, base.NV):
        raise ValueError("unexpected face-group action table")
    inverse = np.argsort(group, axis=1)
    matrices = np.zeros((len(names), base.NV, base.NV), dtype=float)
    for orbit, (left, right) in enumerate(representatives(names)):
        pre_left = inverse[:, left]
        pre_right = inverse[:, right]
        if left == right:
            np.add.at(matrices[orbit], (pre_left, pre_right), 1.0)
        else:
            # z^T M z must equal sum_g z[g^-1 left] z[g^-1 right].
            np.add.at(matrices[orbit], (pre_left, pre_right), 0.5)
            np.add.at(matrices[orbit], (pre_right, pre_left), 0.5)
    if not np.array_equal(matrices, matrices.transpose(0, 2, 1)):
        raise AssertionError("Hessian rank-one map is not symmetric")
    return matrices


def audit_gram_entry_matrices(
    group: np.ndarray, names: tuple[str, ...], matrices: np.ndarray
) -> None:
    rng = np.random.default_rng(20260724)
    vector = rng.normal(size=base.NV)
    inverse = np.argsort(group, axis=1)
    compressed = orbit_coefficients(matrices, vector)
    literal = []
    for left, right in representatives(names):
        literal.append(
            float(
                np.sum(vector[inverse[:, left]] * vector[inverse[:, right]])
            )
        )
    if not np.allclose(compressed, literal, rtol=2e-13, atol=2e-10):
        raise AssertionError("support-tangent Hessian Gram-entry audit failed")


def orbit_coefficients(matrices: np.ndarray, vector: np.ndarray) -> np.ndarray:
    return np.einsum("i,oij,j->o", vector, matrices, vector, optimize=True)


def column(hessian: np.ndarray, matrices: np.ndarray, vector: np.ndarray) -> np.ndarray:
    return np.asarray(hessian @ orbit_coefficients(matrices, vector)).ravel()


def slack(functional: np.ndarray, matrices: np.ndarray) -> np.ndarray:
    result = np.tensordot(np.asarray(functional, dtype=float), matrices, axes=(0, 0))
    return np.asarray((result + result.T) / 2, dtype=float)


def quotient_basis() -> np.ndarray:
    """Orthonormal basis for h modulo its exact constant-vector kernel."""
    # Helmert contrasts: column k has its first k+1 entries equal and its next
    # entry chosen to make the column sum zero.
    result = np.zeros((base.NV, base.NV - 1), dtype=float)
    for column in range(base.NV - 1):
        count = column + 1
        normalization = np.sqrt(count * (count + 1))
        result[:count, column] = 1.0 / normalization
        result[count, column] = -count / normalization
    if not np.allclose(result.T @ result, np.eye(base.NV - 1), atol=2e-15):
        raise AssertionError("invalid support-tangent Hessian quotient basis")
    if not np.allclose(result.sum(axis=0), 0, atol=2e-15):
        raise AssertionError("Hessian quotient basis does not annihilate constants")
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    hessian, names = load(args.csv)
    group = base.variable_group()
    matrices = gram_entry_matrices(group, names)
    audit_gram_entry_matrices(group, names, matrices)
    quotient = quotient_basis()
    print(
        "AUDITED SUPPORT-TANGENT HESSIAN PSD BLOCK "
        f"shape={matrices.shape} quotient_shape={quotient.shape} "
        f"coefficient_rows={len(hessian)}"
    )


if __name__ == "__main__":
    main()
