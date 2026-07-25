#!/usr/bin/env python3
"""Exercise every exact integer-Gram arithmetic path used by n=6."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np


MODULES = (
    "verify_seven_parameter.py",
    "verify_three_zero_equalized.py",
    "verify_three_zero_independent.py",
    "build_three_zero_independent_certificate.py",
)


def load_module(path: Path):
    name = f"_integral_gram_test_{path.stem}"
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise AssertionError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def exercise(module, name: str) -> None:
    narrow = np.asarray([[50_000, 50_000]], dtype=np.int32)
    narrow_gram = module.integral_gram(narrow)
    if narrow_gram.dtype != np.int64 or int(narrow_gram[0, 0]) != 5_000_000_000:
        raise AssertionError(f"{name} did not promote narrow integer arithmetic")

    big = np.asarray(
        [
            [3_000_000_000, -4_000_000_000],
            [-5_000_000_000, 2_000_000_000],
        ],
        dtype=np.int64,
    )
    big_gram = module.integral_gram(big)
    expected = big.astype(object) @ big.astype(object).T
    if big_gram.dtype != object or not np.array_equal(big_gram, expected):
        raise AssertionError(f"{name} did not use exact object arithmetic")

    empty_gram = module.integral_gram(np.empty((3, 0), dtype=np.int16))
    if empty_gram.dtype != np.int64 or not np.array_equal(
        empty_gram, np.zeros((3, 3), dtype=np.int64)
    ):
        raise AssertionError(f"{name} mishandled an empty factor")


def main() -> None:
    directory = Path(__file__).resolve().parent
    for filename in MODULES:
        module = load_module(directory / filename)
        exercise(module, filename)
    print("ALL N=6 INTEGER GRAM ARITHMETIC PATHS PASSED")


if __name__ == "__main__":
    main()
