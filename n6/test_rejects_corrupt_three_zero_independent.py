#!/usr/bin/env python3
"""Exercise integral dtypes, structural gates, and exact residual rejection."""
from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


SUCCESS = "INDEPENDENT THREE-ZERO FAMILY CERTIFIED"


def clone_payload(payload: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    return {name: value.copy() for name, value in payload.items()}


def factor_names(payload: dict[str, np.ndarray]) -> list[str]:
    return sorted(
        (name for name in payload if name.startswith("factor_")),
        key=lambda name: int(name.removeprefix("factor_")),
    )


def first_nonempty_factor(payload: dict[str, np.ndarray]) -> str:
    for name in factor_names(payload):
        factor = payload[name]
        if factor.ndim == 2 and factor.shape[0] and factor.shape[1]:
            return name
    raise AssertionError("certificate has no nonempty factor to corrupt")


def invoke(
    directory: Path,
    temporary: Path,
    label: str,
    payload: dict[str, np.ndarray],
) -> subprocess.CompletedProcess[str]:
    certificate = temporary / f"{label}.npz"
    np.savez_compressed(certificate, **payload)
    return subprocess.run(
        [
            sys.executable,
            "-I",
            str(directory / "verify_three_zero_independent.py"),
            str(certificate),
        ],
        check=False,
        capture_output=True,
        text=True,
    )


def expect_rejected(
    directory: Path,
    temporary: Path,
    label: str,
    payload: dict[str, np.ndarray],
    expected_error: str,
) -> None:
    completed = invoke(directory, temporary, label, payload)
    if completed.returncode == 0:
        raise AssertionError(f"the verifier accepted {label} corruption")
    if SUCCESS in completed.stdout:
        raise AssertionError(f"{label} corruption printed the success marker")
    if expected_error not in completed.stderr:
        raise AssertionError(completed.stdout + completed.stderr)


def main() -> None:
    directory = Path(__file__).resolve().parent
    source_path = directory / "three_zero_independent_exact_certificate.npz"
    with np.load(source_path, allow_pickle=False) as source:
        payload = {name: source[name].copy() for name in source.files}
    nonempty = first_nonempty_factor(payload)

    with tempfile.TemporaryDirectory(
        prefix="dittert-n6-independent-three-zero-corrupt-"
    ) as raw:
        temporary = Path(raw)

        int32_payload = clone_payload(payload)
        for name in factor_names(payload):
            narrowed = payload[name].astype(np.int32)
            if not np.array_equal(narrowed.astype(np.int64), payload[name]):
                raise AssertionError(f"{name} cannot be represented exactly as int32")
            int32_payload[name] = narrowed
        accepted = invoke(directory, temporary, "int32", int32_payload)
        if accepted.returncode != 0 or SUCCESS not in accepted.stdout:
            raise AssertionError(accepted.stdout + accepted.stderr)

        for label, expected_error in (
            ("schema", "unexpected certificate schema"),
            ("payload", "unexpected certificate payload"),
            ("case", "independent-diagonal family mismatch"),
            ("nvar", "independent-diagonal family mismatch"),
            ("group", "certificate symmetry-group mismatch"),
            ("parity", "certificate block ordering mismatch"),
            ("degree", "certificate block ordering mismatch"),
            ("exponent", "invalid dyadic exponent"),
            ("dtype", "factor is not integral"),
            ("shape", "invalid factor shape"),
            ("coefficient", "nonpositive residual"),
        ):
            candidate = clone_payload(payload)
            if label == "schema":
                candidate["schema"] = np.asarray("invalid-schema")
            elif label == "payload":
                candidate["unexpected_key"] = np.asarray(1, dtype=np.int8)
            elif label == "case":
                candidate["case"] = np.asarray("invalid-case")
            elif label == "nvar":
                candidate["nvar"] = np.asarray(12, dtype=np.int8)
            elif label == "group":
                candidate["group"][0, 0] = (candidate["group"][0, 0] + 1) % 13
            elif label == "parity":
                candidate["parities"][0, 0] = 1 - candidate["parities"][0, 0]
            elif label == "degree":
                candidate["basis_degrees"][0] += 1
            elif label == "exponent":
                candidate["denominator_exponent"] = np.asarray(0, dtype=np.int16)
            elif label == "dtype":
                candidate[nonempty] = candidate[nonempty].astype(np.float64)
            elif label == "shape":
                candidate[nonempty] = candidate[nonempty][1:]
            elif label == "coefficient":
                candidate[nonempty][0, 0] += 1_000_000
            else:
                raise AssertionError(f"unhandled mutation {label}")
            expect_rejected(
                directory, temporary, label, candidate, expected_error
            )

    print("INT32 INDEPENDENT THREE-ZERO CERTIFICATE ACCEPTED")
    print("STRUCTURAL AND COEFFICIENT CORRUPTIONS REJECTED")


if __name__ == "__main__":
    main()
