#!/usr/bin/env python3
"""Exercise structural gates and corruption rejection for both exact archives."""
from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


ARCHIVES = (
    "three_zero_l_shape_exact_certificate.npz",
    "three_zero_exceptional_ordinary_exact_certificate.npz",
)
SUCCESS = "TWO EQUALIZED THREE-ZERO FAMILIES CERTIFIED"


def clone_payload(payload: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    return {name: value.copy() for name, value in payload.items()}


def clone_archives(
    payloads: dict[str, dict[str, np.ndarray]],
) -> dict[str, dict[str, np.ndarray]]:
    return {name: clone_payload(payload) for name, payload in payloads.items()}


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
    payloads: dict[str, dict[str, np.ndarray]],
) -> subprocess.CompletedProcess[str]:
    paths = []
    for index, name in enumerate(ARCHIVES):
        path = temporary / f"{label}-{index}.npz"
        np.savez_compressed(path, **payloads[name])
        paths.append(path)
    return invoke_paths(directory, paths)


def invoke_paths(
    directory: Path,
    paths: list[Path],
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [
            sys.executable,
            "-I",
            str(directory / "verify_three_zero_equalized.py"),
            *(str(path) for path in paths),
        ],
        check=False,
        capture_output=True,
        text=True,
    )


def expect_rejected(
    directory: Path,
    temporary: Path,
    label: str,
    payloads: dict[str, dict[str, np.ndarray]],
    expected_error: str,
) -> None:
    completed = invoke(directory, temporary, label, payloads)
    if completed.returncode == 0:
        raise AssertionError(f"the verifier accepted {label} corruption")
    if SUCCESS in completed.stdout:
        raise AssertionError(f"{label} corruption printed the success marker")
    if expected_error not in completed.stderr:
        raise AssertionError(completed.stdout + completed.stderr)


def main() -> None:
    directory = Path(__file__).resolve().parent
    payloads = {}
    for name in ARCHIVES:
        with np.load(directory / name, allow_pickle=False) as source:
            payloads[name] = {key: source[key].copy() for key in source.files}

    structural_target = ARCHIVES[0]
    structural_factor = first_nonempty_factor(payloads[structural_target])
    with tempfile.TemporaryDirectory(
        prefix="dittert-n6-three-zero-corrupt-"
    ) as raw:
        temporary = Path(raw)

        int32_payloads = clone_archives(payloads)
        for archive_name, payload in payloads.items():
            for factor_name in factor_names(payload):
                narrowed = payload[factor_name].astype(np.int32)
                if not np.array_equal(
                    narrowed.astype(np.int64), payload[factor_name]
                ):
                    raise AssertionError(
                        f"{archive_name}:{factor_name} is not exactly int32"
                    )
                int32_payloads[archive_name][factor_name] = narrowed
        accepted = invoke(directory, temporary, "int32", int32_payloads)
        if accepted.returncode != 0 or SUCCESS not in accepted.stdout:
            raise AssertionError(accepted.stdout + accepted.stderr)

        for label, expected_error in (
            ("schema", "unexpected certificate schema"),
            ("payload", "unexpected certificate payload"),
            ("case", "unknown equalized three-zero case"),
            ("nvar", "case/variable-count mismatch"),
            ("parity", "certificate block ordering mismatch"),
            ("degree", "certificate block ordering mismatch"),
            ("exponent", "invalid dyadic exponent"),
            ("dtype", "factor is not integral"),
            ("shape", "invalid factor shape"),
        ):
            candidate = clone_archives(payloads)
            target = candidate[structural_target]
            if label == "schema":
                target["schema"] = np.asarray("invalid-schema")
            elif label == "payload":
                target["unexpected_key"] = np.asarray(1, dtype=np.int8)
            elif label == "case":
                target["case"] = np.asarray("invalid-case")
            elif label == "nvar":
                target["nvar"] = np.asarray(int(target["nvar"]) + 1, dtype=np.int8)
            elif label == "parity":
                target["parities"][0, 0] = 1 - target["parities"][0, 0]
            elif label == "degree":
                target["basis_degrees"][0] += 1
            elif label == "exponent":
                target["denominator_exponent"] = np.asarray(0, dtype=np.int16)
            elif label == "dtype":
                target[structural_factor] = target[structural_factor].astype(
                    np.float64
                )
            elif label == "shape":
                target[structural_factor] = target[structural_factor][1:]
            else:
                raise AssertionError(f"unhandled mutation {label}")
            expect_rejected(
                directory, temporary, label, candidate, expected_error
            )

        for index, archive_name in enumerate(ARCHIVES):
            candidate = clone_archives(payloads)
            factor_name = first_nonempty_factor(candidate[archive_name])
            candidate[archive_name][factor_name][0, 0] += 1_000_000
            expect_rejected(
                directory,
                temporary,
                f"coefficient-{index}",
                candidate,
                "nonpositive residual",
            )

        duplicate = temporary / "duplicate-l-shape.npz"
        np.savez_compressed(duplicate, **payloads[ARCHIVES[0]])
        completed = invoke_paths(directory, [duplicate, duplicate])
        expected_error = "the two expected three-zero cases were not both checked"
        if completed.returncode == 0:
            raise AssertionError("the verifier accepted one family twice")
        if SUCCESS in completed.stdout:
            raise AssertionError("duplicate families printed the success marker")
        if expected_error not in completed.stderr:
            raise AssertionError(completed.stdout + completed.stderr)

    print("INT32 EQUALIZED THREE-ZERO CERTIFICATES ACCEPTED")
    print("STRUCTURAL AND COEFFICIENT CORRUPTIONS REJECTED")


if __name__ == "__main__":
    main()
