#!/usr/bin/env python3
"""Check integral-dtype handling and rejection of a corrupt exact archive."""
from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


def main() -> None:
    directory = Path(__file__).resolve().parent
    source_path = directory / "three_zero_independent_exact_certificate.npz"
    with np.load(source_path, allow_pickle=False) as source:
        payload = {name: source[name].copy() for name in source.files}

    with tempfile.TemporaryDirectory(
        prefix="dittert-n6-independent-three-zero-corrupt-"
    ) as temporary:
        int32_payload = {
            name: (
                value.astype(np.int32)
                if name.startswith("factor_")
                else value.copy()
            )
            for name, value in payload.items()
        }
        for name, value in payload.items():
            if name.startswith("factor_") and not np.array_equal(
                int32_payload[name].astype(np.int64), value
            ):
                raise AssertionError(f"{name} cannot be represented exactly as int32")
        int32_certificate = Path(temporary) / "int32_certificate.npz"
        np.savez_compressed(int32_certificate, **int32_payload)
        completed = subprocess.run(
            [
                sys.executable,
                "-I",
                str(directory / "verify_three_zero_independent.py"),
                str(int32_certificate),
            ],
            check=False,
            capture_output=True,
            text=True,
        )
        if completed.returncode != 0:
            raise AssertionError(completed.stdout + completed.stderr)
        if "INDEPENDENT THREE-ZERO FAMILY CERTIFIED" not in completed.stdout:
            raise AssertionError(completed.stdout + completed.stderr)

        # Keep the schema, shape, and integer dtype valid while forcing the exact
        # reconstructed SOS above at least one target coefficient.
        payload["factor_0"][0, 0] += 1_000_000
        corrupt = Path(temporary) / "corrupt_certificate.npz"
        np.savez_compressed(corrupt, **payload)
        completed = subprocess.run(
            [
                sys.executable,
                "-I",
                str(directory / "verify_three_zero_independent.py"),
                str(corrupt),
            ],
            check=False,
            capture_output=True,
            text=True,
        )
    if completed.returncode == 0:
        raise AssertionError("the exact verifier accepted a corrupt certificate")
    if "INDEPENDENT THREE-ZERO FAMILY CERTIFIED" in completed.stdout:
        raise AssertionError("the corrupt certificate printed a success marker")
    if "nonpositive residual" not in completed.stderr:
        raise AssertionError(completed.stdout + completed.stderr)
    print("INT32 INDEPENDENT THREE-ZERO CERTIFICATE ACCEPTED")
    print("CORRUPT INDEPENDENT THREE-ZERO CERTIFICATE REJECTED")


if __name__ == "__main__":
    main()
