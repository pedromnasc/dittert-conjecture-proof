#!/usr/bin/env python3
"""Check that the seven-parameter verifier rejects a corrupt exact archive."""
from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


def main() -> None:
    directory = Path(__file__).resolve().parent
    source_path = directory / "seven_parameter_exact_certificate.npz"
    with np.load(source_path, allow_pickle=False) as source:
        payload = {name: source[name].copy() for name in source.files}

    # Preserve the schema, integral dtype, and factor shape while making the
    # exact coefficient residual negative.
    payload["factor_0"][0, 0] += 1_000_000

    with tempfile.TemporaryDirectory(prefix="dittert-n6-seven-corrupt-") as temporary:
        corrupt = Path(temporary) / "corrupt_certificate.npz"
        np.savez_compressed(corrupt, **payload)
        completed = subprocess.run(
            [
                sys.executable,
                "-I",
                str(directory / "verify_seven_parameter.py"),
                str(corrupt),
            ],
            check=False,
            capture_output=True,
            text=True,
        )
    if completed.returncode == 0:
        raise AssertionError("the exact verifier accepted a corrupt certificate")
    if "SEVEN-PARAMETER TWO-ZERO FAMILY CERTIFIED" in completed.stdout:
        raise AssertionError("the corrupt certificate printed a success marker")
    if "nonpositive residual" not in completed.stderr:
        raise AssertionError(completed.stdout + completed.stderr)
    print("CORRUPT SEVEN-PARAMETER CERTIFICATE REJECTED")


if __name__ == "__main__":
    main()
