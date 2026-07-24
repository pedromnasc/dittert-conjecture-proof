#!/usr/bin/env python3
"""Check rejection of a corrupt independent-three-zero exact archive."""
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

    # Keep the schema, shape, and integer dtype valid while forcing the exact
    # reconstructed SOS above at least one target coefficient.
    payload["factor_0"][0, 0] += 1_000_000

    with tempfile.TemporaryDirectory(
        prefix="dittert-n6-independent-three-zero-corrupt-"
    ) as temporary:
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
    print("CORRUPT INDEPENDENT THREE-ZERO CERTIFICATE REJECTED")


if __name__ == "__main__":
    main()
