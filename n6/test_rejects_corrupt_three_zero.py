#!/usr/bin/env python3
"""Check that both three-zero exact certificates reject factor corruption."""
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


def main() -> None:
    directory = Path(__file__).resolve().parent
    for corrupt_name in ARCHIVES:
        paths = []
        with tempfile.TemporaryDirectory(
            prefix="dittert-n6-three-zero-corrupt-"
        ) as temporary:
            temporary_path = Path(temporary)
            for name in ARCHIVES:
                source_path = directory / name
                with np.load(source_path, allow_pickle=False) as source:
                    payload = {key: source[key].copy() for key in source.files}
                if name == corrupt_name:
                    # Preserve schema, integral dtype, and factor shape while
                    # forcing at least one reconstructed residual negative.
                    payload["factor_0"][0, 0] += 1_000_000
                output = temporary_path / name
                np.savez_compressed(output, **payload)
                paths.append(output)
            completed = subprocess.run(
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
        if completed.returncode == 0:
            raise AssertionError(f"the verifier accepted corrupt {corrupt_name}")
        if "TWO EQUALIZED THREE-ZERO FAMILIES CERTIFIED" in completed.stdout:
            raise AssertionError("a corrupt certificate printed a success marker")
        if "nonpositive residual" not in completed.stderr:
            raise AssertionError(completed.stdout + completed.stderr)
    print("CORRUPT THREE-ZERO CERTIFICATES REJECTED")


if __name__ == "__main__":
    main()
