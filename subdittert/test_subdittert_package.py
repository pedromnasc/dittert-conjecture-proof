#!/usr/bin/env python3
"""Integration and mutation tests for the sub-Dittert reduction checker."""

from __future__ import annotations

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERIFIER = HERE / "verify_subdittert_reductions.py"
SUCCESS = "SUB-DITTERT REDUCTIONS CERTIFIED"

MUTATIONS: dict[str, tuple[str, str]] = {
    "weakened_subset_deficit": (
        "return Fraction(k * (k - 1), 6 * (n - 1) * d * (n - d))",
        "return Fraction(k * (k - 1), 7 * (n - 1) * d * (n - d))",
    ),
    "erased_one_zero_gap": (
        "floor = one_zero_barycentre_subpermanent(n, k)",
        "floor = gamma(n, k)",
    ),
    "wrong_both_exceptional_count": (
        "* (k - 1) ** 2\n        * factorial(k - 2)",
        "* k * (k - 1)\n        * factorial(k - 2)",
    ),
    "inflated_two_zero_floor": (
        "return kappa(n) * (1 + Fraction(1, 2 * n * n))",
        "return kappa(n) * (1 + Fraction(1, n * n))",
    ),
    "inflated_antepenultimate_floor": (
        "return antepenultimate_base_permanent(n) * (1 + Fraction(1, 3 * n * n))",
        "return antepenultimate_base_permanent(n) * (1 + Fraction(1, 2 * n * n))",
    ),
}


def run_verifier(path: Path, optimized: bool = False) -> subprocess.CompletedProcess[str]:
    command = [sys.executable]
    if optimized:
        command.append("-O")
    command.extend(["-I", str(path)])
    return subprocess.run(command, check=False, capture_output=True, text=True)


class SubDittertPackageTests(unittest.TestCase):
    def test_ordinary_and_optimized_runs_agree(self) -> None:
        ordinary = run_verifier(VERIFIER)
        optimized = run_verifier(VERIFIER, optimized=True)
        self.assertEqual(ordinary.returncode, 0, ordinary.stderr)
        self.assertEqual(optimized.returncode, 0, optimized.stderr)
        self.assertEqual(ordinary.stdout, optimized.stdout)
        self.assertIn(SUCCESS, ordinary.stdout)
        self.assertIn("PROVED PENULTIMATE FACE MARGINS CERTIFIED", ordinary.stdout)
        self.assertIn("PROVED ANTEPENULTIMATE FACE MARGINS CERTIFIED", ordinary.stdout)
        self.assertIn("CONDITIONAL SUB-DITTERT MARGINS CERTIFIED", ordinary.stdout)

    def test_mutations_are_rejected(self) -> None:
        source = VERIFIER.read_text(encoding="utf-8")
        for name, (original, corrupted) in MUTATIONS.items():
            with self.subTest(mutation=name):
                self.assertIn(original, source)
                with tempfile.TemporaryDirectory() as temporary_directory:
                    candidate = Path(temporary_directory) / VERIFIER.name
                    candidate.write_text(
                        source.replace(original, corrupted, 1), encoding="utf-8"
                    )
                    result = run_verifier(candidate)
                self.assertNotEqual(result.returncode, 0)
                self.assertNotIn(SUCCESS, result.stdout)


if __name__ == "__main__":
    unittest.main(verbosity=2)
