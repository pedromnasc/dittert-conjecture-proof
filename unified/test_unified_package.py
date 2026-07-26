#!/usr/bin/env python3
"""Integration and mutation tests for the unified exact checker."""

from __future__ import annotations

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERIFIER = HERE / "verify_unified_reductions.py"
SUCCESS = "UNIFIED REDUCTIONS CERTIFIED"

# Each mutation weakens one load-bearing ingredient of the reusable scaling
# architecture.  The verifier must reject every one of them.
MUTATIONS: dict[str, tuple[str, str]] = {
    "inflated_face_bound": (
        "return kappa(n) * (1 + Fraction(1, 2 * n * n))",
        "return kappa(n) * Fraction(11, 10)",
    ),
    "permanent_floor_without_the_face_bound": (
        "return max(staircase_permanent(n, a, b), face_lower_bound(n))",
        "return staircase_permanent(n, a, b)",
    ),
    "crude_quadratic_remainder": (
        "return ((1 - bound) ** n - 1 + n * bound) / (bound * bound)",
        "return Fraction(comb(n, 2)) * (1 - bound) ** (n - 2)",
    ),
    "inflated_marginal_deficit": (
        "coefficient *= 1 + (1 - gamma(n)) ** 2",
        "coefficient *= 3",
    ),
    "high_range_without_one_zero_gap": (
        "marginal_11 = bernoulli_margin(11, 10, 0, kappa(11))",
        "marginal_11 = bernoulli_margin(11, 10, 0, gamma(11))",
    ),
}


def run_verifier(path: Path, optimized: bool = False) -> subprocess.CompletedProcess[str]:
    command = [sys.executable]
    if optimized:
        command.append("-O")
    command.extend(["-I", str(path)])
    return subprocess.run(command, check=False, capture_output=True, text=True)


class UnifiedPackageTests(unittest.TestCase):
    def test_ordinary_and_optimized_runs_agree(self) -> None:
        ordinary = run_verifier(VERIFIER)
        optimized = run_verifier(VERIFIER, optimized=True)
        self.assertEqual(ordinary.returncode, 0, ordinary.stderr)
        self.assertEqual(optimized.returncode, 0, optimized.stderr)
        self.assertEqual(ordinary.stdout, optimized.stdout)
        self.assertIn(SUCCESS, ordinary.stdout)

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
