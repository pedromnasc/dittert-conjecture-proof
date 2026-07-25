#!/usr/bin/env python3
"""Adversarial and exact-arithmetic tests for the n=6,7 reconstruction."""

from __future__ import annotations

import ast
import contextlib
import importlib
import io
import json
import re
import subprocess
import sys
import unittest
from unittest import mock
from fractions import Fraction as F
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import verify_dittert_n6_n7 as verifier  # noqa: E402


class PolynomialTests(unittest.TestCase):
    def test_sparse_arithmetic_and_exact_evaluation(self) -> None:
        x = verifier.Polynomial.variable(1, 0)
        one = verifier.pconst(1, 1)
        polynomial = (one + x) ** 3
        self.assertEqual(polynomial.degrees(), (3,))
        self.assertEqual(polynomial.evaluate((F(2, 3),)), F(125, 27))

    def test_power_to_bernstein_conversion(self) -> None:
        x = verifier.Polynomial.variable(1, 0)
        polynomial = verifier.pconst(1, 1) + x**2
        tensor = verifier.power_to_bernstein(polynomial)
        self.assertEqual(tensor.shape, (3,))
        self.assertEqual(tensor.data, (F(1), F(1), F(2)))

    def test_de_casteljau_split(self) -> None:
        x = verifier.Polynomial.variable(1, 0)
        tensor = verifier.power_to_bernstein(x**2)
        left, right = verifier.split_tensor_half(tensor, 0)
        self.assertEqual(left.data, (F(0), F(0), F(1, 4)))
        self.assertEqual(right.data, (F(1, 4), F(1, 2), F(1)))

    def test_nonpositive_box_is_rejected(self) -> None:
        tensor = verifier.DenseTensor((2,), (F(-1), F(-1)))
        with self.assertRaises(verifier.VerificationError):
            verifier.certify_positive(tensor, context="deliberately corrupt")


class FormulaAndCompletenessTests(unittest.TestCase):
    def test_upstream_source_is_pinned(self) -> None:
        self.assertEqual(
            verifier.UPSTREAM_COMMIT,
            "56397b70299278b338a286b90361180833dbf983",
        )

    def test_published_family_counts_are_complete(self) -> None:
        self.assertEqual(
            sum(stats.polynomials for stats in verifier.EXPECTED_N6_TWO_SIDED.values()),
            98,
        )
        self.assertEqual(set(verifier.EXPECTED_N7_ALTERNATIVES), {(1, 5), (2, 4), (3, 3)})
        self.assertEqual(set(verifier.EXPECTED_N6_ONE_SIDED_SMALL), {1, 2, 3, 4, 5})

    def test_n7_symbolic_degrees(self) -> None:
        for pair in verifier.EXPECTED_N7_ALTERNATIVES:
            direct, numerator, entropy = verifier.build_n7_single_bridge_polynomials(*pair)
            self.assertEqual(direct.degrees(), (7, 7))
            self.assertEqual(numerator.degrees(), (8, 8))
            self.assertEqual(entropy.degrees(), (23, 23))

    def test_n6_one_sided_large_polynomial_has_removed_zero_factor(self) -> None:
        for b in range(1, 6):
            _, quotient, _ = verifier.build_n6_one_sided_polynomials(b)
            self.assertNotEqual(quotient.evaluate((F(0),)), F(0))

    def test_altered_dimension_six_constant_is_rejected_before_certification(self) -> None:
        original = verifier.GAMMA6
        try:
            verifier.GAMMA6 = original + F(1, 10**9)
            with self.assertRaises(verifier.VerificationError):
                verifier.verify_n6()
        finally:
            verifier.GAMMA6 = original


class ExecutionSafetyTests(unittest.TestCase):
    def test_verifier_contains_no_assert_statement(self) -> None:
        source = (HERE / "verify_dittert_n6_n7.py").read_text(encoding="utf-8")
        tree = ast.parse(source)
        self.assertFalse(any(isinstance(node, ast.Assert) for node in ast.walk(tree)))

    def test_import_is_silent(self) -> None:
        command = [sys.executable, "-B", "-c", "import verify_dittert_n6_n7"]
        completed = subprocess.run(
            command,
            cwd=HERE,
            check=False,
            text=True,
            capture_output=True,
        )
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertEqual(completed.stdout, "")
        self.assertEqual(completed.stderr, "")

    def test_optimized_and_ordinary_n7_results_are_identical(self) -> None:
        base = ["-B", str(HERE / "verify_dittert_n6_n7.py"), "--dimension", "7", "--json"]
        ordinary = subprocess.run(
            [sys.executable, *base],
            cwd=HERE,
            check=True,
            text=True,
            capture_output=True,
        )
        optimized = subprocess.run(
            [sys.executable, "-O", *base],
            cwd=HERE,
            check=True,
            text=True,
            capture_output=True,
        )
        self.assertEqual(json.loads(ordinary.stdout), json.loads(optimized.stdout))

    def test_completion_banner_matches_selected_dimension(self) -> None:
        cases = {
            "6": ({"n6": {}}, "EXACT N=6 RECONSTRUCTION CERTIFIED"),
            "7": ({"n7": {}}, "EXACT N=7 RECONSTRUCTION CERTIFIED"),
            "all": ({"n6": {}, "n7": {}}, "EXACT N=6,7 RECONSTRUCTION CERTIFIED"),
        }
        for selection, (result, expected) in cases.items():
            with self.subTest(selection=selection):
                captured = io.StringIO()
                with (
                    mock.patch.object(verifier, "verify_all", return_value=result),
                    contextlib.redirect_stdout(captured),
                ):
                    verifier.main(["--dimension", selection])
                self.assertEqual(captured.getvalue().splitlines()[-1], expected)

    def test_proof_source_has_no_bare_math_spacing_tokens(self) -> None:
        source = (HERE / "dittert_n6_n7_reconstruction.tex").read_text(encoding="utf-8")
        self.assertEqual(re.findall(r"(?<!\\)\bq?quad\b", source), [])

    def test_module_reload_produces_no_output(self) -> None:
        captured = io.StringIO()
        with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
            importlib.reload(verifier)
        self.assertEqual(captured.getvalue(), "")


if __name__ == "__main__":
    unittest.main(verbosity=2)
