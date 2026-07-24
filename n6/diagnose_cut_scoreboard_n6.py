#!/usr/bin/env python3
"""Exact scoreboard of the boundary-cut architecture for ``n=6``.

The audited ``n=8`` proof excludes every boundary maximizer of ``Phi`` by
classifying the maximal Li scaling into *whole*, *marginal*, and *proper*
tight cuts and killing each with an exact univariate inequality (Sturm root
counts and Bernstein coefficients).  This program applies that same
classification to ``n=6`` and reports the **exact margin of every cut**, so the
gaps that keep ``n=6`` open are explicit and individually trackable.

It is a diagnostic, not a proof.  Only exact rational arithmetic feeds the
PASS/OPEN decisions; no floating-point value is used in a decision.  A negative
margin means the corresponding ``n=8`` bound does *not* close that cut at
``n=6``.

Reuses the exact univariate/Sturm/Bernstein machinery of the audited ``n=8``
package.  Run with the discovery venv, e.g.::

    python n6/diagnose_cut_scoreboard_n6.py
"""
from __future__ import annotations

import sys
from fractions import Fraction
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "n8"))
import verify_dittert_n8 as exact  # noqa: E402

N = 6
M = N - 2
GAMMA = exact.gamma(N)                       # 5/324
TWO_ZERO_L = Fraction(2, 125)                # per(B) lower bound on the face
# Marginal safe interval endpoints (from explore_li_scaling_n6.py):
STRENGTHENED_SAFE_RIGHT = Fraction(1, 125)   # basic gives 1/200; strengthened 1/125
RISK_LEFT = STRENGTHENED_SAFE_RIGHT
RISK_RIGHT = Fraction(3, 50)
FEASIBLE_RIGHT = Fraction(11, 100)
# n=6 subset-deficit constants  1 - F_d(x) >= c_d x^2  on [-1/4, 1/4]:
SUBSET_C = {1: Fraction(1, 2), 2: Fraction(7, 20), 3: Fraction(8, 25),
            4: Fraction(7, 20), 5: Fraction(1, 2)}
SUBSET_RADIUS = Fraction(1, 4)


def line(tag: str, verdict: str, detail: str) -> None:
    mark = {
        "PASS": "  ok ",
        "OPEN": ">>OPEN",
        "INCONCLUSIVE": "  ?? ",
        "INFO": "  -- ",
    }[verdict]
    print(f"{mark} {tag:<34} {detail}")


def rational_upper_sqrt(value: Fraction, denom: int = 10_000) -> Fraction:
    """Smallest ``k/denom`` whose square is >= ``value`` (exact)."""
    target = value.numerator * denom * denom
    root = isqrt(target // value.denominator)
    while Fraction(root * root, 1) < Fraction(target, value.denominator):
        root += 1
    result = Fraction(root, denom)
    assert result * result >= value
    return result


def gamma_ext(m: int) -> Fraction:
    return Fraction(1) if m <= 1 else exact.gamma(m)


def exact_negative_witness(poly, lo: Fraction, hi: Fraction, samples: int = 800):
    """Return an exact rational point (x, poly(x)) with poly(x) < 0 found on a
    grid of [lo, hi], or None.  An exact negative value is a rigorous witness
    that the polynomial is negative somewhere -- unlike a Bernstein lower bound,
    which only fails to certify positivity and need not be attained."""
    best = None
    for i in range(samples + 1):
        x = lo + (hi - lo) * Fraction(i, samples)
        value = exact.poly_eval(poly, x)
        if value < 0 and (best is None or value < best[1]):
            best = (x, value)
    return best


# --------------------------------------------------------------------------- #
# 1. two independent zeroes: symmetric doubly stochastic face (EXACT, closed)
# --------------------------------------------------------------------------- #
def two_zero_block() -> bool:
    permanent = exact.two_zero_permanent_polynomial(N)
    left = Fraction(M - 2, M * M)
    right = Fraction(1, M)
    difference = exact.poly_sub(permanent, (TWO_ZERO_L,))
    roots = exact.sturm_root_count(difference, left, right)
    ends_ok = (exact.poly_eval(difference, left) > 0
               and exact.poly_eval(difference, right) > 0)
    gap = TWO_ZERO_L - GAMMA
    ok = roots == 0 and ends_ok and gap > 0
    line("two-zero permanent gap", "PASS" if ok else "OPEN",
         f"Sturm roots(P-L)={roots} on [{left},{right}], "
         f"L-gamma={gap} ~ {float(gap):.3g}")
    return ok


# --------------------------------------------------------------------------- #
# 2. marginal cut: safe outside a risk interval (EXACT); the interior is
#    handed to the support cuts.
# --------------------------------------------------------------------------- #
def strengthened_marginal_numerator(deficit_minus_gamma, common):
    one_minus_a = exact.linear(1, -1)
    q_minus_two = exact.linear(N - 3, -N)
    return exact.trim(exact.poly_add(
        exact.poly_mul(q_minus_two, deficit_minus_gamma),
        exact.poly_add(
            exact.poly_scale(common, -2 * GAMMA),
            exact.poly_scale(
                exact.poly_mul(exact.poly_pow(one_minus_a, N), common),
                (N - 1) * TWO_ZERO_L))))


def marginal_block() -> bool:
    contradiction, deficit_minus_gamma, common = exact.marginal_numerator(
        N, TWO_ZERO_L)
    strengthened = strengthened_marginal_numerator(deficit_minus_gamma, common)
    right_roots = exact.sturm_root_count(contradiction, RISK_RIGHT, FEASIBLE_RIGHT)
    left_roots = exact.sturm_root_count(strengthened, Fraction(0), RISK_LEFT)
    left_ends = (exact.poly_eval(strengthened, Fraction(0)) > 0
                 and exact.poly_eval(strengthened, RISK_LEFT) > 0)
    right_ends = (exact.poly_eval(contradiction, RISK_RIGHT) > 0
                  and exact.poly_eval(contradiction, FEASIBLE_RIGHT) > 0)
    # The contradiction polynomial only handles a <= FEASIBLE_RIGHT.  The
    # marginal feasibility reduction excludes every larger a only after
    # checking D(FEASIBLE_RIGHT) > gamma.  Its rational expression also
    # requires the cleared denominator 1-(2-gamma)a (and hence ``common``) to
    # be positive.  Keep these premises in the executable PASS gate.
    denominator = exact.linear(1, -(2 - GAMMA))
    denominator_right = exact.poly_eval(denominator, FEASIBLE_RIGHT)
    common_right = exact.poly_eval(common, FEASIBLE_RIGHT)
    deficit_margin_num = exact.poly_eval(deficit_minus_gamma, FEASIBLE_RIGHT)
    feasibility_ok = (denominator_right > 0 and common_right > 0
                      and deficit_margin_num > 0)
    ok = (right_roots == 0 and left_roots == 0 and left_ends and right_ends
          and feasibility_ok)
    deficit_margin = (deficit_margin_num / common_right
                      if common_right != 0 else None)
    deficit_detail = (f"{float(deficit_margin):+.4g}"
                      if deficit_margin is not None else "undefined")
    line("marginal cut (outside risk)", "PASS" if ok else "OPEN",
         f"safe on [0,{RISK_LEFT}] u [{RISK_RIGHT},{FEASIBLE_RIGHT}], "
         f"roots={left_roots},{right_roots}; "
         f"exact denom(right)={float(denominator_right):+.4g}; "
         f"exact D(right)-gamma={deficit_detail}")
    line("  -> marginal RISK interval", "INFO",
         f"[{RISK_LEFT},{RISK_RIGHT}] must be covered by support cuts below")
    return ok


# --------------------------------------------------------------------------- #
# 3. support cuts (the large-column bound that covers the marginal risk band)
#
# The large-column derivation is only valid where q(a) > 1: that is what caps
# every non-distinguished row sum below one, excludes a full-support column,
# and makes U_z a valid product upper bound (n=8 proof, eq. row-cap).  For n=6,
# q(1/125)-1 < 0, so q > 1 holds only on a strict sub-interval [a_q, 3/50];
# the remaining band [1/125, a_q] is NOT covered by this argument.
# --------------------------------------------------------------------------- #
def q_validity_bracket() -> tuple[Fraction, Fraction]:
    """Tight rational bracket (a_lo, a_hi) around the single q=1 crossing:
    q<1 certified on [1/125, a_lo] (support argument invalid there) and q>1
    certified on [a_hi, 3/50] (support argument valid there).  The crossing lies
    in the small open interval (a_lo, a_hi)."""
    _, _, _, e_power, q_numerator = exact.support_base_polynomials(N)
    q_minus_one = exact.poly_sub(q_numerator, e_power)
    crossings = exact.sturm_root_count(q_minus_one, RISK_LEFT, RISK_RIGHT)
    if crossings != 1:
        raise AssertionError(f"expected one q=1 crossing, found {crossings}")
    lo, hi = RISK_LEFT, RISK_RIGHT
    for _ in range(80):
        mid = (lo + hi) / 2
        if exact.poly_eval(q_minus_one, mid) > 0:
            hi = mid
        else:
            lo = mid
    scale = 10_000
    a_lo = Fraction((lo * scale).numerator // (lo * scale).denominator, scale)
    a_hi = Fraction(-(-(hi * scale).numerator // (hi * scale).denominator), scale)
    # q<1 (poly<0) on [1/125, a_lo]; q>1 (poly>0) on [a_hi, 3/50].
    if not (a_lo <= lo and exact.poly_eval(q_minus_one, a_lo) < 0
            and exact.sturm_root_count(q_minus_one, RISK_LEFT, a_lo) == 0):
        raise AssertionError("failed to certify the q<1 sub-interval")
    if not (a_hi >= hi and exact.poly_eval(q_minus_one, a_hi) > 0
            and exact.sturm_root_count(q_minus_one, a_hi, RISK_RIGHT) == 0):
        raise AssertionError("failed to certify the q>1 sub-interval")
    return a_lo, a_hi


def support_block() -> bool:
    e_value, h_numerator, t_value, e_power, q_numerator = (
        exact.support_base_polynomials(N))
    one_minus_a = exact.linear(1, -1)
    a_lo, a_q = q_validity_bracket()
    line("support domain q>1", "OPEN",
         f"valid on [{a_q}~{float(a_q):.4f}, {RISK_RIGHT}]; "
         f"[{RISK_LEFT}, {a_q}) is UNCOVERED (q<1 through {a_lo}; "
         f"crossing bracket ({a_lo}, {a_q}) untested)")
    all_ok = False  # the uncovered band alone leaves the marginal cut open
    for zero_count in range(1, N - 1):
        support_size = N - zero_count
        staircase = (gamma_ext(N - zero_count) * gamma_ext(N - 1)
                     / gamma_ext(N - zero_count - 1))
        case_bound = max(TWO_ZERO_L, staircase)
        r_numerator = exact.poly_sub(
            exact.poly_mul(
                exact.poly_add((2 - GAMMA,),
                               exact.poly_scale(exact.poly_pow(one_minus_a, N),
                                                case_bound)),
                exact.poly_pow(e_value, N)),
            exact.poly_mul(exact.poly_add(e_value, h_numerator),
                           exact.poly_pow(t_value, N - 1)))
        weighted_q = exact.poly_sub(
            exact.poly_mul(exact.linear(N - 1, 1), q_numerator),
            exact.poly_scale(e_power, support_size - 1))
        left_side = exact.poly_scale(
            exact.poly_mul(exact.poly_pow(q_numerator, N - 1), r_numerator),
            Fraction(zero_count**zero_count))
        right_side = exact.poly_mul(
            exact.poly_mul(one_minus_a,
                           exact.poly_pow(e_value, N + (N - 1) * (support_size - 1))),
            exact.poly_pow(weighted_q, zero_count))
        gap = exact.poly_sub(left_side, right_side)
        # Bernstein enclosure over the VALID domain [a_q, RISK_RIGHT] only.
        splits = 8
        coeffs = []
        for i in range(splits):
            coeffs += exact.power_to_bernstein(
                gap, a_q + (RISK_RIGHT - a_q) * Fraction(i, splits),
                a_q + (RISK_RIGHT - a_q) * Fraction(i + 1, splits))
        bmin = min(coeffs)
        tag = f"support cut z={zero_count} (M={case_bound}) on [a_q,{RISK_RIGHT}]"
        if bmin > 0:
            line(tag, "PASS", f"Bernstein-min={float(bmin):+.4g}")
            continue
        # Bernstein failure alone does not prove the gap negative: exhibit an
        # exact rational a* with gap(a*) < 0.
        witness = exact_negative_witness(gap, a_q, RISK_RIGHT)
        if witness is not None:
            line(tag, "OPEN",
                 f"exact witness gap({witness[0]})={float(witness[1]):+.3g} < 0")
        else:
            line(tag, "INCONCLUSIVE",
                 f"Bernstein-min={float(bmin):+.4g} (no exact witness; inconclusive)")
    return all_ok


# --------------------------------------------------------------------------- #
# 4. subset-deficit constants (input to the proper-cut sharp bound)
# --------------------------------------------------------------------------- #
def subset_block() -> bool:
    all_ok = True
    square = exact.monomial(2)
    for d, constant in SUBSET_C.items():
        product = exact.subset_product_polynomial(N, d)
        difference = exact.poly_sub(
            exact.poly_sub((Fraction(1),), product),
            exact.poly_scale(square, constant))
        quotient, remainder = exact.poly_divmod(difference, square)
        coeffs = exact.power_to_bernstein(quotient, -SUBSET_RADIUS, SUBSET_RADIUS)
        # Localization premise for the sharp K bound: R,C >= 1-gamma confine the
        # subset deviation to (-1/4, 1/4) only if 1 - F_d(+-1/4) > gamma there,
        # so that 1 - F_d(x) >= c_d x^2 actually applies (n=8 proof does the
        # analogous endpoint check).  Without it the K bound has an unchecked
        # premise, so it gates the subset PASS (and hence proper cut (1,1,4)).
        localize = min(1 - exact.poly_eval(product, e) - GAMMA
                       for e in (-SUBSET_RADIUS, SUBSET_RADIUS))
        ok = remainder == (0,) and min(coeffs) > 0 and localize > 0
        all_ok &= ok
        line(f"subset-deficit d={d} (c={constant})", "PASS" if ok else "OPEN",
             f"Bernstein-min={float(min(coeffs)):+.4g}  "
             f"localize(1-F_d(±1/4)-gamma)={float(localize):+.4g}")
    return all_ok


# --------------------------------------------------------------------------- #
# 5. proper cuts: crude eta bound AND sharp K bound (both OPEN at n=6)
# --------------------------------------------------------------------------- #
def proper_block() -> bool:
    all_ok = True
    for u in range(1, N):
        for v in range(1, N - u):
            k = N - u - v
            nu = gamma_ext(N - u) * gamma_ext(N - v) / gamma_ext(k)
            # B lies on the two-zero face, so per(B) >= max(nu, 2/125); the n=8
            # proof never needed this because there nu > L on every sharp cut.
            perm_bound = max(nu, TWO_ZERO_L)
            c_uv = SUBSET_C[u] * SUBSET_C[v] / (SUBSET_C[u] + SUBSET_C[v])
            eta = nu - GAMMA - Fraction(N**3, 4 * k * k) * nu * nu / (1 - GAMMA)
            # sharp bound K(s) = perm_bound (1 - s/k)^N - gamma + c_uv s^2
            s_max = rational_upper_sqrt(GAMMA / c_uv)
            K = exact.poly_add(
                exact.poly_scale(
                    exact.poly_pow(exact.linear(1, Fraction(-1, k)), N), perm_bound),
                exact.poly_add((-GAMMA,), (Fraction(0), Fraction(0), c_uv)))
            splits = 8
            coeffs = []
            for i in range(splits):
                coeffs += exact.power_to_bernstein(
                    K, s_max * Fraction(i, splits), s_max * Fraction(i + 1, splits))
            k_min = min(coeffs)
            note = "" if perm_bound == nu else f"  [uses per(B)>=2/125>{float(nu):.5f}]"
            if eta > 0 or k_min > 0:
                # PASS: eta>0 is an exact inequality; k_min>0 (Bernstein lower
                # bound) rigorously certifies K > 0 on [0, s_max].
                line(f"proper cut (u,v,k)=({u},{v},{k})", "PASS",
                     f"eta={float(eta):+.3g}  K Bernstein-min={float(k_min):+.3g}{note}")
                continue
            # Bernstein failed to certify positivity; that alone does NOT prove
            # the bound fails.  Exhibit an exact rational s* with K(s*) < 0.
            witness = exact_negative_witness(K, Fraction(0), s_max)
            all_ok = False
            if witness is not None:
                line(f"proper cut (u,v,k)=({u},{v},{k})", "OPEN",
                     f"exact witness K({witness[0]})={float(witness[1]):+.3g} < 0{note}")
            else:
                line(f"proper cut (u,v,k)=({u},{v},{k})", "INCONCLUSIVE",
                     f"K Bernstein-min={float(k_min):+.3g} (no exact witness; "
                     f"Bernstein certificate inconclusive){note}")
    return all_ok


def main() -> None:
    print(f"Dittert n=6 boundary-cut scoreboard   gamma_6={GAMMA} "
          f"~ {float(GAMMA):.10g}")
    print("(exact rational decisions; OPEN has an exact negative witness; "
          "?? means certificate inconclusive)\n")
    # Call every block (each prints its detail lines), then aggregate.  The
    # marginal case is concluded only if BOTH the outside-risk check and the
    # risk-band support cuts succeed; marginal_block() proves only the intervals
    # outside the risk band and delegates the interior to support_block().  So
    # the marginal case as a whole is closed only when both pass -- reporting the
    # outside-risk check alone under CLOSED would misstate the unresolved case.
    two_zero = two_zero_block()
    marginal_outside = marginal_block()
    support = support_block()
    subset = subset_block()
    proper = proper_block()
    results = {
        "two-zero (symmetric face)": two_zero,
        "marginal cut (incl. risk band)": marginal_outside and support,
        "subset constants": subset,
        "proper cuts": proper,
    }
    print()
    closed = [name for name, ok in results.items() if ok]
    stuck = [name for name, ok in results.items() if not ok]
    print("CLOSED :", ", ".join(closed) if closed else "(none)")
    print("OPEN   :", ", ".join(stuck) if stuck else "(none)")
    if stuck:
        print("\nn=6 is NOT proved: the boundary-cut architecture has open cuts.")
    else:
        print("\nAll boundary cuts closed (subject to an exact end-to-end verifier).")


if __name__ == "__main__":
    main()
