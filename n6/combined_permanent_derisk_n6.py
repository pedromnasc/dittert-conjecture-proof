#!/usr/bin/env python3
"""Numerically de-risk the combined minimum-permanent lever for the open n=6
boundary cuts.

The audited n=8 proof bounds ``per(B)`` from below by the staircase barycenter
of the *cut's own* zero block (``nu`` for proper cuts, ``M_z`` for support
cuts).  But the dominated doubly stochastic ``B`` always inherits the two
independent zeros of ``A``.  This program measures, for each OPEN n=6 cut,

  * threshold   : the ``per(B)`` lower bound that would just close the cut, and
  * a verdict    : whether the guaranteed minimum permanent -- the minimum over
                  every placement of the inherited zeros -- can reach it.

For cuts whose sampled threshold exceeds the rigorous floor, the program seeks
a single WITNESS placement whose numerical permanent is below the threshold
(early exit); that reported value is one witness, NOT the minimum over all
placements, so transpose-equivalent cuts may report different witnesses.  The
search is numerical evidence only.  If the rigorous FLOOR (the exact staircase
value or 2/125) exceeds the sampled threshold, the result is still
INCONCLUSIVE: finite sampling does not certify a threshold on a continuous
interval.

The worst-placement caveat is essential.  A ``u x v`` block can already contain
one (or, when ``u>=2`` and ``v>=2``, both) of the two independent zeros, and a
single zero column can contain at most one of them (they need distinct
columns).  So only the zeros that CANNOT be absorbed are guaranteed to add new
constraints; adding two free zeros unconditionally minimizes over a strictly
smaller face and overstates the bound.  In a support case, ``z`` is also the
EXACT number of zeros in the distinguished column.  An inherited zero may lie
there only when it coincides with one of those fixed ``z`` zeros; otherwise the
placement belongs to a different support case.

This is a NUMERICAL diagnostic (sampled thresholds and SLSQP permanent
minimization with an analytic gradient), not a proof.  It never certifies a cut
as closed.  Any promising floor/threshold comparison still needs an exact
continuous threshold certificate and an exact minimum-permanent reduction (in
the style of ``verify_dittert_n8.two_zero_permanent_polynomial``).

Findings (after correct absorption handling): the diagnostic finds no numerical
improvement that resolves an open cut.  The corner proper cut ``(1,1,4)`` is
closed separately and rigorously by ``per(B) >= 2/125`` together with the exact
sharp-K check (see ``diagnose_cut_scoreboard_n6.py``); the earlier reported
"closures" of ``(1,2,3),(2,1,3)`` and support ``z=2`` were artifacts of adding
two guaranteed-outside zeros. The small-``k`` proper cuts need a different
argument (folding the ``k=1`` cuts into the marginal large-line bound, and/or a
stronger deficit bound than ``c_{u,v} s^2``).

Run with the discovery venv (numpy + scipy)::

    python n6/combined_permanent_derisk_n6.py
"""
from __future__ import annotations

import itertools
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy import optimize

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "n8"))
import verify_dittert_n8 as exact  # noqa: E402

N = 6
GAMMA = exact.gamma(N)
GAMMA_F = float(GAMMA)
L = Fraction(2, 125)
RISK_L, RISK_R = Fraction(1, 125), Fraction(3, 50)
SUBSET_C = {1: 0.5, 2: 0.35, 3: 0.32, 4: 0.35, 5: 0.5}
PERM = np.array(list(itertools.permutations(range(N))), dtype=np.int64)
PCOLS = np.arange(N)


# --------------------------------------------------------------------------- #
# minimum permanent over a Birkhoff face with a prescribed zero set (numeric)
# --------------------------------------------------------------------------- #
def _per_grad(D):
    sel = D[PCOLS[None, :], PERM]
    pre = np.ones_like(sel); suf = np.ones_like(sel)
    pre[:, 1:] = np.cumprod(sel[:, :-1], 1)
    suf[:, :-1] = np.cumprod(sel[:, :0:-1], 1)[:, ::-1]
    cof = pre * suf
    grad = np.empty((N, N))
    for r in range(N):                         # bincount scatter (fast)
        grad[r] = np.bincount(PERM[:, r], weights=cof[:, r], minlength=N)
    return float(np.prod(sel, 1).sum()), grad


def min_permanent(zeros, starts=8, seed=7):
    allowed = [(i, j) for i in range(N) for j in range(N) if (i, j) not in zeros]
    aidx = np.array(allowed); nv = len(allowed)
    # The 2N doubly stochastic equations are rank-deficient: the row totals and
    # the column totals are both the grand total, so one equation is redundant.
    # Feeding all 2N to SLSQP leaves it a singular equality subproblem.  Drop the
    # last column-sum equation (it is implied by the N row sums and the other
    # N-1 column sums), giving a full-rank 2N-1 system.
    n_eq = 2 * N - 1
    amat = np.zeros((n_eq, nv))
    for k, (i, j) in enumerate(allowed):
        amat[i, k] = 1.0
        if j < N - 1:
            amat[N + j, k] = 1.0
    bvec = np.ones(n_eq)

    def pg(x):
        D = np.zeros((N, N)); D[aidx[:, 0], aidx[:, 1]] = x
        p, g = _per_grad(D)
        return p, g[aidx[:, 0], aidx[:, 1]]

    cons = {"type": "eq", "fun": lambda x: amat @ x - bvec, "jac": lambda x: amat}
    rng = np.random.default_rng(seed); best = np.inf
    for _ in range(starts):
        M = np.zeros((N, N)); M[aidx[:, 0], aidx[:, 1]] = rng.random(nv) + 1e-2
        for _ in range(80):
            M /= M.sum(1, keepdims=True); M /= M.sum(0, keepdims=True)
        res = optimize.minimize(
            lambda x: pg(x)[0], M[aidx[:, 0], aidx[:, 1]], jac=lambda x: pg(x)[1],
            method="SLSQP", bounds=[(0, 1)] * nv, constraints=cons,
            options={"ftol": 1e-12, "maxiter": 200})
        if not res.success:                    # reject unconverged/failed solves
            continue
        D = np.zeros((N, N)); D[aidx[:, 0], aidx[:, 1]] = res.x
        # Verify FULL double stochasticity on the reconstructed matrix -- both
        # row and column sums, including the dropped equation -- and non-
        # negativity, before accepting the value.
        if (res.x.min() > -1e-9
                and abs(D.sum(1) - 1).max() < 1e-8
                and abs(D.sum(0) - 1).max() < 1e-8):
            best = min(best, _per_grad(D)[0])
    return best


# --------------------------------------------------------------------------- #
# proper cuts
# --------------------------------------------------------------------------- #
def proper_threshold(u, v, k):
    c_uv = SUBSET_C[u] * SUBSET_C[v] / (SUBSET_C[u] + SUBSET_C[v])
    s_max = (GAMMA_F / c_uv) ** 0.5
    ss = np.linspace(0, s_max, 3000)
    lo, hi = 0.0, 0.1
    for _ in range(70):
        mid = (lo + hi) / 2
        if (mid * (1 - ss / k) ** N - GAMMA_F + c_uv * ss * ss).min() > 0:
            hi = mid
        else:
            lo = mid
    return hi


# All placements of the two inherited zeros: distinct rows AND distinct columns
# (independence), anywhere in the grid.  This automatically covers every
# absorption case -- a zero landing inside the cut pattern simply adds nothing.
_CENTER = (N - 1) / 2


def _centrality(cell):
    return -abs(cell[0] - _CENTER) - abs(cell[1] - _CENTER)


INHERITED_PAIRS = [
    (a, b)
    for a, b in itertools.combinations(
        [(i, j) for i in range(N) for j in range(N)], 2)
    if a[0] != b[0] and a[1] != b[1]
]


def combined_bound(
    fixed_zeros, need, floor: Fraction, starts=14, inherited_pairs=None
):
    """Numerically test the combined bound and return conservative evidence.

    ``floor`` is a RIGOROUS lower bound on the guaranteed minimum permanent (the
    max of the cut's own exact staircase value and 2/125).  ``need`` is only a
    sampled estimate of the continuous threshold.  Therefore ``floor >= need``
    is promising but cannot certify closure; return an inconclusive
    sampled-floor comparison.  Otherwise search over the supplied placements of
    the two inherited independent zeros (all placements by default) -- min
    permanent of ``fixed_zeros`` union those two zeros -- and early-exit as soon
    as one numerical value drops below ``need``.  The result is a SINGLE
    numerical witness, not the minimum over placements and not an exact proof.
    Candidates are ordered
    smallest-pattern-first so the strongest permanent-reducing placements,
    where any witness lives, are checked first.  If no placement drops below
    ``need``, return inconclusive: finite-start non-convex SLSQP supplies no
    global lower bound."""
    if not isinstance(floor, Fraction):
        raise TypeError("floor must remain an exact Fraction")
    if float(floor) >= need:
        return None, "sampled-floor", float(floor)
    fixed = frozenset(fixed_zeros)
    pairs = INHERITED_PAIRS if inherited_pairs is None else inherited_pairs
    candidates = sorted(
        {fixed | {z1, z2} for z1, z2 in pairs},
        key=lambda pat: (len(pat), -sum(_centrality(c) for c in pat - fixed)),
    )
    floor_f = float(floor)
    best = float("inf")
    for pattern in candidates:
        p = min_permanent(pattern, starts=starts)
        # ``floor`` is a rigorous lower bound on the min permanent of every
        # superset of the cut's own zeros, so any returned value below it is an
        # optimizer artifact (residual feasibility or non-convergence), not
        # admissible open evidence.  Discard it -- accepting it would let a false
        # sub-floor "witness" report the cut open. (This also drops the
        # decomposable placements, whose permanent is ~0.)  The 1e-7 slack sits
        # above min_permanent's 1e-8 double-stochasticity tolerance so genuine
        # at-floor values are kept while gross artifacts are rejected.
        if p < floor_f - 1e-7:
            continue
        best = min(best, p)
        if best < need:                        # witness: the cut stays OPEN
            return False, "witness", best
    # Numerical search found no admissible sub-threshold placement -- NOT a proof
    # of closure (SLSQP is heuristic; best may even be +inf if nothing converged).
    return None, "inconclusive", best


_VERDICT = {False: "open evid.", None: "inconcl."}


def proper_report():
    print("PROPER CUTS  (sharp bound K(s)=nu(1-s/k)^6 - gamma + c_uv s^2 > 0)")
    print("'need' is sampled; witnesses are numerical evidence, not minima or proofs.")
    print(f"{'(u,v,k)':>9} {'nu':>8} {'need':>8} {'value':>8} "
          f"{'kind':>13} {'verdict':>10}")
    for u in range(1, N):
        for v in range(1, N - u):
            k = N - u - v
            g = lambda m: exact.gamma(m) if m > 1 else 1  # noqa: E731
            nu = g(N - u) * g(N - v) / g(k)
            need = proper_threshold(u, v, k)
            brows, bcols = range(N - u, N), range(N - v, N)
            block = frozenset((i, j) for i in brows for j in bcols)
            closes, kind, value = combined_bound(block, need, max(nu, L))
            print(f"{f'({u},{v},{k})':>9} {float(nu):>8.5f} {need:>8.5f} "
                  f"{value:>8.5f} {kind:>13} {_VERDICT[closes]:>10}")


# --------------------------------------------------------------------------- #
# support cuts (cover the marginal risk band)
# --------------------------------------------------------------------------- #
_E, _H, _T, _EPOW, _Q = exact.support_base_polynomials(N)
_OMA = exact.linear(1, -1)


def _support_gap(case_bound: Fraction, z: int):
    ssz = N - z
    r_num = exact.poly_sub(
        exact.poly_mul(exact.poly_add(
            (2 - GAMMA,), exact.poly_scale(exact.poly_pow(_OMA, N), case_bound)),
            exact.poly_pow(_E, N)),
        exact.poly_mul(exact.poly_add(_E, _H), exact.poly_pow(_T, N - 1)))
    wq = exact.poly_sub(exact.poly_mul(exact.linear(N - 1, 1), _Q),
                        exact.poly_scale(_EPOW, ssz - 1))
    left = exact.poly_scale(exact.poly_mul(exact.poly_pow(_Q, N - 1), r_num), Fraction(z**z))
    right = exact.poly_mul(exact.poly_mul(_OMA, exact.poly_pow(_E, N + (N - 1) * (ssz - 1))),
                           exact.poly_pow(wq, z))
    return exact.poly_sub(left, right)


def support_valid_left():
    """Rational a_q >= the q=1 crossing, with q>1 certified to its right; the
    support-gap derivation is valid only on [a_q, 3/50]."""
    q_minus_one = exact.poly_sub(_Q, _EPOW)
    lo, hi = RISK_L, RISK_R
    for _ in range(80):
        mid = (lo + hi) / 2
        if exact.poly_eval(q_minus_one, mid) > 0:
            hi = mid
        else:
            lo = mid
    scale = 10_000
    a_q = Fraction(-(-(hi * scale).numerator // (hi * scale).denominator), scale)
    if not (a_q >= hi and exact.poly_eval(q_minus_one, a_q) > 0
            and exact.sturm_root_count(q_minus_one, a_q, RISK_R) == 0):
        raise AssertionError("failed to certify the q>1 sub-interval")
    return a_q


A_Q = support_valid_left()


def support_threshold(z):
    # The support gap need only be positive on the VALID domain [a_q, 3/50];
    # evaluating from 1/125 would overstate the threshold.
    xs = [A_Q + (RISK_R - A_Q) * Fraction(i, 400) for i in range(401)]
    lo, hi = 0.0, 0.25
    for _ in range(45):
        mid = (lo + hi) / 2
        gap = _support_gap(Fraction(mid).limit_denominator(10**8), z)
        if min(float(exact.poly_eval(gap, x)) for x in xs) > 0:
            hi = mid
        else:
            lo = mid
    return hi


def support_inherited_pairs(column):
    """Independent inherited-zero pairs compatible with an exact support case.

    ``column`` is the fixed set of exactly ``z`` zeros in distinguished column
    zero.  Any inherited zero in that column must coincide with a fixed zero;
    admitting a new one would silently move the witness to a larger-z case.
    """
    fixed = frozenset(column)
    if not fixed or any(j != 0 for _, j in fixed):
        raise ValueError("support zeros must be a nonempty subset of column 0")
    return [
        pair for pair in INHERITED_PAIRS
        if all(cell[1] != 0 or cell in fixed for cell in pair)
    ]


def support_report():
    print(f"\nSUPPORT CUTS  (sampled threshold on valid domain [{A_Q},3/50])")
    print(f"{'z':>3} {'need':>8} {'M_z':>8} {'value':>8} "
          f"{'kind':>13} {'verdict':>10}")
    g = lambda m: exact.gamma(m) if m > 1 else 1  # noqa: E731
    for z in (1, 2):
        need = support_threshold(z)
        column = frozenset((i, 0) for i in range(z))
        # exact staircase lower bound for a z x 1 zero block (Hwang), not a
        # numeric permanent -- a numeric floor can overstate and falsely close.
        m_z = max(Fraction(2, 125),
                  g(N - z) * g(N - 1) / g(N - z - 1))
        admissible_pairs = support_inherited_pairs(column)
        closes, kind, value = combined_bound(
            column, need, m_z, inherited_pairs=admissible_pairs)
        print(f"{z:>3} {need:>8.5f} {float(m_z):>8.5f} {value:>8.5f} "
              f"{kind:>13} {_VERDICT[closes]:>10}")


def main():
    print(f"n=6 gamma={GAMMA_F:.7g}  (numerical de-risk, not a proof)\n")
    proper_report()
    support_report()
    print("\nThis numerical helper certifies no closures. With correct absorption")
    print("handling it finds no improvement that resolves an open cut.")
    print("(1,1,4) is certified separately by diagnose_cut_scoreboard_n6.py.")


if __name__ == "__main__":
    main()
