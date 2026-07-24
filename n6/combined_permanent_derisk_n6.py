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

Because every cut turns out OPEN, the program proves each verdict by exhibiting
a single WITNESS placement whose min permanent is below the threshold (early
exit); that reported value is one witness, NOT the minimum over all placements,
so transpose-equivalent cuts may report different witnesses.  A rigorous FLOOR
(the exact staircase value or 2/125) guards against a false close.

The worst-placement caveat is essential.  A ``u x v`` block can already contain
one (or, when ``u>=2`` and ``v>=2``, both) of the two independent zeros, and a
single zero column can contain at most one of them (they need distinct
columns).  So only the zeros that CANNOT be absorbed are guaranteed to add new
constraints; adding two free zeros unconditionally minimizes over a strictly
smaller face and overstates the bound.

This is a NUMERICAL diagnostic (SLSQP permanent minimization with an analytic
gradient), not a proof.  A cut only "closes" here if the guaranteed bound
exceeds the threshold, and even then it still needs an exact minimum-permanent
reduction (in the style of ``verify_dittert_n8.two_zero_permanent_polynomial``)
before it counts.

Findings (after correct absorption handling): NO open cut closes via the
combined bound.  The corner proper cut ``(1,1,4)`` is closed separately and
rigorously by ``per(B) >= 2/125`` alone (see ``diagnose_cut_scoreboard_n6.py``);
the earlier "closures" of ``(1,2,3),(2,1,3)`` and support ``z=2`` were artifacts
of adding two guaranteed-outside zeros. The small-``k`` proper cuts need a
different argument (folding the ``k=1`` cuts into the marginal large-line bound,
and/or a stronger deficit bound than ``c_{u,v} s^2``).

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
    amat = np.zeros((2 * N, nv))
    for k, (i, j) in enumerate(allowed):
        amat[i, k] = 1.0; amat[N + j, k] = 1.0
    bvec = np.ones(2 * N)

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
        if abs(amat @ res.x - bvec).max() < 1e-7 and res.x.min() > -1e-7:
            best = min(best, pg(res.x)[0])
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


L_FLOAT = 2 / 125  # the two-zero bound per(B) >= 2/125 (always valid)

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


def combined_bound(fixed_zeros, need, floor, starts=14):
    """Decide whether the combined bound can close a cut, and return evidence.

    ``floor`` is a RIGOROUS lower bound on the guaranteed minimum permanent (the
    max of the cut's own exact staircase value and 2/125).  If ``floor >= need``
    the cut closes and we return ("floor", floor).  Otherwise we search over
    every placement of the two inherited independent zeros -- min permanent of
    ``fixed_zeros`` union those two zeros -- and early-exit as soon as one drops
    below ``need``, returning ("witness", value): a SINGLE placement below the
    threshold, which is proof the cut stays OPEN (it is not the minimum over all
    placements).  Candidates are ordered smallest-pattern-first so the strongest
    permanent-reducing placements, where any witness lives, are checked first.
    If no placement drops below ``need`` we return (None, "inconclusive", best):
    this is a finite-start non-convex SLSQP search, so the absence of a witness
    does NOT prove that every placement's true minimum exceeds ``need``.  Only
    the exact-floor branch can certify a closure."""
    if floor >= need:
        return True, "floor", floor
    fixed = frozenset(fixed_zeros)
    candidates = sorted(
        {fixed | {z1, z2} for z1, z2 in INHERITED_PAIRS},
        key=lambda pat: (len(pat), -sum(_centrality(c) for c in pat - fixed)),
    )
    best = float("inf")
    for pattern in candidates:
        p = min_permanent(pattern, starts=starts)
        if p <= 5e-3:                          # decomposable placement: skip
            continue
        best = min(best, p)
        if best < need:                        # witness: the cut stays OPEN
            return False, "witness", best
    # Numerical search found no sub-threshold placement -- NOT a proof of
    # closure (SLSQP is heuristic; best may even be +inf if nothing converged).
    return None, "inconclusive", best


_VERDICT = {True: "CLOSES", False: "open", None: "inconcl."}


def proper_report():
    print("PROPER CUTS  (sharp bound K(s)=nu(1-s/k)^6 - gamma + c_uv s^2 > 0)")
    print("open verdicts are proved by a single witness placement below 'need';")
    print("that value is a witness (per(B) of one placement), not the minimum.")
    print(f"{'(u,v,k)':>9} {'nu':>8} {'need':>8} {'value':>8} {'kind':>10} {'verdict':>9}")
    for u in range(1, N):
        for v in range(1, N - u):
            k = N - u - v
            g = lambda m: exact.gamma(m) if m > 1 else 1  # noqa: E731
            nu = float(g(N - u) * g(N - v) / g(k))
            need = proper_threshold(u, v, k)
            brows, bcols = range(N - u, N), range(N - v, N)
            block = frozenset((i, j) for i in brows for j in bcols)
            closes, kind, value = combined_bound(block, need, max(nu, L_FLOAT))
            print(f"{f'({u},{v},{k})':>9} {nu:>8.5f} {need:>8.5f} {value:>8.5f} "
                  f"{kind:>10} {_VERDICT[closes]:>9}")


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


def support_report():
    print(f"\nSUPPORT CUTS  (threshold on valid domain [{A_Q},3/50])")
    print(f"{'z':>3} {'need':>8} {'M_z':>8} {'value':>8} {'kind':>10} {'verdict':>9}")
    g = lambda m: exact.gamma(m) if m > 1 else 1  # noqa: E731
    for z in (1, 2):
        need = support_threshold(z)
        column = frozenset((i, 0) for i in range(z))
        # exact staircase lower bound for a z x 1 zero block (Hwang), not a
        # numeric permanent -- a numeric floor can overstate and falsely close.
        m_z = float(max(Fraction(2, 125),
                        g(N - z) * g(N - 1) / g(N - z - 1)))
        closes, kind, value = combined_bound(column, need, m_z)
        print(f"{z:>3} {need:>8.5f} {m_z:>8.5f} {value:>8.5f} {kind:>10} "
              f"{_VERDICT[closes]:>9}")


def main():
    print(f"n=6 gamma={GAMMA_F:.7g}  (numerical de-risk, not a proof)\n")
    proper_report()
    support_report()
    print("\nWith correct absorption handling, no open cut closes via the")
    print("combined bound. (1,1,4) is closed separately by per(B)>=2/125 alone.")


if __name__ == "__main__":
    main()
