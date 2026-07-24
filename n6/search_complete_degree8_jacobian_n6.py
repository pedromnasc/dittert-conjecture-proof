#!/usr/bin/env python3
"""Degree-eight Jacobian search seeded and priced by the complete degree-six cone.

This discovery program searches for a stationary-support certificate

    15116544 S^2 G6
      = S^2 H6 + sum_k lambda_k J_k + R,

where ``H6`` belongs to the complete parity-matched degree-six SOS cone from
``search_complete_degree6_n6.py``; the complete 18-dimensional invariant
linear-multiplier KKT space vanishes at every support-stationary point; the
141 audited degree-two-multiplier derivative columns are nonnegative there;
one support-tangent Hessian PSD block supplies the second-order necessary
conditions for a local maximum;
and ``R`` has positive coefficients. It improves on
``search_degree8_jacobian_sos_n6.py``, which lifts and prices only the
degree-four-multiplier/linear-SOS tier and uses the original five equality
columns.

Floating-point output is never a proof.  A positive result must be rounded,
reconstructed with exact integers, and checked by an independent verifier.
"""
from __future__ import annotations

import argparse
import heapq
import time
from pathlib import Path

import numpy as np
from scipy import linalg, sparse
from scipy.optimize._highspy._core import HighsStatus, _Highs, kHighsInf

import search_complete_degree6_n6 as complete6
import search_degree2_quadratic_column_n6 as degree2
import search_degree4_column_n6 as degree4
import search_degree8_jacobian_n6 as jacobian8
import search_degree8_jacobian_sos_n6 as prior8
import search_hessian_sos_n6 as hessian_sos
import search_kkt_quadratic_sos_n6 as kkt_sos
import search_sos_n6 as base


KKT_SOS_TIER_BASE = 3
HESSIAN_SOS_TIER = 6
TOTAL_TIERS = 7


def require_ok(
    status: HighsStatus, operation: str, *, allow_warning: bool = False
) -> None:
    if status != HighsStatus.kOk and not (
        allow_warning and status == HighsStatus.kWarning
    ):
        raise RuntimeError(f"HiGHS failed during {operation}: {status}")


def add_column(
    highs: _Highs,
    column: np.ndarray,
    *,
    cost: float = 0.0,
    lower: float = 0.0,
    upper: float = kHighsInf,
) -> float:
    column = np.asarray(column, dtype=float)
    scale = float(np.max(np.abs(column)))
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("cannot add a zero or nonfinite master column")
    indices = np.flatnonzero(column).astype(np.int32)
    require_ok(
        highs.addCol(
            cost,
            lower,
            upper,
            len(indices),
            indices,
            np.asarray(column[indices] / scale, dtype=float),
        ),
        "addCol",
        allow_warning=True,
    )
    return scale


def lifted_column(lift: sparse.csr_array, degree_six: np.ndarray) -> np.ndarray:
    return np.asarray(lift @ np.asarray(degree_six, dtype=float)).ravel()


def degree_six_column(
    ray: complete6.Ray,
    degree4_matrices: list[sparse.csr_array],
    degree2_matrices: list[sparse.csr_array],
    pair_orbits: np.ndarray,
    orbit_factors: np.ndarray,
    row_count: int,
    cubic_block: int,
) -> np.ndarray:
    return complete6.dynamic_column(
        ray,
        degree4_matrices,
        degree2_matrices,
        pair_orbits,
        orbit_factors,
        row_count,
        cubic_block,
    )


def ray_column(
    ray: complete6.Ray,
    lift: sparse.csr_array,
    degree4_matrices: list[sparse.csr_array],
    degree2_matrices: list[sparse.csr_array],
    pair_orbits: np.ndarray,
    orbit_factors: np.ndarray,
    row_count: int,
    cubic_block: int,
    inequality: np.ndarray,
    kkt_sos_matrices: np.ndarray,
    hessian: np.ndarray,
    hessian_sos_matrices: np.ndarray,
) -> np.ndarray:
    if ray.tier == HESSIAN_SOS_TIER:
        if ray.block != 0:
            raise ValueError("invalid support-tangent Hessian ray block")
        return hessian_sos.column(hessian, hessian_sos_matrices, ray.vector)
    if ray.tier >= KKT_SOS_TIER_BASE:
        block = ray.tier - KKT_SOS_TIER_BASE
        if block != ray.block or not 0 <= block < len(kkt_sos_matrices):
            raise ValueError("invalid quadratic-SOS KKT ray tier")
        return kkt_sos.column(inequality, kkt_sos_matrices[block], ray.vector)
    return lifted_column(
        lift,
        degree_six_column(
            ray,
            degree4_matrices,
            degree2_matrices,
            pair_orbits,
            orbit_factors,
            row_count,
            cubic_block,
        ),
    )


def load_active_degree6_seed(
    checkpoint_path: Path,
    fixed: list[complete6.FixedColumn],
    *,
    weight_tolerance: float,
    maximum: int,
) -> tuple[list[tuple[int, int, np.ndarray, np.ndarray]], list[list[np.ndarray]], list[list[np.ndarray]], list[np.ndarray]]:
    """Return active degree-six directions and duplicate-check vector tables."""
    checkpoint = np.load(checkpoint_path, allow_pickle=True)
    if str(checkpoint["schema"]) != "complete-degree6-persistent-v1":
        raise ValueError("unsupported complete degree-six checkpoint schema")
    fixed_weights = np.asarray(checkpoint["fixed_model_weights"], dtype=float)
    if len(fixed_weights) != len(fixed):
        raise ValueError(
            "complete checkpoint fixed-column count does not match the supplied seeds"
        )
    weighted: list[tuple[float, int, int, np.ndarray, np.ndarray]] = []
    for item, weight in zip(fixed, fixed_weights):
        if weight <= weight_tolerance:
            continue
        if item.tier == complete6.TIER_DEGREE4:
            # The degree-four seed is an aggregate PSD Gram, not a rank-one
            # pricing vector.  It is still a valid cone direction.
            weighted.append((weight, item.tier, item.block, item.vector, item.column))
        else:
            vector = complete6.canonicalize(item.vector)
            weighted.append((weight, item.tier, item.block, vector, item.column))

    tiers = np.asarray(checkpoint["ray_tiers"], dtype=np.int8)
    blocks = np.asarray(checkpoint["ray_blocks"], dtype=np.int16)
    vectors = checkpoint["ray_vectors"]
    weights = np.asarray(checkpoint["ray_model_weights"], dtype=float)
    for tier, block, raw_vector, weight in zip(tiers, blocks, vectors, weights):
        if weight <= weight_tolerance:
            continue
        vector = complete6.canonicalize(raw_vector)
        # The caller reconstructs the column because it owns the coefficient maps.
        weighted.append((weight, int(tier), int(block), vector, np.empty(0)))
    weighted.sort(key=lambda item: item[0], reverse=True)
    if maximum > 0:
        weighted = weighted[:maximum]
    result = [(tier, block, vector, column) for _, tier, block, vector, column in weighted]
    degree4_vectors: list[list[np.ndarray]] = [[] for _ in range(302)]
    degree2_vectors: list[list[np.ndarray]] = [[] for _ in range(16)]
    cubic_vectors: list[np.ndarray] = []
    for tier, block, vector, _ in result:
        # Aggregate degree-four seed Grams are flattened 34-by-34 matrices,
        # whereas priced rays have length 34 and participate in cosine checks.
        if tier == complete6.TIER_DEGREE4 and len(vector) == base.NV:
            degree4_vectors[block].append(vector)
        elif tier == complete6.TIER_DEGREE2:
            degree2_vectors[block].append(vector)
        elif tier == complete6.TIER_CUBIC:
            cubic_vectors.append(vector)
    return result, degree4_vectors, degree2_vectors, cubic_vectors


def merge_prior_degree8_seed(
    path: Path,
    fixed_degree6: list[complete6.FixedColumn],
    active: list[tuple[int, int, np.ndarray, np.ndarray]],
    *,
    weight_tolerance: float,
) -> list[tuple[int, int, np.ndarray, np.ndarray]]:
    """Use the prior Jacobian search's active degree-four basis plus new tiers.

    Degree-six master weights are not a reliable ranking of directions after
    the Jacobian columns are introduced.  When a prior degree-eight checkpoint
    is supplied, preserve its active degree-four basis and retain only the new
    degree-two and cubic directions from ``active``.
    """
    prior = np.load(path, allow_pickle=False)
    required = {"fixed_model_weights", "ray_blocks", "ray_vectors", "ray_model_weights"}
    if not required.issubset(prior.files):
        raise ValueError(f"prior degree-eight seed {path} lacks persistent ray data")
    degree4_fixed = [
        item for item in fixed_degree6 if item.tier == complete6.TIER_DEGREE4
    ]
    prior_fixed_weights = np.asarray(prior["fixed_model_weights"], dtype=float)
    if len(prior_fixed_weights) != len(degree4_fixed):
        raise ValueError("prior degree-eight fixed seed count does not match")
    result: list[tuple[int, int, np.ndarray, np.ndarray]] = [
        (item.tier, item.block, item.vector, item.column)
        for item, weight in zip(degree4_fixed, prior_fixed_weights)
        if weight > weight_tolerance
    ]
    for block, raw_vector, weight in zip(
        prior["ray_blocks"], prior["ray_vectors"], prior["ray_model_weights"]
    ):
        if weight <= weight_tolerance:
            continue
        result.append(
            (
                complete6.TIER_DEGREE4,
                int(block),
                complete6.canonicalize(raw_vector),
                np.empty(0),
            )
        )
    result.extend(
        item for item in active if item[0] != complete6.TIER_DEGREE4
    )
    return result


def duplicate_tables(
    active: list[tuple[int, int, np.ndarray, np.ndarray]],
) -> tuple[list[list[np.ndarray]], list[list[np.ndarray]], list[np.ndarray]]:
    degree4_vectors: list[list[np.ndarray]] = [[] for _ in range(302)]
    degree2_vectors: list[list[np.ndarray]] = [[] for _ in range(16)]
    cubic_vectors: list[np.ndarray] = []
    for tier, block, vector, _ in active:
        if tier == complete6.TIER_DEGREE4 and len(vector) == base.NV:
            degree4_vectors[block].append(vector)
        elif tier == complete6.TIER_DEGREE2:
            degree2_vectors[block].append(vector)
        elif tier == complete6.TIER_CUBIC:
            cubic_vectors.append(vector)
    return degree4_vectors, degree2_vectors, cubic_vectors


def save_archive(
    path: Path,
    *,
    complete: bool,
    iteration: int,
    target: np.ndarray,
    multinomial: np.ndarray,
    residual: np.ndarray,
    margin: float,
    minimum_reduced: np.ndarray,
    jacobian_scales: np.ndarray,
    jacobian_model_weights: np.ndarray,
    inequality_names: tuple[str, ...],
    inequality_scales: np.ndarray,
    inequality_model_weights: np.ndarray,
    fixed: list[tuple[int, int, np.ndarray, np.ndarray]],
    fixed_columns: list[np.ndarray],
    fixed_scales: np.ndarray,
    fixed_model_weights: np.ndarray,
    rays: list[complete6.Ray],
    ray_model_weights: np.ndarray,
) -> None:
    if not (
        len(fixed)
        == len(fixed_columns)
        == len(fixed_scales)
        == len(fixed_model_weights)
    ):
        raise AssertionError("fixed-column/weight mismatch while saving")
    if len(rays) != len(ray_model_weights):
        raise AssertionError("ray/weight mismatch while saving")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".tmp.npz")
    # Direction metadata makes every checkpoint independent of the original
    # seed archives.  Expanded 94,414-entry columns are retained only for a
    # positive result, where the archive must be fully reconstructible.
    fixed_column_payload = (
        complete6.object_vector_array(fixed_columns)
        if complete
        else np.empty(0, dtype=object)
    )
    np.savez_compressed(
        temporary,
        schema=np.asarray("complete-degree8-jacobian-persistent-v1"),
        complete=np.asarray(complete),
        iteration=np.asarray(iteration, dtype=np.int32),
        target=target,
        multinomial=multinomial,
        residual=residual,
        normalized_margin=np.asarray(margin),
        minimum_reduced=np.asarray(minimum_reduced),
        jacobian_names=np.asarray(jacobian8.JACOBIAN_COLUMNS),
        jacobian_scales=jacobian_scales,
        jacobian_model_weights=jacobian_model_weights,
        jacobian_weights=jacobian_model_weights / jacobian_scales,
        inequality_names=np.asarray(inequality_names),
        inequality_scales=inequality_scales,
        inequality_model_weights=inequality_model_weights,
        inequality_weights=inequality_model_weights / inequality_scales,
        fixed_tiers=np.asarray([item[0] for item in fixed], dtype=np.int8),
        fixed_blocks=np.asarray([item[1] for item in fixed], dtype=np.int16),
        fixed_vectors=complete6.object_vector_array([item[2] for item in fixed]),
        fixed_columns=fixed_column_payload,
        fixed_scales=fixed_scales,
        fixed_model_weights=fixed_model_weights,
        fixed_weights=fixed_model_weights / fixed_scales,
        ray_tiers=np.asarray([ray.tier for ray in rays], dtype=np.int8),
        ray_blocks=np.asarray([ray.block for ray in rays], dtype=np.int16),
        ray_vectors=complete6.object_vector_array([ray.vector for ray in rays]),
        ray_scales=np.asarray([ray.scale for ray in rays]),
        ray_created=np.asarray([ray.created for ray in rays], dtype=np.int32),
        ray_model_weights=ray_model_weights,
        ray_weights=ray_model_weights / np.asarray([ray.scale for ray in rays]),
    )
    temporary.replace(path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    parser.add_argument("degree4_seed", type=Path)
    parser.add_argument("complete_degree6_checkpoint", type=Path)
    parser.add_argument("--degree2-seed", type=Path, action="append", default=[])
    parser.add_argument("--cubic-seed", type=Path, action="append", default=[])
    parser.add_argument("--iterations", type=int, default=10)
    parser.add_argument("--degree4-rays-per-block", type=int, default=1)
    parser.add_argument("--degree2-rays-per-block", type=int, default=2)
    parser.add_argument("--cubic-rays", type=int, default=3)
    parser.add_argument("--kkt-sos-rays-per-block", type=int, default=2)
    parser.add_argument("--hessian-rays", type=int, default=5)
    parser.add_argument("--max-new-rays", type=int, default=40)
    parser.add_argument("--seed-weight-tolerance", type=float, default=1e-10)
    parser.add_argument(
        "--max-active-seeds",
        type=int,
        default=400,
        help="keep the strongest N active degree-six directions; zero keeps all",
    )
    parser.add_argument(
        "--prior-degree8-seed",
        type=Path,
        help="preserve the active degree-four basis of a prior Jacobian search",
    )
    parser.add_argument(
        "--fixed-selection-from",
        type=Path,
        help="keep only fixed directions active in this compatible checkpoint",
    )
    parser.add_argument("--reduced-cost-tolerance", type=float, default=1e-9)
    parser.add_argument("--dual-support-tolerance", type=float, default=1e-11)
    parser.add_argument("--duplicate-cosine", type=float, default=1 - 1e-10)
    parser.add_argument("--prune-after", type=int, default=2)
    parser.add_argument("--prune-weight", type=float, default=1e-11)
    parser.add_argument("--solver", choices=("simplex", "ipm", "hybrid"), default="ipm")
    parser.add_argument("--threads", type=int, default=0)
    parser.add_argument("--resume", type=Path)
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--checkpoint-every", type=int, default=1)
    parser.add_argument(
        "--lift-cache", type=Path, default=Path("/tmp/dittert_n6_s2_lift.npz")
    )
    parser.add_argument(
        "--cubic-pair-cache", type=Path, default=Path("/tmp/n6_cubic_pair_orbits.npy")
    )
    parser.add_argument("--cubic-cache-block", type=int, default=64)
    parser.add_argument("--cubic-operation-block", type=int, default=64)
    parser.add_argument(
        "--output", type=Path, default=Path("n6_complete_degree8_jacobian.npz")
    )
    args = parser.parse_args()
    if min(
        args.iterations,
        args.degree4_rays_per_block,
        args.degree2_rays_per_block,
        args.cubic_rays,
        args.kkt_sos_rays_per_block,
        args.hessian_rays,
        args.max_new_rays,
        args.checkpoint_every,
    ) < 1:
        parser.error("iteration, ray, and checkpoint counts must be positive")
    if args.kkt_sos_rays_per_block > base.NV:
        parser.error("too many quadratic-SOS KKT rays requested per block")
    if args.hessian_rays >= base.NV:
        parser.error(
            f"at most {base.NV - 1} support-tangent Hessian rays may be requested"
        )

    setup_start = time.perf_counter()
    base.verify_ranking()
    group = base.variable_group()
    _, degree2_multipliers, _ = base.monomial_orbits(2, group)
    _, degree4_multipliers, _ = base.monomial_orbits(4, group)
    degree_six_orbits, degree_six_reps, degree_six_sizes = base.monomial_orbits(6, group)
    degree4_matrices = [
        degree4.multiplier_matrix(
            len(group), multiplier, degree_six_orbits, degree_six_sizes
        )
        for multiplier in degree4_multipliers
    ]
    degree2_matrices = [
        degree2.multiplier_matrix(
            len(group), multiplier, degree_six_orbits, degree_six_sizes
        )
        for multiplier in degree2_multipliers
    ]
    cubic_monomials = base.multiset_array(3)
    pair_orbits = complete6.build_or_load_cubic_pair_orbits(
        args.cubic_pair_cache,
        cubic_monomials,
        degree_six_orbits,
        block_size=args.cubic_cache_block,
    )
    orbit_factors = len(group) / degree_six_sizes.astype(float)

    target_raw, jacobian_raw, multinomial_raw, labels = jacobian8.load(args.csv)
    inequality_raw, inequality_names = jacobian8.load_inequalities(args.csv)
    hessian_raw, hessian_names = hessian_sos.load(args.csv)
    target = np.rint(target_raw).astype(np.int64)
    jacobian = np.rint(jacobian_raw).astype(np.int64)
    inequality = np.rint(inequality_raw).astype(np.int64)
    hessian = np.rint(hessian_raw).astype(np.int64)
    multinomial = np.rint(multinomial_raw).astype(np.int64)
    if hessian.shape != (len(target), 16):
        raise ValueError("degree-eight CSV lacks the 16 Hessian coordinates")
    if not (
        np.array_equal(target_raw, target)
        and np.array_equal(jacobian_raw, jacobian)
        and np.array_equal(inequality_raw, inequality)
        and np.array_equal(hessian_raw, hessian)
        and np.array_equal(multinomial_raw, multinomial)
    ):
        raise ValueError("degree-eight CSV contains nonintegral coefficients")
    kkt_sos_matrices, kkt_sos_anchors = kkt_sos.multiplier_matrices(
        group, inequality_names
    )
    kkt_sos.audit_multiplier_matrices(
        group, inequality_names, kkt_sos_matrices, kkt_sos_anchors
    )
    hessian_sos_matrices = hessian_sos.gram_entry_matrices(group, hessian_names)
    hessian_sos.audit_gram_entry_matrices(
        group, hessian_names, hessian_sos_matrices
    )
    degree_eight_reps = np.asarray(labels, dtype=np.int16)
    if args.lift_cache.exists():
        lift = sparse.csr_array(sparse.load_npz(args.lift_cache))
    else:
        lift = prior8.multiplication_by_s_squared(degree_six_orbits, degree_eight_reps)
        sparse.save_npz(args.lift_cache, lift)
    if lift.shape != (len(target), len(degree_six_reps)):
        raise ValueError("invalid S^2 lift shape")
    if not np.array_equal(
        np.asarray(lift @ prior8.integer_degree_six_target(degree_six_reps)).ravel(),
        target,
    ):
        raise AssertionError("S^2 target identity failed")
    if not np.array_equal(
        np.asarray(lift @ prior8.degree_six_multinomials(degree_six_reps)).ravel(),
        multinomial,
    ):
        raise AssertionError("S^2 multinomial identity failed")

    fixed6 = complete6.projected_degree4_seed(
        args.degree4_seed, degree4_multipliers, degree4_matrices
    )
    degree2_fixed, _ = complete6.degree2_seed_columns(
        args.degree2_seed, degree2_matrices, args.duplicate_cosine
    )
    fixed6.extend(degree2_fixed)
    cubic_fixed, _ = complete6.cubic_seed_columns(
        args.cubic_seed,
        pair_orbits,
        orbit_factors,
        len(degree_six_reps),
        duplicate_cosine=args.duplicate_cosine,
        weight_tolerance=1e-12,
        block_size=args.cubic_operation_block,
    )
    fixed6.extend(cubic_fixed)
    active, degree4_vectors, degree2_vectors, cubic_vectors = load_active_degree6_seed(
        args.complete_degree6_checkpoint,
        fixed6,
        weight_tolerance=args.seed_weight_tolerance,
        maximum=args.max_active_seeds,
    )
    if args.prior_degree8_seed:
        active = merge_prior_degree8_seed(
            args.prior_degree8_seed,
            fixed6,
            active,
            weight_tolerance=args.seed_weight_tolerance,
        )
        degree4_vectors, degree2_vectors, cubic_vectors = duplicate_tables(active)
    if args.fixed_selection_from:
        selection = np.load(args.fixed_selection_from, allow_pickle=True)
        selection_weights = np.asarray(selection["fixed_model_weights"], dtype=float)
        if len(selection_weights) != len(active):
            raise ValueError(
                "fixed-selection checkpoint does not match the unfiltered seed list"
            )
        active = [
            item
            for item, weight in zip(active, selection_weights)
            if weight > args.seed_weight_tolerance
        ]
        degree4_vectors, degree2_vectors, cubic_vectors = duplicate_tables(active)
    kkt_sos_vectors: list[list[np.ndarray]] = [
        [] for _ in range(len(kkt_sos_matrices))
    ]
    hessian_sos_vectors: list[np.ndarray] = []
    fixed_columns: list[np.ndarray] = []
    for index, (tier, block, vector, saved_column) in enumerate(active, 1):
        if saved_column.size:
            column6 = saved_column
        else:
            seed_ray = complete6.Ray(tier, block, vector, 0.0, -1)
            column6 = degree_six_column(
                seed_ray,
                degree4_matrices,
                degree2_matrices,
                pair_orbits,
                orbit_factors,
                len(degree_six_reps),
                args.cubic_operation_block,
            )
        fixed_columns.append(lifted_column(lift, column6))
        if index % 100 == 0 or index == len(active):
            print(f"lifted active degree-six directions {index}/{len(active)}", flush=True)
    print(
        f"degree8-rows={len(target)} lift-nnz={lift.nnz} "
        f"active-seeds={len(fixed_columns)} kkt-sos-blocks={len(kkt_sos_matrices)} "
        f"hessian-sos-blocks=1 "
        f"setup={time.perf_counter()-setup_start:.1f}s",
        flush=True,
    )

    highs = _Highs()
    require_ok(highs.setOptionValue("output_flag", False), "set output flag")
    active_solver = "ipm" if args.solver == "hybrid" else args.solver
    require_ok(highs.setOptionValue("solver", active_solver), "select solver")
    if active_solver == "simplex":
        require_ok(highs.setOptionValue("simplex_strategy", 1), "select dual simplex")
    else:
        require_ok(
            highs.setOptionValue("ipm_optimality_tolerance", 1e-10),
            "set IPM tolerance",
        )
    require_ok(highs.setOptionValue("small_matrix_value", 1e-12), "set matrix threshold")
    require_ok(
        highs.setOptionValue("primal_feasibility_tolerance", 1e-9),
        "set primal tolerance",
    )
    require_ok(
        highs.setOptionValue("dual_feasibility_tolerance", 1e-9),
        "set dual tolerance",
    )
    if args.threads:
        require_ok(highs.setOptionValue("threads", args.threads), "set threads")

    empty_starts = np.zeros(len(target) + 1, dtype=np.int32)
    require_ok(
        highs.addRows(
            len(target),
            np.full(len(target), -kHighsInf),
            target.astype(float),
            0,
            empty_starts,
            np.empty(0, dtype=np.int32),
            np.empty(0),
        ),
        "add master rows",
    )
    all_rows = np.arange(len(target), dtype=np.int32)
    require_ok(
        highs.addCol(
            -1.0,
            -kHighsInf,
            kHighsInf,
            len(target),
            all_rows,
            multinomial.astype(float),
        ),
        "add normalized margin column",
    )
    jacobian_scales = np.asarray(
        [
            add_column(
                highs,
                jacobian[:, index],
                lower=-kHighsInf,
                upper=kHighsInf,
            )
            for index in range(jacobian.shape[1])
        ]
    )
    inequality_scales = np.asarray(
        [
            add_column(highs, inequality[:, index])
            for index in range(inequality.shape[1])
        ]
    )
    fixed_scales = np.asarray([add_column(highs, column) for column in fixed_columns])

    rays: list[complete6.Ray] = []
    start_iteration = 0
    if args.resume:
        resume = np.load(args.resume, allow_pickle=True)
        if str(resume["schema"]) != "complete-degree8-jacobian-persistent-v1":
            raise ValueError("unsupported degree-eight checkpoint schema")
        start_iteration = int(resume["iteration"]) + 1
        weights = np.asarray(
            resume.get("ray_model_weights", np.zeros(len(resume["ray_tiers"]))),
            dtype=float,
        )
        pruned = 0
        for tier, block, raw_vector, created, weight in zip(
            resume["ray_tiers"],
            resume["ray_blocks"],
            resume["ray_vectors"],
            resume["ray_created"],
            weights,
        ):
            if (
                args.prune_after >= 0
                and start_iteration - int(created) > args.prune_after
                and weight <= args.prune_weight
            ):
                pruned += 1
                continue
            vector = complete6.canonicalize(raw_vector)
            ray = complete6.Ray(int(tier), int(block), vector, 0.0, int(created))
            column = ray_column(
                ray,
                lift,
                degree4_matrices,
                degree2_matrices,
                pair_orbits,
                orbit_factors,
                len(degree_six_reps),
                args.cubic_operation_block,
                inequality,
                kkt_sos_matrices,
                hessian,
                hessian_sos_matrices,
            )
            ray.scale = add_column(highs, column)
            rays.append(ray)
            if ray.tier == complete6.TIER_DEGREE4:
                degree4_vectors[ray.block].append(vector)
            elif ray.tier == complete6.TIER_DEGREE2:
                degree2_vectors[ray.block].append(vector)
            elif ray.tier == complete6.TIER_CUBIC:
                cubic_vectors.append(vector)
            elif KKT_SOS_TIER_BASE <= ray.tier < HESSIAN_SOS_TIER:
                kkt_sos_vectors[ray.block].append(vector)
            elif ray.tier == HESSIAN_SOS_TIER:
                hessian_sos_vectors.append(vector)
            else:
                raise ValueError(f"invalid resumed ray tier {ray.tier}")
        print(f"resumed-rays={len(rays)} pruned-on-resume={pruned}", flush=True)

    checkpoint = args.checkpoint or args.output.with_suffix(".checkpoint.npz")
    jacobian_model_weights = np.zeros(jacobian.shape[1])
    inequality_model_weights = np.zeros(inequality.shape[1])
    fixed_model_weights = np.zeros(len(fixed_columns))
    ray_model_weights = np.zeros(len(rays))
    residual = np.full(len(target), np.nan)
    margin = float("nan")
    minimum_reduced = np.full(TOTAL_TIERS, np.nan)

    for local_iteration in range(args.iterations):
        iteration = start_iteration + local_iteration
        solve_start = time.perf_counter()
        require_ok(highs.run(), "master solve", allow_warning=True)
        if highs.modelStatusToString(highs.getModelStatus()) != "Optimal":
            raise RuntimeError(
                f"master LP status is {highs.modelStatusToString(highs.getModelStatus())}"
            )
        solve_seconds = time.perf_counter() - solve_start
        solution = highs.getSolution()
        values = np.asarray(solution.col_value, dtype=float)
        margin = float(values[0])
        jacobian_model_weights = values[1 : 1 + jacobian.shape[1]]
        inequality_start = 1 + jacobian.shape[1]
        inequality_model_weights = np.maximum(
            values[inequality_start : inequality_start + inequality.shape[1]], 0
        )
        fixed_start = inequality_start + inequality.shape[1]
        fixed_model_weights = np.maximum(
            values[fixed_start : fixed_start + len(fixed_columns)], 0
        )
        ray_model_weights = np.maximum(
            values[fixed_start + len(fixed_columns) :], 0
        )
        residual = target.astype(float) - np.asarray(solution.row_value) + margin * multinomial
        dual = -np.asarray(solution.row_dual, dtype=float)
        dual_norm = float(dual @ multinomial)
        dual_tolerance = 2e-6 if active_solver == "ipm" else 2e-7
        dual_floor = 2e-7 if active_solver == "ipm" else 2e-8
        if dual.min() < -dual_floor or abs(dual_norm - 1) > dual_tolerance:
            raise RuntimeError(f"invalid master dual min={dual.min()} norm={dual_norm}")
        if np.max(np.abs((dual @ jacobian) / jacobian_scales)) > dual_tolerance:
            raise RuntimeError("master dual does not annihilate Jacobian columns")
        if np.min((dual @ inequality) / inequality_scales) < -dual_tolerance:
            raise RuntimeError("master dual violates a KKT inequality column")

        price_start = time.perf_counter()
        dual6 = np.asarray(lift.T @ dual).ravel()
        candidates: list[tuple[float, int, int, np.ndarray, float]] = []
        minimum_reduced = np.full(TOTAL_TIERS, np.inf)
        negative_blocks = np.zeros(TOTAL_TIERS, dtype=int)

        for block, matrix in enumerate(degree4_matrices):
            functional = np.asarray(matrix.T @ dual6).ravel()
            eigenvalues, eigenvectors = linalg.eigh(
                degree4.slack_matrix(functional),
                subset_by_index=(0, args.degree4_rays_per_block - 1),
                check_finite=False,
                driver="evr",
            )
            block_negative = False
            for raw_vector in eigenvectors.T:
                vector = complete6.canonicalize(raw_vector)
                ray = complete6.Ray(complete6.TIER_DEGREE4, block, vector, 0.0, iteration)
                column = ray_column(
                    ray,
                    lift,
                    degree4_matrices,
                    degree2_matrices,
                    pair_orbits,
                    orbit_factors,
                    len(degree_six_reps),
                    args.cubic_operation_block,
                    inequality,
                    kkt_sos_matrices,
                    hessian,
                    hessian_sos_matrices,
                )
                scale = float(np.max(np.abs(column)))
                reduced = float(dual @ column / scale)
                minimum_reduced[complete6.TIER_DEGREE4] = min(
                    minimum_reduced[complete6.TIER_DEGREE4], reduced
                )
                if reduced < -args.reduced_cost_tolerance and not complete6.is_duplicate(
                    vector, degree4_vectors[block], args.duplicate_cosine
                ):
                    candidates.append((reduced, ray.tier, block, vector, scale))
                    block_negative = True
            negative_blocks[complete6.TIER_DEGREE4] += int(block_negative)

        for block, matrix in enumerate(degree2_matrices):
            functional = np.asarray(matrix.T @ dual6).ravel()
            eigenvalues, eigenvectors = linalg.eigh(
                degree2.slack_matrix(functional),
                subset_by_index=(0, args.degree2_rays_per_block - 1),
                check_finite=False,
                driver="evr",
            )
            block_negative = False
            for raw_vector in eigenvectors.T:
                vector = complete6.canonicalize(raw_vector)
                ray = complete6.Ray(complete6.TIER_DEGREE2, block, vector, 0.0, iteration)
                column = ray_column(
                    ray,
                    lift,
                    degree4_matrices,
                    degree2_matrices,
                    pair_orbits,
                    orbit_factors,
                    len(degree_six_reps),
                    args.cubic_operation_block,
                    inequality,
                    kkt_sos_matrices,
                    hessian,
                    hessian_sos_matrices,
                )
                scale = float(np.max(np.abs(column)))
                reduced = float(dual @ column / scale)
                minimum_reduced[complete6.TIER_DEGREE2] = min(
                    minimum_reduced[complete6.TIER_DEGREE2], reduced
                )
                if reduced < -args.reduced_cost_tolerance and not complete6.is_duplicate(
                    vector, degree2_vectors[block], args.duplicate_cosine
                ):
                    candidates.append((reduced, ray.tier, block, vector, scale))
                    block_negative = True
            negative_blocks[complete6.TIER_DEGREE2] += int(block_negative)

        cubic_matrix = complete6.cubic_slack(
            dual6,
            pair_orbits,
            orbit_factors,
            dual_tolerance=args.dual_support_tolerance,
            block_size=args.cubic_operation_block,
        )
        if cubic_matrix.nnz:
            eigenvalues, eigenvectors = sparse.linalg.eigsh(
                cubic_matrix, k=args.cubic_rays, which="SA", tol=1e-8
            )
            for index in np.argsort(eigenvalues):
                vector = complete6.canonicalize(eigenvectors[:, index])
                ray = complete6.Ray(complete6.TIER_CUBIC, 0, vector, 0.0, iteration)
                column = ray_column(
                    ray,
                    lift,
                    degree4_matrices,
                    degree2_matrices,
                    pair_orbits,
                    orbit_factors,
                    len(degree_six_reps),
                    args.cubic_operation_block,
                    inequality,
                    kkt_sos_matrices,
                    hessian,
                    hessian_sos_matrices,
                )
                scale = float(np.max(np.abs(column)))
                reduced = float(dual @ column / scale)
                minimum_reduced[complete6.TIER_CUBIC] = min(
                    minimum_reduced[complete6.TIER_CUBIC], reduced
                )
                if reduced < -args.reduced_cost_tolerance and not complete6.is_duplicate(
                    vector, cubic_vectors, args.duplicate_cosine
                ):
                    candidates.append((reduced, ray.tier, 0, vector, scale))
                    negative_blocks[complete6.TIER_CUBIC] = 1
        else:
            minimum_reduced[complete6.TIER_CUBIC] = 0

        inequality_functional = np.asarray(dual @ inequality).ravel()
        for block, matrices in enumerate(kkt_sos_matrices):
            tier = KKT_SOS_TIER_BASE + block
            eigenvalues, eigenvectors = linalg.eigh(
                kkt_sos.slack(inequality_functional, matrices),
                subset_by_index=(0, args.kkt_sos_rays_per_block - 1),
                check_finite=False,
                driver="evr",
            )
            block_negative = False
            for eigenvalue, raw_vector in zip(eigenvalues, eigenvectors.T):
                vector = complete6.canonicalize(raw_vector)
                ray = complete6.Ray(tier, block, vector, 0.0, iteration)
                column = ray_column(
                    ray,
                    lift,
                    degree4_matrices,
                    degree2_matrices,
                    pair_orbits,
                    orbit_factors,
                    len(degree_six_reps),
                    args.cubic_operation_block,
                    inequality,
                    kkt_sos_matrices,
                    hessian,
                    hessian_sos_matrices,
                )
                scale = float(np.max(np.abs(column)))
                reduced = float(dual @ column / scale)
                expected = float(eigenvalue / scale)
                if abs(reduced - expected) > 2e-7 * (1 + abs(expected)):
                    raise AssertionError("quadratic-SOS KKT reduced-cost mismatch")
                minimum_reduced[tier] = min(minimum_reduced[tier], reduced)
                if reduced < -args.reduced_cost_tolerance and not complete6.is_duplicate(
                    vector, kkt_sos_vectors[block], args.duplicate_cosine
                ):
                    candidates.append((reduced, tier, block, vector, scale))
                    block_negative = True
            negative_blocks[tier] = int(block_negative)

        hessian_functional = np.asarray(dual @ hessian).ravel()
        hessian_quotient = hessian_sos.quotient_basis()
        hessian_slack = hessian_sos.slack(
            hessian_functional, hessian_sos_matrices
        )
        eigenvalues, eigenvectors = linalg.eigh(
            hessian_quotient.T @ hessian_slack @ hessian_quotient,
            subset_by_index=(0, args.hessian_rays - 1),
            check_finite=False,
            driver="evr",
        )
        for eigenvalue, raw_vector in zip(eigenvalues, eigenvectors.T):
            vector = complete6.canonicalize(hessian_quotient @ raw_vector)
            ray = complete6.Ray(HESSIAN_SOS_TIER, 0, vector, 0.0, iteration)
            column = ray_column(
                ray,
                lift,
                degree4_matrices,
                degree2_matrices,
                pair_orbits,
                orbit_factors,
                len(degree_six_reps),
                args.cubic_operation_block,
                inequality,
                kkt_sos_matrices,
                hessian,
                hessian_sos_matrices,
            )
            scale = float(np.max(np.abs(column)))
            reduced = float(dual @ column / scale)
            expected = float(eigenvalue / scale)
            if abs(reduced - expected) > 2e-7 * (1 + abs(expected)):
                raise AssertionError(
                    "support-tangent Hessian reduced-cost mismatch: "
                    f"reduced={reduced} expected={expected} "
                    f"eigenvalue={eigenvalue} scale={scale}"
                )
            minimum_reduced[HESSIAN_SOS_TIER] = min(
                minimum_reduced[HESSIAN_SOS_TIER], reduced
            )
            if reduced < -args.reduced_cost_tolerance and not complete6.is_duplicate(
                vector, hessian_sos_vectors, args.duplicate_cosine
            ):
                candidates.append(
                    (reduced, HESSIAN_SOS_TIER, 0, vector, scale)
                )
                negative_blocks[HESSIAN_SOS_TIER] = 1
        price_seconds = time.perf_counter() - price_start
        normalized_residual = residual / multinomial
        info = highs.getInfo()
        print(
            f"iteration={iteration} columns={highs.getNumCol()} dynamic={len(rays)} "
            f"active={int(np.count_nonzero(values[1:] > 1e-11))} "
            f"margin={margin:.12g} margin/G={margin/prior8.TARGET_DENOMINATOR:.12g} "
            f"normalized-residual={float(normalized_residual.min()):.12g} "
            f"negative-blocks={negative_blocks.tolist()} "
            f"reduced-min={minimum_reduced.tolist()} cubic-nnz={cubic_matrix.nnz} "
            f"solver={active_solver} simplex-iters={info.simplex_iteration_count} "
            f"solve={solve_seconds:.2f}s price={price_seconds:.2f}s",
            flush=True,
        )

        if normalized_residual.min() > 1e-7:
            reconstructed = target.astype(float).copy()
            reconstructed -= jacobian @ (jacobian_model_weights / jacobian_scales)
            reconstructed -= inequality @ (
                inequality_model_weights / inequality_scales
            )
            for column, scale, weight in zip(
                fixed_columns, fixed_scales, fixed_model_weights
            ):
                reconstructed -= (weight / scale) * column
            for ray, weight in zip(rays, ray_model_weights):
                reconstructed -= (weight / ray.scale) * ray_column(
                    ray,
                    lift,
                    degree4_matrices,
                    degree2_matrices,
                    pair_orbits,
                    orbit_factors,
                    len(degree_six_reps),
                    args.cubic_operation_block,
                    inequality,
                    kkt_sos_matrices,
                    hessian,
                    hessian_sos_matrices,
                )
            print(
                f"full-column normalized residual={float((reconstructed/multinomial).min()):.12g}",
                flush=True,
            )
            if (reconstructed / multinomial).min() > 1e-7:
                save_archive(
                    args.output,
                    complete=True,
                    iteration=iteration,
                    target=target,
                    multinomial=multinomial,
                    residual=reconstructed,
                    margin=margin,
                    minimum_reduced=minimum_reduced,
                    jacobian_scales=jacobian_scales,
                    jacobian_model_weights=jacobian_model_weights,
                    inequality_names=inequality_names,
                    inequality_scales=inequality_scales,
                    inequality_model_weights=inequality_model_weights,
                    fixed=active,
                    fixed_columns=fixed_columns,
                    fixed_scales=fixed_scales,
                    fixed_model_weights=fixed_model_weights,
                    rays=rays,
                    ray_model_weights=ray_model_weights,
                )
                print(f"ACCEPTED numerical complete stationary certificate: {args.output}")
                return

        if np.all(minimum_reduced >= -args.reduced_cost_tolerance):
            print("all complete-cone pricing oracles converged at a negative margin")
            break

        if args.prune_after >= 0 and rays:
            delete_dynamic = [
                index
                for index, (ray, weight) in enumerate(zip(rays, ray_model_weights))
                if iteration - ray.created > args.prune_after
                and weight <= args.prune_weight
            ]
            if delete_dynamic:
                model_indices = np.asarray(
                    [fixed_start + len(fixed_columns) + index for index in delete_dynamic],
                    dtype=np.int32,
                )
                require_ok(
                    highs.deleteCols(len(model_indices), model_indices),
                    "prune inactive columns",
                )
                deleted = set(delete_dynamic)
                rays = [ray for index, ray in enumerate(rays) if index not in deleted]
                ray_model_weights = np.asarray(
                    [
                        weight
                        for index, weight in enumerate(ray_model_weights)
                        if index not in deleted
                    ]
                )
                # Fixed active seed vectors remain in the duplicate tables.
                degree4_vectors = [[] for _ in range(302)]
                degree2_vectors = [[] for _ in range(16)]
                cubic_vectors = []
                kkt_sos_vectors = [[] for _ in range(len(kkt_sos_matrices))]
                hessian_sos_vectors = []
                for tier, block, vector, _ in active:
                    if tier == complete6.TIER_DEGREE4 and len(vector) == base.NV:
                        degree4_vectors[block].append(vector)
                    elif tier == complete6.TIER_DEGREE2:
                        degree2_vectors[block].append(vector)
                    elif tier == complete6.TIER_CUBIC:
                        cubic_vectors.append(vector)
                for ray in rays:
                    if ray.tier == complete6.TIER_DEGREE4:
                        degree4_vectors[ray.block].append(ray.vector)
                    elif ray.tier == complete6.TIER_DEGREE2:
                        degree2_vectors[ray.block].append(ray.vector)
                    elif ray.tier == complete6.TIER_CUBIC:
                        cubic_vectors.append(ray.vector)
                    elif KKT_SOS_TIER_BASE <= ray.tier < HESSIAN_SOS_TIER:
                        kkt_sos_vectors[ray.block].append(ray.vector)
                    elif ray.tier == HESSIAN_SOS_TIER:
                        hessian_sos_vectors.append(ray.vector)
                    else:
                        raise ValueError(f"invalid retained ray tier {ray.tier}")
                print(f"pruned={len(delete_dynamic)} retained-dynamic={len(rays)}")

        # The KKT multiplier blocks are tiny compared with the 319 SOS pricing
        # blocks. Reserve their negative directions instead of letting a
        # global cap systematically crowd them out with slightly stronger SOS
        # rays; at most 3*kkt_sos_rays_per_block extra columns are introduced.
        selected = heapq.nsmallest(
            args.max_new_rays,
            [item for item in candidates if item[1] < KKT_SOS_TIER_BASE],
            key=lambda item: item[0],
        )
        selected.extend(
            item for item in candidates if item[1] >= KKT_SOS_TIER_BASE
        )
        added = 0
        for _, tier, block, vector, expected_scale in selected:
            existing = (
                degree4_vectors[block]
                if tier == complete6.TIER_DEGREE4
                else degree2_vectors[block]
                if tier == complete6.TIER_DEGREE2
                else cubic_vectors
                if tier == complete6.TIER_CUBIC
                else kkt_sos_vectors[block]
                if tier < HESSIAN_SOS_TIER
                else hessian_sos_vectors
            )
            if complete6.is_duplicate(vector, existing, args.duplicate_cosine):
                continue
            ray = complete6.Ray(tier, block, vector, 0.0, iteration)
            column = ray_column(
                ray,
                lift,
                degree4_matrices,
                degree2_matrices,
                pair_orbits,
                orbit_factors,
                len(degree_six_reps),
                args.cubic_operation_block,
                inequality,
                kkt_sos_matrices,
                hessian,
                hessian_sos_matrices,
            )
            scale = add_column(highs, column)
            if not np.isclose(scale, expected_scale, rtol=1e-12, atol=0):
                raise AssertionError("inconsistent candidate scale")
            ray.scale = scale
            rays.append(ray)
            existing.append(vector)
            added += 1
        ray_model_weights = np.concatenate((ray_model_weights, np.zeros(added)))
        print(f"priced={len(candidates)} added={added} total-dynamic={len(rays)}", flush=True)
        if not added:
            print("no nonduplicate negative-priced ray could be added")
            break
        if args.solver == "hybrid" and active_solver == "ipm":
            require_ok(highs.setOptionValue("solver", "simplex"), "switch solver")
            require_ok(highs.setOptionValue("simplex_strategy", 1), "select dual simplex")
            active_solver = "simplex"
        if (iteration + 1) % args.checkpoint_every == 0:
            save_archive(
                checkpoint,
                complete=False,
                iteration=iteration,
                target=target,
                multinomial=multinomial,
                residual=residual,
                margin=margin,
                minimum_reduced=minimum_reduced,
                jacobian_scales=jacobian_scales,
                jacobian_model_weights=jacobian_model_weights,
                inequality_names=inequality_names,
                inequality_scales=inequality_scales,
                inequality_model_weights=inequality_model_weights,
                fixed=active,
                fixed_columns=fixed_columns,
                fixed_scales=fixed_scales,
                fixed_model_weights=fixed_model_weights,
                rays=rays,
                ray_model_weights=ray_model_weights,
            )
            print(f"checkpoint={checkpoint}", flush=True)

    save_archive(
        checkpoint,
        complete=False,
        iteration=iteration,
        target=target,
        multinomial=multinomial,
        residual=residual,
        margin=margin,
        minimum_reduced=minimum_reduced,
        jacobian_scales=jacobian_scales,
        jacobian_model_weights=jacobian_model_weights,
        inequality_names=inequality_names,
        inequality_scales=inequality_scales,
        inequality_model_weights=inequality_model_weights,
        fixed=active,
        fixed_columns=fixed_columns,
        fixed_scales=fixed_scales,
        fixed_model_weights=fixed_model_weights,
        rays=rays,
        ray_model_weights=ray_model_weights,
    )
    print(f"no positive margin; restart from {checkpoint}")


if __name__ == "__main__":
    main()
