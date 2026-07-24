#!/usr/bin/env python3
"""Persistent degree-eight Jacobian plus lifted-SOS search for Dittert n=6.

This is discovery code, not a proof verifier.  It searches for an identity

    15116544 S^2 G6
      = S^2 * (degree-four-multiplier linear SOS)
        + sum_k lambda_k J_k + R,

where the five invariant Jacobian columns J_k vanish at every support-
stationary point, the SOS term is nonnegative on the orthant, and R has
strictly positive coefficients.  The lambda_k are unrestricted.

The 94,414 degree-eight orbit rows and the five audited Jacobian columns come
from ``generate_degree8_jacobian_constraints.cpp``.  The SOS pricing oracle
never materializes a degree-eight Gram map: it pulls the master dual back
through multiplication by S^2 and reuses the 34-by-34 degree-six slack
matrices.  HiGHS is kept alive so its simplex basis is reused between solves.

Floating-point output is search evidence only.  A positive result must be
rounded and reconstructed over the integers before it can support a proof.
"""
from __future__ import annotations

import argparse
import heapq
import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import linalg, sparse
from scipy.optimize._highspy._core import HighsStatus, _Highs, kHighsInf

import search_degree4_column_n6 as degree4
import search_degree8_jacobian_n6 as jacobian8
import search_pair_sos_n6 as linear
import search_sos_n6 as base


TARGET_DENOMINATOR = jacobian8.TARGET_DENOMINATOR


@dataclass
class Ray:
    block: int
    vector: np.ndarray
    scale: float
    created: int


def multiplication_by_s_squared(
    degree_six_orbits: np.ndarray,
    degree_eight_representatives: np.ndarray,
) -> sparse.csr_array:
    """Exact orbit-coefficient map H -> S^2 H from degree six to eight.

    For a degree-eight monomial x^alpha, a predecessor obtained by removing
    x_i^2 has weight one, while one obtained by removing x_i x_j (i != j)
    has weight two.  Distinct removal pairs may land in the same degree-six
    orbit; COO-to-CSR conversion sums those contributions.
    """
    rows: list[int] = []
    columns: list[int] = []
    data: list[int] = []
    for row, monomial_array in enumerate(degree_eight_representatives):
        monomial = [int(value) for value in monomial_array]
        values, counts = np.unique(monomial_array, return_counts=True)
        unique = [int(value) for value in values]
        predecessors: list[list[int]] = []
        weights: list[int] = []
        for index, left in enumerate(unique):
            if int(counts[index]) >= 2:
                predecessor = monomial.copy()
                predecessor.remove(left)
                predecessor.remove(left)
                predecessors.append(predecessor)
                weights.append(1)
            for right in unique[index + 1 :]:
                predecessor = monomial.copy()
                predecessor.remove(left)
                predecessor.remove(right)
                predecessors.append(predecessor)
                weights.append(2)
        # Orbit representatives are sorted, and list.remove preserves the
        # ordering required by rank_multisets.  Rank the whole row batch to
        # avoid millions of single-predecessor Python calls on a fresh cache.
        ranks = base.rank_multisets(
            np.asarray(predecessors, dtype=np.int16), base.NV
        )
        rows.extend([row] * len(predecessors))
        columns.extend(int(value) for value in degree_six_orbits[ranks])
        data.extend(weights)
    return sparse.coo_array(
        (np.asarray(data, dtype=np.int64), (rows, columns)),
        shape=(
            len(degree_eight_representatives),
            int(degree_six_orbits.max()) + 1,
        ),
        dtype=np.int64,
    ).tocsr()


def integer_degree_six_target(representatives: np.ndarray) -> np.ndarray:
    """Coefficients of 15116544*G6, exactly as signed int64 values."""
    result = np.empty(len(representatives), dtype=np.int64)
    for row, monomial in enumerate(representatives):
        values, counts = np.unique(monomial, return_counts=True)
        multinomial = math.factorial(6)
        for count in counts:
            multinomial //= math.factorial(int(count))
        cells = [base.ALLOWED[int(value)] for value in values]
        edge = len(values) == 6 and (
            len({i for i, _ in cells}) == 6
            or len({j for _, j in cells}) == 6
        )
        result[row] = 643 * multinomial - TARGET_DENOMINATOR * int(edge)
    return result


def degree_six_multinomials(representatives: np.ndarray) -> np.ndarray:
    result = np.empty(len(representatives), dtype=np.int64)
    for row, monomial in enumerate(representatives):
        _, counts = np.unique(monomial, return_counts=True)
        value = math.factorial(6)
        for count in counts:
            value //= math.factorial(int(count))
        result[row] = value
    return result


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
    """Scale and add a master column; return its positive scale divisor."""
    column = np.asarray(column, dtype=float)
    scale = float(np.max(np.abs(column)))
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("cannot add a zero or nonfinite master column")
    indices = np.flatnonzero(column).astype(np.int32)
    values = np.asarray(column[indices] / scale, dtype=float)
    require_ok(
        highs.addCol(cost, lower, upper, len(indices), indices, values),
        "addCol",
        allow_warning=True,
    )
    return scale


def lifted_ray_column(
    lift: sparse.csr_array,
    matrix: sparse.csr_array,
    vector: np.ndarray,
) -> np.ndarray:
    degree_six = np.asarray(matrix @ degree4.pair_vector(
        np.multiply.outer(vector, vector)
    )).ravel()
    return np.asarray(lift @ degree_six).ravel()


def reconstruct_residual(
    target: np.ndarray,
    jacobian: np.ndarray,
    jacobian_scales: np.ndarray,
    jacobian_model_weights: np.ndarray,
    lift: sparse.csr_array,
    fixed_columns: list[np.ndarray],
    fixed_scales: np.ndarray,
    fixed_model_weights: np.ndarray,
    matrices: list[sparse.csr_array],
    rays: list[Ray],
    ray_model_weights: np.ndarray,
) -> np.ndarray:
    """Reconstruct using full columns, including entries HiGHS may drop."""
    residual = np.asarray(target, dtype=float).copy()
    residual -= jacobian @ (jacobian_model_weights / jacobian_scales)
    for column, scale, weight in zip(
        fixed_columns, fixed_scales, fixed_model_weights
    ):
        residual -= (weight / scale) * column
    for ray, weight in zip(rays, ray_model_weights):
        column = lifted_ray_column(
            lift, matrices[ray.block], ray.vector
        )
        residual -= (weight / ray.scale) * column
    return residual


def save_archive(
    path: Path,
    *,
    complete: bool,
    iteration: int,
    target: np.ndarray,
    multinomial: np.ndarray,
    residual: np.ndarray,
    normalized_margin: float,
    minimum_reduced_cost: float,
    jacobian_model_weights: np.ndarray,
    jacobian_scales: np.ndarray,
    seed_mode: str,
    multipliers: np.ndarray,
    fixed_grams: np.ndarray,
    fixed_scales: np.ndarray,
    fixed_model_weights: np.ndarray,
    rays: list[Ray],
    ray_model_weights: np.ndarray,
) -> None:
    if len(rays) != len(ray_model_weights):
        raise AssertionError("ray/weight mismatch while saving")
    path.parent.mkdir(parents=True, exist_ok=True)
    ray_scales = np.asarray([ray.scale for ray in rays], dtype=float)
    np.savez_compressed(
        path,
        schema=np.asarray("degree8-jacobian-sos-persistent-v1"),
        complete=np.asarray(complete),
        iteration=np.asarray(iteration),
        target=target,
        multinomial=multinomial,
        residual=residual,
        normalized_margin=np.asarray(normalized_margin),
        minimum_reduced_cost=np.asarray(minimum_reduced_cost),
        jacobian_names=np.asarray(jacobian8.JACOBIAN_COLUMNS),
        jacobian_model_weights=jacobian_model_weights,
        jacobian_scales=jacobian_scales,
        jacobian_weights=jacobian_model_weights / jacobian_scales,
        seed_mode=np.asarray(seed_mode),
        multipliers=multipliers,
        fixed_grams=fixed_grams,
        fixed_scales=fixed_scales,
        fixed_model_weights=fixed_model_weights,
        fixed_weights=fixed_model_weights / fixed_scales,
        ray_blocks=np.asarray([ray.block for ray in rays], dtype=np.int16),
        ray_vectors=np.asarray([ray.vector for ray in rays]),
        ray_scales=ray_scales,
        ray_created=np.asarray([ray.created for ray in rays], dtype=np.int32),
        ray_model_weights=ray_model_weights,
        ray_weights=ray_model_weights / ray_scales,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    parser.add_argument("degree4_seed", type=Path)
    parser.add_argument("--iterations", type=int, default=20)
    parser.add_argument("--rays-per-block", type=int, default=2)
    parser.add_argument(
        "--max-new-rays",
        type=int,
        default=40,
        help="retain only this many globally best priced rays per iteration",
    )
    parser.add_argument("--reduced-cost-tolerance", type=float, default=1e-9)
    parser.add_argument("--duplicate-cosine", type=float, default=1 - 1e-10)
    parser.add_argument("--prune-after", type=int, default=2)
    parser.add_argument("--prune-weight", type=float, default=1e-11)
    parser.add_argument(
        "--solver",
        choices=("simplex", "ipm", "hybrid"),
        default="hybrid",
        help="hybrid uses IPM with crossover once, then reuses its simplex basis",
    )
    parser.add_argument("--threads", type=int, default=0)
    parser.add_argument("--resume", type=Path)
    parser.add_argument(
        "--seed-mode",
        choices=("aggregate", "blocks"),
        default="blocks",
        help="use one summed seed SOS column or 302 independently weighted blocks",
    )
    parser.add_argument(
        "--lift-cache",
        type=Path,
        help="optional scipy sparse NPZ cache for the exact S^2 orbit lift",
    )
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument(
        "--checkpoint-every",
        type=int,
        default=1,
        help="write a periodic checkpoint every N iterations (N must be positive)",
    )
    parser.add_argument(
        "--output", type=Path, default=Path("n6_degree8_jacobian_sos_search.npz")
    )
    args = parser.parse_args()
    if not 1 <= args.rays_per_block <= base.NV:
        parser.error(f"--rays-per-block must be between 1 and {base.NV}")
    if args.iterations < 1:
        parser.error("--iterations must be positive")
    if args.max_new_rays < 1:
        parser.error("--max-new-rays must be positive")
    if args.checkpoint_every < 1:
        parser.error("--checkpoint-every must be positive")

    setup_start = time.perf_counter()
    base.verify_ranking()
    group = base.variable_group()
    degree_six_orbits, degree_six_reps, degree_six_sizes = base.monomial_orbits(
        6, group
    )
    _, multipliers, _ = base.monomial_orbits(4, group)
    if len(degree_six_reps) != 5605 or len(multipliers) != 302:
        raise AssertionError("unexpected degree-six symmetry counts")

    target_raw, jacobian_raw, multinomial_raw, labels = jacobian8.load(args.csv)
    target = np.rint(target_raw).astype(np.int64)
    jacobian = np.rint(jacobian_raw).astype(np.int64)
    multinomial = np.rint(multinomial_raw).astype(np.int64)
    if not (
        np.array_equal(target_raw, target)
        and np.array_equal(jacobian_raw, jacobian)
        and np.array_equal(multinomial_raw, multinomial)
    ):
        raise ValueError("degree-eight CSV contains nonintegral coefficients")
    degree_eight_reps = np.asarray(labels, dtype=np.int16)
    if degree_eight_reps.shape != (94414, 8):
        raise ValueError("unexpected degree-eight representative table")
    if args.lift_cache is not None and args.lift_cache.exists():
        lift = sparse.csr_array(sparse.load_npz(args.lift_cache))
        expected_shape = (len(degree_eight_reps), len(degree_six_reps))
        if lift.shape != expected_shape or not np.issubdtype(
            lift.dtype, np.integer
        ):
            raise ValueError("invalid S^2 lift cache")
        print(f"loaded lift cache={args.lift_cache}", flush=True)
    else:
        lift = multiplication_by_s_squared(degree_six_orbits, degree_eight_reps)
        if args.lift_cache is not None:
            args.lift_cache.parent.mkdir(parents=True, exist_ok=True)
            sparse.save_npz(args.lift_cache, lift)
            print(f"wrote lift cache={args.lift_cache}", flush=True)

    # These exact identities simultaneously validate the CSV row ordering,
    # the S^2 multiplicities, and the target scaling convention.
    lifted_target = np.asarray(
        lift @ integer_degree_six_target(degree_six_reps)
    ).ravel()
    if not np.array_equal(lifted_target, target):
        mismatch = int(np.flatnonzero(lifted_target != target)[0])
        raise AssertionError(f"S^2 target lift mismatch at row {mismatch}")
    lifted_multinomial = np.asarray(
        lift @ degree_six_multinomials(degree_six_reps)
    ).ravel()
    if not np.array_equal(lifted_multinomial, multinomial):
        mismatch = int(np.flatnonzero(lifted_multinomial != multinomial)[0])
        raise AssertionError(f"S^2 multinomial lift mismatch at row {mismatch}")

    matrices = [
        degree4.multiplier_matrix(
            len(group), multiplier, degree_six_orbits, degree_six_sizes
        )
        for multiplier in multipliers
    ]
    print(
        f"degree-eight-orbits={len(target)} lift-nnz={lift.nnz} "
        f"multiplier-blocks={len(multipliers)} "
        f"setup={time.perf_counter() - setup_start:.1f}s",
        flush=True,
    )

    seed = np.load(args.degree4_seed, allow_pickle=False)
    seed_multipliers = np.asarray(seed["multipliers"], dtype=np.int16)
    coordinates = np.asarray(seed["gram_coordinates"], dtype=float)
    if not np.array_equal(seed_multipliers, multipliers):
        raise ValueError("degree-four seed multiplier ordering does not match")
    if coordinates.shape != (len(multipliers), len(linear.LINEAR_UPPER)):
        raise ValueError("unexpected degree-four seed Gram-coordinate shape")
    lookup = {
        (int(i), int(j)): index
        for index, (i, j) in enumerate(linear.LINEAR_UPPER)
    }
    full_index = np.asarray(
        [
            [lookup[tuple(sorted((i, j)))] for j in range(base.NV)]
            for i in range(base.NV)
        ]
    )
    fixed_grams: list[np.ndarray] = []
    seed_degree_six_columns: list[np.ndarray] = []
    for matrix, gram in zip(matrices, coordinates[:, full_index]):
        eigenvalues, eigenvectors = np.linalg.eigh((gram + gram.T) / 2)
        projected = (eigenvectors * np.maximum(eigenvalues, 0)) @ eigenvectors.T
        trace = float(np.trace(projected))
        if trace <= 0:
            raise ValueError("degree-four seed contains a zero PSD block")
        seed_gram = projected if args.seed_mode == "aggregate" else projected / trace
        fixed_grams.append(seed_gram)
        seed_degree_six_columns.append(np.asarray(
            matrix @ degree4.pair_vector(seed_gram)
        ).ravel())
    if args.seed_mode == "aggregate":
        fixed_columns = [
            np.asarray(
                lift
                @ sum(
                    seed_degree_six_columns,
                    np.zeros(len(degree_six_reps)),
                )
            ).ravel()
        ]
    else:
        fixed_columns = [
            np.asarray(lift @ column).ravel()
            for column in seed_degree_six_columns
        ]
    fixed_grams_array = np.asarray(fixed_grams)
    print(
        f"seed-mode={args.seed_mode} fixed-columns={len(fixed_columns)}",
        flush=True,
    )

    highs = _Highs()
    require_ok(highs.setOptionValue("output_flag", False), "set output flag")
    active_solver = "ipm" if args.solver == "hybrid" else args.solver
    require_ok(highs.setOptionValue("solver", active_solver), "select solver")
    if active_solver == "simplex":
        require_ok(
            highs.setOptionValue("simplex_strategy", 1), "select dual simplex"
        )
    else:
        require_ok(
            highs.setOptionValue("ipm_optimality_tolerance", 1e-10),
            "set IPM tolerance",
        )
    require_ok(
        highs.setOptionValue("small_matrix_value", 1e-12),
        "set matrix threshold",
    )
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
        "add normalized-margin column",
    )
    jacobian_scales = np.asarray(
        [
            add_column(
                highs,
                jacobian[:, column],
                lower=-kHighsInf,
                upper=kHighsInf,
            )
            for column in range(jacobian.shape[1])
        ],
        dtype=float,
    )
    fixed_scales = np.asarray(
        [add_column(highs, column) for column in fixed_columns], dtype=float
    )

    rays: list[Ray] = []
    rays_by_block: list[list[np.ndarray]] = [[] for _ in multipliers]
    start_iteration = 0
    if args.resume:
        resume = np.load(args.resume, allow_pickle=False)
        if str(resume["schema"]) != "degree8-jacobian-sos-persistent-v1":
            raise ValueError("unsupported checkpoint schema")
        if not np.array_equal(resume["multipliers"], multipliers):
            raise ValueError("checkpoint multiplier ordering does not match")
        start_iteration = int(resume["iteration"]) + 1
        resume_blocks = np.asarray(resume["ray_blocks"], dtype=np.int16)
        resume_vectors = np.asarray(resume["ray_vectors"], dtype=float)
        resume_created = np.asarray(resume["ray_created"], dtype=np.int32)
        resume_weights = np.asarray(
            resume.get("ray_model_weights", np.zeros(len(resume_blocks))),
            dtype=float,
        )
        pruned_on_resume = 0
        for block, vector, created, weight in zip(
            resume_blocks, resume_vectors, resume_created, resume_weights
        ):
            if (
                args.prune_after >= 0
                and start_iteration - int(created) > args.prune_after
                and weight <= args.prune_weight
            ):
                pruned_on_resume += 1
                continue
            true_column = lifted_ray_column(
                lift, matrices[int(block)], vector
            )
            scale = add_column(highs, true_column)
            rays.append(Ray(int(block), vector, scale, int(created)))
            rays_by_block[int(block)].append(vector)
        print(
            f"resumed-rays={len(rays)} pruned-on-resume={pruned_on_resume} "
            f"from {args.resume}",
            flush=True,
        )

    checkpoint = args.checkpoint
    if checkpoint is None:
        checkpoint = args.output.with_suffix(".checkpoint.npz")
    jacobian_model_weights = np.zeros(jacobian.shape[1])
    fixed_model_weights = np.zeros(len(fixed_columns))
    ray_model_weights = np.zeros(len(rays))
    residual = np.full(len(target), np.nan)
    normalized_margin = float("nan")
    minimum_reduced = float("nan")

    for local_iteration in range(args.iterations):
        iteration = start_iteration + local_iteration
        solve_start = time.perf_counter()
        require_ok(highs.run(), "master solve", allow_warning=True)
        model_status = highs.modelStatusToString(highs.getModelStatus())
        if model_status != "Optimal":
            raise RuntimeError(f"master LP status is {model_status}")
        solve_seconds = time.perf_counter() - solve_start
        solution = highs.getSolution()
        values = np.asarray(solution.col_value, dtype=float)
        normalized_margin = float(values[0])
        jacobian_model_weights = values[1 : 1 + jacobian.shape[1]]
        fixed_start = 1 + jacobian.shape[1]
        fixed_model_weights = np.maximum(
            values[fixed_start : fixed_start + len(fixed_columns)], 0
        )
        ray_model_weights = np.maximum(
            values[fixed_start + len(fixed_columns) :], 0
        )
        if len(ray_model_weights) != len(rays):
            raise AssertionError("master column/ray mismatch")
        residual = (
            target.astype(float)
            - np.asarray(solution.row_value)
            + normalized_margin * multinomial
        )
        dual = -np.asarray(solution.row_dual, dtype=float)
        dual_normalization = float(dual @ multinomial)
        dual_tolerance = 2e-6 if active_solver == "ipm" else 2e-7
        dual_floor_tolerance = 2e-7 if active_solver == "ipm" else 2e-8
        if (
            dual.min() < -dual_floor_tolerance
            or abs(dual_normalization - 1) > dual_tolerance
        ):
            raise RuntimeError(
                f"invalid master dual: min={dual.min()} "
                f"dual.multinomial={dual_normalization}"
            )
        jacobian_annihilation = np.asarray(dual @ jacobian, dtype=float)
        if (
            np.max(np.abs(jacobian_annihilation / jacobian_scales))
            > dual_tolerance
        ):
            raise RuntimeError(
                "master dual does not annihilate the unrestricted Jacobian columns"
            )

        price_start = time.perf_counter()
        degree_six_dual = np.asarray(lift.T @ dual).ravel()
        # Keep only metadata for the globally best batch.  In particular, do
        # not retain a dense 94,414-entry column for every negative-priced
        # direction; selected columns are reconstructed below before insertion.
        candidate_heap: list[
            tuple[float, int, tuple[float, int, np.ndarray, float]]
        ] = []
        candidate_serial = 0
        priced_candidates = 0
        minimum_reduced = float("inf")
        negative_blocks = 0
        for block, matrix in enumerate(matrices):
            functional = np.asarray(matrix.T @ degree_six_dual).ravel()
            eigenvalues, eigenvectors = linalg.eigh(
                degree4.slack_matrix(functional),
                subset_by_index=(0, args.rays_per_block - 1),
                check_finite=False,
                driver="evr",
            )
            block_negative = False
            for eigenvalue, vector in zip(eigenvalues, eigenvectors.T):
                true_column = lifted_ray_column(lift, matrix, vector)
                scale = float(np.max(np.abs(true_column)))
                normalized_reduced = float(eigenvalue / scale)
                direct_reduced = float(dual @ true_column / scale)
                if abs(direct_reduced - normalized_reduced) > 5e-8 * (
                    1 + abs(normalized_reduced)
                ):
                    raise AssertionError("degree-eight reduced-cost mismatch")
                minimum_reduced = min(minimum_reduced, normalized_reduced)
                if normalized_reduced >= -args.reduced_cost_tolerance:
                    continue
                if any(
                    abs(float(existing @ vector)) >= args.duplicate_cosine
                    for existing in rays_by_block[block]
                ):
                    continue
                if any(
                    candidate_block == block
                    and abs(float(candidate_vector @ vector))
                    >= args.duplicate_cosine
                    for _, _, (
                        _,
                        candidate_block,
                        candidate_vector,
                        _,
                    ) in candidate_heap
                ):
                    continue
                candidate = (
                    normalized_reduced,
                    block,
                    np.asarray(vector, dtype=float).copy(),
                    scale,
                )
                entry = (-normalized_reduced, candidate_serial, candidate)
                candidate_serial += 1
                priced_candidates += 1
                if len(candidate_heap) < args.max_new_rays:
                    heapq.heappush(candidate_heap, entry)
                elif entry[0] > candidate_heap[0][0]:
                    heapq.heapreplace(candidate_heap, entry)
                block_negative = True
            negative_blocks += int(block_negative)
        price_seconds = time.perf_counter() - price_start
        info = highs.getInfo()
        normalized_residual = residual / multinomial
        print(
            f"iteration={iteration} columns={highs.getNumCol()} rays={len(rays)} "
            f"margin={normalized_margin:.12g} "
            f"margin/G-scale={normalized_margin / TARGET_DENOMINATOR:.12g} "
            f"normalized-residual={float(normalized_residual.min()):.12g} "
            f"negative-blocks={negative_blocks} reduced-min={minimum_reduced:.12g} "
            f"solver={active_solver} simplex-iters={info.simplex_iteration_count} "
            f"solve={solve_seconds:.2f}s price={price_seconds:.2f}s",
            flush=True,
        )

        if normalized_residual.min() > 1e-7:
            reconstructed = reconstruct_residual(
                target,
                jacobian,
                jacobian_scales,
                jacobian_model_weights,
                lift,
                fixed_columns,
                fixed_scales,
                fixed_model_weights,
                matrices,
                rays,
                ray_model_weights,
            )
            reconstructed_normalized = reconstructed / multinomial
            print(
                "full-column normalized residual="
                f"{float(reconstructed_normalized.min()):.12g}",
                flush=True,
            )
            if reconstructed_normalized.min() <= 1e-7:
                print(
                    "rejected apparent margin caused by solver coefficient dropping",
                    flush=True,
                )
            else:
                save_archive(
                    args.output,
                    complete=True,
                    iteration=iteration,
                    target=target,
                    multinomial=multinomial,
                    residual=reconstructed,
                    normalized_margin=normalized_margin,
                    minimum_reduced_cost=minimum_reduced,
                    jacobian_model_weights=jacobian_model_weights,
                    jacobian_scales=jacobian_scales,
                    seed_mode=args.seed_mode,
                    multipliers=multipliers,
                    fixed_grams=fixed_grams_array,
                    fixed_scales=fixed_scales,
                    fixed_model_weights=fixed_model_weights,
                    rays=rays,
                    ray_model_weights=ray_model_weights,
                )
                print(
                    f"ACCEPTED numerical degree-eight stationary certificate: "
                    f"{args.output}"
                )
                return

        if minimum_reduced >= -args.reduced_cost_tolerance:
            save_archive(
                checkpoint,
                complete=False,
                iteration=iteration,
                target=target,
                multinomial=multinomial,
                residual=residual,
                normalized_margin=normalized_margin,
                minimum_reduced_cost=minimum_reduced,
                jacobian_model_weights=jacobian_model_weights,
                jacobian_scales=jacobian_scales,
                seed_mode=args.seed_mode,
                multipliers=multipliers,
                fixed_grams=fixed_grams_array,
                fixed_scales=fixed_scales,
                fixed_model_weights=fixed_model_weights,
                rays=rays,
                ray_model_weights=ray_model_weights,
            )
            print("spectral pricing converged before reaching a positive margin")
            return

        if args.prune_after >= 0 and rays:
            delete_dynamic = [
                index
                for index, (ray, weight) in enumerate(
                    zip(rays, ray_model_weights)
                )
                if iteration - ray.created > args.prune_after
                and weight <= args.prune_weight
            ]
            if delete_dynamic:
                model_indices = np.asarray(
                    [
                        fixed_start + len(fixed_columns) + index
                        for index in delete_dynamic
                    ],
                    dtype=np.int32,
                )
                require_ok(
                    highs.deleteCols(len(model_indices), model_indices),
                    "prune inactive columns",
                )
                deleted = set(delete_dynamic)
                rays = [
                    ray for index, ray in enumerate(rays) if index not in deleted
                ]
                ray_model_weights = np.asarray(
                    [
                        weight
                        for index, weight in enumerate(ray_model_weights)
                        if index not in deleted
                    ]
                )
                rays_by_block = [[] for _ in multipliers]
                for ray in rays:
                    rays_by_block[ray.block].append(ray.vector)
                print(f"pruned={len(delete_dynamic)} retained-rays={len(rays)}")

        selected_candidates = sorted(
            (entry[2] for entry in candidate_heap), key=lambda item: item[0]
        )
        for _, block, vector, scale in selected_candidates:
            true_column = lifted_ray_column(lift, matrices[block], vector)
            actual_scale = add_column(highs, true_column)
            if not np.isclose(actual_scale, scale, rtol=1e-13, atol=0):
                raise AssertionError("inconsistent ray scaling")
            vector = np.asarray(vector, dtype=float)
            rays.append(Ray(block, vector, scale, iteration))
            rays_by_block[block].append(vector)
        ray_model_weights = np.concatenate(
            (ray_model_weights, np.zeros(len(selected_candidates)))
        )
        print(
            f"priced={priced_candidates} added={len(selected_candidates)} "
            f"total-rays={len(rays)}",
            flush=True,
        )
        if args.solver == "hybrid" and active_solver == "ipm":
            require_ok(highs.setOptionValue("solver", "simplex"), "switch solver")
            require_ok(
                highs.setOptionValue("simplex_strategy", 1),
                "select dual simplex",
            )
            active_solver = "simplex"
            print("switched solver=dual-simplex", flush=True)

        if (iteration + 1) % args.checkpoint_every == 0:
            save_archive(
                checkpoint,
                complete=False,
                iteration=iteration,
                target=target,
                multinomial=multinomial,
                residual=residual,
                normalized_margin=normalized_margin,
                minimum_reduced_cost=minimum_reduced,
                jacobian_model_weights=jacobian_model_weights,
                jacobian_scales=jacobian_scales,
                seed_mode=args.seed_mode,
                multipliers=multipliers,
                fixed_grams=fixed_grams_array,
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
        normalized_margin=normalized_margin,
        minimum_reduced_cost=minimum_reduced,
        jacobian_model_weights=jacobian_model_weights,
        jacobian_scales=jacobian_scales,
        seed_mode=args.seed_mode,
        multipliers=multipliers,
        fixed_grams=fixed_grams_array,
        fixed_scales=fixed_scales,
        fixed_model_weights=fixed_model_weights,
        rays=rays,
        ray_model_weights=ray_model_weights,
    )
    print(
        f"no positive margin within {args.iterations} master solves; "
        f"restart from {checkpoint}"
    )


if __name__ == "__main__":
    main()
