#!/usr/bin/env python3
"""Persistent column generation for the complete parity-matched n=6 cone.

This is discovery code, not a proof verifier.  It searches for

    G6 = m3^T Q0 m3
         + sum_mu x^mu m2^T Q_mu m2
         + sum_nu x^nu x^T R_nu x
         + coefficient-positive residual,

where ``mu`` runs over the 16 degree-two multiplier orbits, ``nu`` runs over
the 302 degree-four multiplier orbits, and every Gram matrix is positive
semidefinite.  This is the direct degree-six analogue of the successful n=4
and n=5 certificates.  Earlier programs in this directory priced the three
tiers separately; this program keeps one HiGHS master alive and prices all
three tiers against the same dual functional.

The expensive pure-cubic pricing oracle uses a reusable uint16 table.  Entry
``(a,b)`` is the degree-six coefficient orbit containing the product of cubic
monomials ``a`` and ``b``.  The table makes both cubic columns and cubic dual
slacks vectorized operations, avoiding repeated Python reconstruction of
group images.

Floating-point output is search evidence only.  A positive result must be
factor-rounded and reconstructed over the integers before it can support the
proof.
"""
from __future__ import annotations

import argparse
import heapq
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import linalg, sparse
from scipy.optimize._highspy._core import HighsStatus, _Highs, kHighsInf

import search_degree2_quadratic_column_n6 as degree2
import search_degree4_column_n6 as degree4
import search_pair_sos_n6 as linear
import search_sos_n6 as base


TIER_DEGREE4 = 0
TIER_DEGREE2 = 1
TIER_CUBIC = 2
TIER_NAMES = ("degree4/linear", "degree2/quadratic", "pure-cubic")


@dataclass
class Ray:
    tier: int
    block: int
    vector: np.ndarray
    scale: float
    created: int


@dataclass
class FixedColumn:
    tier: int
    block: int
    vector: np.ndarray
    column: np.ndarray
    scale: float = 0.0


def object_vector_array(vectors) -> np.ndarray:
    """Pack differently sized numeric vectors into a one-dimensional array."""
    payload = np.empty(len(vectors), dtype=object)
    for index, vector in enumerate(vectors):
        payload[index] = np.asarray(vector)
    return payload


def canonicalize(vector: np.ndarray) -> np.ndarray:
    vector = np.asarray(vector, dtype=float)
    norm = float(np.linalg.norm(vector))
    if not np.isfinite(norm) or norm <= 1e-14:
        raise ValueError("cannot canonicalize a zero or nonfinite vector")
    result = vector / norm
    pivot = int(np.argmax(np.abs(result)))
    if result[pivot] < 0:
        result = -result
    return result


def is_duplicate(
    vector: np.ndarray, existing: list[np.ndarray], cosine: float
) -> bool:
    return any(abs(float(vector @ other)) >= cosine for other in existing)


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
    values = np.asarray(column[indices] / scale, dtype=float)
    require_ok(
        highs.addCol(cost, lower, upper, len(indices), indices, values),
        "addCol",
        allow_warning=True,
    )
    return scale


def build_or_load_cubic_pair_orbits(
    path: Path,
    cubic_monomials: np.ndarray,
    degree_six_orbits: np.ndarray,
    *,
    block_size: int,
) -> np.ndarray:
    """Return orbit(product(m3[a],m3[b])) as an mmap-backed uint16 matrix."""
    count = len(cubic_monomials)
    expected_bytes = count * count * np.dtype(np.uint16).itemsize
    if path.exists():
        table = np.load(path, mmap_mode="r")
        if table.shape != (count, count) or table.dtype != np.uint16:
            raise ValueError(f"invalid cubic-pair orbit cache {path}")
        if path.stat().st_size < expected_bytes:
            raise ValueError(f"truncated cubic-pair orbit cache {path}")
        print(f"loaded cubic-pair orbit cache={path}", flush=True)
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_suffix(path.suffix + ".tmp")
        table_write = np.lib.format.open_memmap(
            temporary,
            mode="w+",
            dtype=np.uint16,
            shape=(count, count),
        )
        started = time.perf_counter()
        for start in range(0, count, block_size):
            end = min(start + block_size, count)
            left = np.repeat(cubic_monomials[start:end], count, axis=0)
            right = np.tile(cubic_monomials, (end - start, 1))
            products = np.concatenate((left, right), axis=1)
            products.sort(axis=1)
            ranks = base.rank_multisets(products, base.NV)
            rows = degree_six_orbits[ranks]
            if int(rows.max()) > np.iinfo(np.uint16).max:
                raise AssertionError("degree-six orbit id does not fit uint16")
            table_write[start:end] = rows.reshape(end - start, count)
            if end == count or end % (8 * block_size) == 0:
                print(
                    f"built cubic-pair rows {end}/{count} "
                    f"elapsed={time.perf_counter() - started:.1f}s",
                    flush=True,
                )
        table_write.flush()
        del table_write
        temporary.replace(path)
        table = np.load(path, mmap_mode="r")
        print(f"wrote cubic-pair orbit cache={path}", flush=True)
    # Cheap corruption and convention checks.
    sample = np.linspace(0, count - 1, 31, dtype=int)
    if not np.array_equal(table[np.ix_(sample, sample)], table[np.ix_(sample, sample)].T):
        raise ValueError("cubic-pair orbit cache is not symmetric")
    if int(np.max(table[np.ix_(sample, sample)])) >= int(degree_six_orbits.max()) + 1:
        raise ValueError("cubic-pair orbit cache contains an invalid row")
    return table


def cubic_column(
    vector: np.ndarray,
    pair_orbits: np.ndarray,
    orbit_factors: np.ndarray,
    orbit_count: int,
    *,
    block_size: int,
) -> np.ndarray:
    """Coefficient column of the full-group average of a cubic square."""
    vector = np.asarray(vector, dtype=float)
    result = np.zeros(orbit_count, dtype=float)
    for start in range(0, len(vector), block_size):
        end = min(start + block_size, len(vector))
        rows = np.asarray(pair_orbits[start:end], dtype=np.int32)
        products = vector[start:end, None] * vector[None, :]
        weights = products * orbit_factors[rows]
        result += np.bincount(
            rows.ravel(), weights=weights.ravel(), minlength=orbit_count
        )
    return result


def cubic_slack(
    dual: np.ndarray,
    pair_orbits: np.ndarray,
    orbit_factors: np.ndarray,
    *,
    dual_tolerance: float,
    block_size: int,
) -> sparse.csr_array:
    """Build the pure-cubic dual slack from the cached product-orbit table."""
    coefficients = np.asarray(dual * orbit_factors, dtype=float)
    coefficients[np.abs(dual) <= dual_tolerance] = 0.0
    row_parts: list[np.ndarray] = []
    column_parts: list[np.ndarray] = []
    data_parts: list[np.ndarray] = []
    count = pair_orbits.shape[0]
    for start in range(0, count, block_size):
        end = min(start + block_size, count)
        rows = np.asarray(pair_orbits[start:end], dtype=np.int32)
        values = coefficients[rows]
        local_row, column = np.nonzero(values)
        if not len(local_row):
            continue
        row_parts.append((local_row + start).astype(np.int32, copy=False))
        column_parts.append(column.astype(np.int32, copy=False))
        data_parts.append(values[local_row, column])
    if not data_parts:
        return sparse.csr_array((count, count), dtype=float)
    result = sparse.coo_array(
        (
            np.concatenate(data_parts),
            (np.concatenate(row_parts), np.concatenate(column_parts)),
        ),
        shape=(count, count),
    ).tocsr()
    # The cache is symmetric, so this should only remove roundoff asymmetry.
    return sparse.csr_array((result + result.T) * 0.5)


def degree4_column(matrix: sparse.csr_array, vector: np.ndarray) -> np.ndarray:
    gram = np.multiply.outer(vector, vector)
    return np.asarray(matrix @ degree4.pair_vector(gram)).ravel()


def degree2_column(matrix: sparse.csr_array, vector: np.ndarray) -> np.ndarray:
    return np.asarray(matrix @ degree2.ray_upper(vector)).ravel()


def dynamic_column(
    ray: Ray,
    degree4_matrices: list[sparse.csr_array],
    degree2_matrices: list[sparse.csr_array],
    pair_orbits: np.ndarray,
    orbit_factors: np.ndarray,
    orbit_count: int,
    cubic_block_size: int,
) -> np.ndarray:
    if ray.tier == TIER_DEGREE4:
        return degree4_column(degree4_matrices[ray.block], ray.vector)
    if ray.tier == TIER_DEGREE2:
        return degree2_column(degree2_matrices[ray.block], ray.vector)
    if ray.tier == TIER_CUBIC:
        return cubic_column(
            ray.vector,
            pair_orbits,
            orbit_factors,
            orbit_count,
            block_size=cubic_block_size,
        )
    raise AssertionError(f"unknown ray tier {ray.tier}")


def projected_degree4_seed(
    path: Path,
    multipliers: np.ndarray,
    matrices: list[sparse.csr_array],
) -> list[FixedColumn]:
    seed = np.load(path, allow_pickle=False)
    if not np.array_equal(seed["multipliers"], multipliers):
        raise ValueError("degree-four seed multiplier ordering does not match")
    coordinates = np.asarray(seed["gram_coordinates"], dtype=float)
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
    result: list[FixedColumn] = []
    for block, (matrix, gram) in enumerate(zip(matrices, coordinates[:, full_index])):
        eigenvalues, eigenvectors = np.linalg.eigh((gram + gram.T) / 2)
        projected = (eigenvectors * np.maximum(eigenvalues, 0)) @ eigenvectors.T
        trace = float(np.trace(projected))
        if trace <= 1e-14:
            continue
        projected /= trace
        column = np.asarray(matrix @ degree4.pair_vector(projected)).ravel()
        # A flattened Gram is retained solely so a positive archive contains
        # the complete seed proof object; it is not used by duplicate checks.
        result.append(FixedColumn(TIER_DEGREE4, block, projected.ravel(), column))
    return result


def degree2_seed_columns(
    paths: list[Path],
    matrices: list[sparse.csr_array],
    duplicate_cosine: float,
) -> tuple[list[FixedColumn], list[list[np.ndarray]]]:
    result: list[FixedColumn] = []
    vectors_by_block: list[list[np.ndarray]] = [[] for _ in matrices]
    for path in paths:
        seed = np.load(path, allow_pickle=False)
        if "factors" not in seed or "factor_blocks" not in seed:
            raise ValueError(f"degree-two seed {path} has no factor rays")
        for raw_block, raw_vector in zip(seed["factor_blocks"], seed["factors"]):
            block = int(raw_block)
            vector = canonicalize(raw_vector)
            if is_duplicate(vector, vectors_by_block[block], duplicate_cosine):
                continue
            column = degree2_column(matrices[block], vector)
            result.append(FixedColumn(TIER_DEGREE2, block, vector, column))
            vectors_by_block[block].append(vector)
    return result, vectors_by_block


def cubic_seed_columns(
    paths: list[Path],
    pair_orbits: np.ndarray,
    orbit_factors: np.ndarray,
    orbit_count: int,
    *,
    duplicate_cosine: float,
    weight_tolerance: float,
    block_size: int,
) -> tuple[list[FixedColumn], list[np.ndarray]]:
    result: list[FixedColumn] = []
    vectors: list[np.ndarray] = []
    for path in paths:
        seed = np.load(path, allow_pickle=False)
        if "cubic_vectors" not in seed:
            raise ValueError(f"cubic seed {path} has no cubic vectors")
        raw_vectors = np.asarray(seed["cubic_vectors"], dtype=float)
        keep = np.ones(len(raw_vectors), dtype=bool)
        if "cubic_weights" in seed and len(seed["cubic_weights"]) == len(raw_vectors):
            keep = np.asarray(seed["cubic_weights"], dtype=float) > weight_tolerance
        elif "weights" in seed and "degree_four_multipliers" in seed:
            offset = len(seed["degree_four_multipliers"])
            weights = np.asarray(seed["weights"], dtype=float)
            if len(weights) == offset + len(raw_vectors):
                keep = weights[offset:] > weight_tolerance
        for raw_vector in raw_vectors[keep]:
            vector = canonicalize(raw_vector)
            if is_duplicate(vector, vectors, duplicate_cosine):
                continue
            column = cubic_column(
                vector,
                pair_orbits,
                orbit_factors,
                orbit_count,
                block_size=block_size,
            )
            result.append(FixedColumn(TIER_CUBIC, 0, vector, column))
            vectors.append(vector)
            print(f"built cubic seed column {len(vectors)}", flush=True)
    return result, vectors


def save_archive(
    path: Path,
    *,
    complete: bool,
    iteration: int,
    target: np.ndarray,
    residual: np.ndarray,
    margin: float,
    minimum_reduced: np.ndarray,
    fixed: list[FixedColumn],
    fixed_model_weights: np.ndarray,
    rays: list[Ray],
    ray_model_weights: np.ndarray,
) -> None:
    if len(fixed) != len(fixed_model_weights) or len(rays) != len(ray_model_weights):
        raise AssertionError("column/weight mismatch while saving")
    if any(np.asarray(item.column).shape != target.shape for item in fixed):
        raise AssertionError("fixed-column/target shape mismatch while saving")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".tmp.npz")
    fixed_columns = (
        np.stack([np.asarray(item.column, dtype=float) for item in fixed])
        if fixed
        else np.empty((0, len(target)), dtype=float)
    )
    np.savez_compressed(
        temporary,
        schema=np.asarray("complete-degree6-persistent-v1"),
        complete=np.asarray(complete),
        iteration=np.asarray(iteration, dtype=np.int32),
        target=target,
        residual=residual,
        margin=np.asarray(margin),
        minimum_reduced=np.asarray(minimum_reduced),
        fixed_tiers=np.asarray([item.tier for item in fixed], dtype=np.int8),
        fixed_blocks=np.asarray([item.block for item in fixed], dtype=np.int16),
        fixed_vectors=object_vector_array([item.vector for item in fixed]),
        fixed_columns=fixed_columns,
        fixed_scales=np.asarray([item.scale for item in fixed]),
        fixed_model_weights=fixed_model_weights,
        fixed_weights=fixed_model_weights
        / np.asarray([item.scale for item in fixed]),
        ray_tiers=np.asarray([ray.tier for ray in rays], dtype=np.int8),
        ray_blocks=np.asarray([ray.block for ray in rays], dtype=np.int16),
        ray_vectors=object_vector_array([ray.vector for ray in rays]),
        ray_scales=np.asarray([ray.scale for ray in rays]),
        ray_created=np.asarray([ray.created for ray in rays], dtype=np.int32),
        ray_model_weights=ray_model_weights,
        ray_weights=ray_model_weights / np.asarray([ray.scale for ray in rays]),
    )
    temporary.replace(path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("degree4_seed", type=Path)
    parser.add_argument("--degree2-seed", type=Path, action="append", default=[])
    parser.add_argument("--cubic-seed", type=Path, action="append", default=[])
    parser.add_argument("--iterations", type=int, default=20)
    parser.add_argument("--degree4-rays-per-block", type=int, default=1)
    parser.add_argument("--degree2-rays-per-block", type=int, default=2)
    parser.add_argument("--cubic-rays", type=int, default=3)
    parser.add_argument("--max-new-rays", type=int, default=80)
    parser.add_argument("--reduced-cost-tolerance", type=float, default=1e-9)
    parser.add_argument("--dual-support-tolerance", type=float, default=1e-11)
    parser.add_argument("--duplicate-cosine", type=float, default=1 - 1e-10)
    parser.add_argument("--seed-weight-tolerance", type=float, default=1e-12)
    parser.add_argument("--prune-after", type=int, default=3)
    parser.add_argument("--prune-weight", type=float, default=1e-11)
    parser.add_argument(
        "--solver", choices=("simplex", "ipm", "hybrid"), default="hybrid"
    )
    parser.add_argument("--threads", type=int, default=0)
    parser.add_argument("--resume", type=Path)
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--checkpoint-every", type=int, default=1)
    parser.add_argument(
        "--cubic-pair-cache",
        type=Path,
        default=Path("/tmp/n6_cubic_pair_orbits.npy"),
    )
    parser.add_argument("--cubic-cache-block", type=int, default=64)
    parser.add_argument("--cubic-operation-block", type=int, default=64)
    parser.add_argument(
        "--output", type=Path, default=Path("n6_complete_degree6_search.npz")
    )
    args = parser.parse_args()
    if min(
        args.iterations,
        args.degree4_rays_per_block,
        args.degree2_rays_per_block,
        args.cubic_rays,
        args.max_new_rays,
        args.checkpoint_every,
        args.cubic_cache_block,
        args.cubic_operation_block,
    ) < 1:
        parser.error("iteration, ray, checkpoint, and block counts must be positive")

    setup_start = time.perf_counter()
    base.verify_ranking()
    group = base.variable_group()
    _, degree2_multipliers, _ = base.monomial_orbits(2, group)
    _, degree4_multipliers, _ = base.monomial_orbits(4, group)
    degree_six_orbits, degree_six_reps, degree_six_sizes = base.monomial_orbits(6, group)
    if not (
        len(degree2_multipliers) == 16
        and len(degree4_multipliers) == 302
        and len(degree_six_reps) == 5605
    ):
        raise AssertionError("unexpected symmetry counts")
    target = base.target_coefficients(degree_six_reps)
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
    pair_orbits = build_or_load_cubic_pair_orbits(
        args.cubic_pair_cache,
        cubic_monomials,
        degree_six_orbits,
        block_size=args.cubic_cache_block,
    )
    orbit_factors = len(group) / degree_six_sizes.astype(float)
    print(
        f"rows={len(target)} degree4-blocks={len(degree4_matrices)} "
        f"degree2-blocks={len(degree2_matrices)} cubics={len(cubic_monomials)} "
        f"setup={time.perf_counter() - setup_start:.1f}s",
        flush=True,
    )

    fixed = projected_degree4_seed(
        args.degree4_seed, degree4_multipliers, degree4_matrices
    )
    degree2_fixed, degree2_vectors = degree2_seed_columns(
        args.degree2_seed, degree2_matrices, args.duplicate_cosine
    )
    degree2_fixed_vectors = [list(vectors) for vectors in degree2_vectors]
    fixed.extend(degree2_fixed)
    cubic_fixed, cubic_vectors = cubic_seed_columns(
        args.cubic_seed,
        pair_orbits,
        orbit_factors,
        len(target),
        duplicate_cosine=args.duplicate_cosine,
        weight_tolerance=args.seed_weight_tolerance,
        block_size=args.cubic_operation_block,
    )
    cubic_fixed_vectors = list(cubic_vectors)
    fixed.extend(cubic_fixed)
    print(
        "fixed columns "
        + ", ".join(
            f"{TIER_NAMES[tier]}={sum(item.tier == tier for item in fixed)}"
            for tier in range(3)
        ),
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
            target,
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
            np.ones(len(target)),
        ),
        "add margin column",
    )
    for item in fixed:
        item.scale = add_column(highs, item.column)

    degree4_vectors: list[list[np.ndarray]] = [[] for _ in degree4_matrices]
    rays: list[Ray] = []
    start_iteration = 0
    if args.resume:
        resume = np.load(args.resume, allow_pickle=True)
        if str(resume["schema"]) != "complete-degree6-persistent-v1":
            raise ValueError("unsupported checkpoint schema")
        start_iteration = int(resume["iteration"]) + 1
        resume_tiers = np.asarray(resume["ray_tiers"], dtype=np.int8)
        resume_blocks = np.asarray(resume["ray_blocks"], dtype=np.int16)
        resume_vectors = resume["ray_vectors"]
        resume_created = np.asarray(resume["ray_created"], dtype=np.int32)
        resume_weights = np.asarray(
            resume.get("ray_model_weights", np.zeros(len(resume_tiers))), dtype=float
        )
        pruned = 0
        for tier, block, raw_vector, created, weight in zip(
            resume_tiers,
            resume_blocks,
            resume_vectors,
            resume_created,
            resume_weights,
        ):
            if (
                args.prune_after >= 0
                and start_iteration - int(created) > args.prune_after
                and weight <= args.prune_weight
            ):
                pruned += 1
                continue
            vector = canonicalize(raw_vector)
            probe = Ray(int(tier), int(block), vector, 0.0, int(created))
            column = dynamic_column(
                probe,
                degree4_matrices,
                degree2_matrices,
                pair_orbits,
                orbit_factors,
                len(target),
                args.cubic_operation_block,
            )
            probe.scale = add_column(highs, column)
            rays.append(probe)
            if probe.tier == TIER_DEGREE4:
                degree4_vectors[probe.block].append(vector)
            elif probe.tier == TIER_DEGREE2:
                degree2_vectors[probe.block].append(vector)
            else:
                cubic_vectors.append(vector)
        print(
            f"resumed dynamic rays={len(rays)} pruned-on-resume={pruned}", flush=True
        )

    checkpoint = args.checkpoint or args.output.with_suffix(".checkpoint.npz")
    fixed_model_weights = np.zeros(len(fixed))
    ray_model_weights = np.zeros(len(rays))
    residual = np.full(len(target), np.nan)
    margin = float("nan")
    minimum_reduced = np.full(3, np.nan)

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
        margin = float(values[0])
        fixed_model_weights = np.maximum(values[1 : 1 + len(fixed)], 0)
        ray_model_weights = np.maximum(values[1 + len(fixed) :], 0)
        if len(ray_model_weights) != len(rays):
            raise AssertionError("master column/ray mismatch")
        residual = target - np.asarray(solution.row_value) + margin
        dual = -np.asarray(solution.row_dual, dtype=float)
        dual_tolerance = 2e-6 if active_solver == "ipm" else 2e-7
        dual_floor = 2e-7 if active_solver == "ipm" else 2e-8
        if dual.min() < -dual_floor or abs(float(dual.sum()) - 1) > dual_tolerance:
            raise RuntimeError(
                f"invalid master dual min={dual.min()} sum={dual.sum()}"
            )

        price_start = time.perf_counter()
        candidates: list[tuple[float, int, int, np.ndarray, float]] = []
        minimum_reduced = np.full(3, np.inf)
        negative_blocks = np.zeros(3, dtype=int)

        for block, matrix in enumerate(degree4_matrices):
            functional = np.asarray(matrix.T @ dual).ravel()
            eigenvalues, eigenvectors = linalg.eigh(
                degree4.slack_matrix(functional),
                subset_by_index=(0, args.degree4_rays_per_block - 1),
                check_finite=False,
                driver="evr",
            )
            block_negative = False
            for eigenvalue, raw_vector in zip(eigenvalues, eigenvectors.T):
                vector = canonicalize(raw_vector)
                column = degree4_column(matrix, vector)
                scale = float(np.max(np.abs(column)))
                reduced = float(dual @ column / scale)
                expected = float(eigenvalue / scale)
                if abs(reduced - expected) > 5e-8 * (1 + abs(expected)):
                    raise AssertionError("degree-four reduced-cost mismatch")
                minimum_reduced[TIER_DEGREE4] = min(
                    minimum_reduced[TIER_DEGREE4], reduced
                )
                if reduced < -args.reduced_cost_tolerance and not is_duplicate(
                    vector, degree4_vectors[block], args.duplicate_cosine
                ):
                    candidates.append((reduced, TIER_DEGREE4, block, vector, scale))
                    block_negative = True
            negative_blocks[TIER_DEGREE4] += int(block_negative)

        for block, matrix in enumerate(degree2_matrices):
            functional = np.asarray(matrix.T @ dual).ravel()
            eigenvalues, eigenvectors = linalg.eigh(
                degree2.slack_matrix(functional),
                subset_by_index=(0, args.degree2_rays_per_block - 1),
                check_finite=False,
                driver="evr",
            )
            block_negative = False
            for eigenvalue, raw_vector in zip(eigenvalues, eigenvectors.T):
                vector = canonicalize(raw_vector)
                column = degree2_column(matrix, vector)
                scale = float(np.max(np.abs(column)))
                reduced = float(dual @ column / scale)
                expected = float(eigenvalue / scale)
                if abs(reduced - expected) > 5e-8 * (1 + abs(expected)):
                    raise AssertionError("degree-two reduced-cost mismatch")
                minimum_reduced[TIER_DEGREE2] = min(
                    minimum_reduced[TIER_DEGREE2], reduced
                )
                if reduced < -args.reduced_cost_tolerance and not is_duplicate(
                    vector, degree2_vectors[block], args.duplicate_cosine
                ):
                    candidates.append((reduced, TIER_DEGREE2, block, vector, scale))
                    block_negative = True
            negative_blocks[TIER_DEGREE2] += int(block_negative)

        slack_start = time.perf_counter()
        cubic_matrix = cubic_slack(
            dual,
            pair_orbits,
            orbit_factors,
            dual_tolerance=args.dual_support_tolerance,
            block_size=args.cubic_operation_block,
        )
        if cubic_matrix.nnz:
            cubic_eigenvalues, cubic_eigenvectors = sparse.linalg.eigsh(
                cubic_matrix,
                k=args.cubic_rays,
                which="SA",
                tol=1e-8,
            )
            order = np.argsort(cubic_eigenvalues)
            for index in order:
                vector = canonicalize(cubic_eigenvectors[:, index])
                column = cubic_column(
                    vector,
                    pair_orbits,
                    orbit_factors,
                    len(target),
                    block_size=args.cubic_operation_block,
                )
                scale = float(np.max(np.abs(column)))
                reduced = float(dual @ column / scale)
                expected = float(cubic_eigenvalues[index] / scale)
                if abs(reduced - expected) > 2e-7 * (1 + abs(expected)):
                    raise AssertionError(
                        f"cubic reduced-cost mismatch {reduced} != {expected}"
                    )
                minimum_reduced[TIER_CUBIC] = min(
                    minimum_reduced[TIER_CUBIC], reduced
                )
                if reduced < -args.reduced_cost_tolerance and not is_duplicate(
                    vector, cubic_vectors, args.duplicate_cosine
                ):
                    candidates.append((reduced, TIER_CUBIC, 0, vector, scale))
                    negative_blocks[TIER_CUBIC] = 1
        else:
            minimum_reduced[TIER_CUBIC] = 0.0
        cubic_seconds = time.perf_counter() - slack_start
        price_seconds = time.perf_counter() - price_start

        info = highs.getInfo()
        print(
            f"iteration={iteration} columns={highs.getNumCol()} dynamic={len(rays)} "
            f"active={int(np.count_nonzero(values[1:] > 1e-11))} "
            f"margin={margin:.12g} residual={float(residual.min()):.12g} "
            f"negative-blocks={negative_blocks.tolist()} "
            f"reduced-min={minimum_reduced.tolist()} cubic-nnz={cubic_matrix.nnz} "
            f"solver={active_solver} simplex-iters={info.simplex_iteration_count} "
            f"solve={solve_seconds:.2f}s price={price_seconds:.2f}s "
            f"cubic={cubic_seconds:.2f}s",
            flush=True,
        )

        if residual.min() > 1e-7:
            reconstructed = target.copy()
            for item, weight in zip(fixed, fixed_model_weights):
                reconstructed -= (weight / item.scale) * item.column
            for ray, weight in zip(rays, ray_model_weights):
                reconstructed -= (weight / ray.scale) * dynamic_column(
                    ray,
                    degree4_matrices,
                    degree2_matrices,
                    pair_orbits,
                    orbit_factors,
                    len(target),
                    args.cubic_operation_block,
                )
            print(f"full-column residual={float(reconstructed.min()):.12g}", flush=True)
            if reconstructed.min() > 1e-7:
                save_archive(
                    args.output,
                    complete=True,
                    iteration=iteration,
                    target=target,
                    residual=reconstructed,
                    margin=margin,
                    minimum_reduced=minimum_reduced,
                    fixed=fixed,
                    fixed_model_weights=fixed_model_weights,
                    rays=rays,
                    ray_model_weights=ray_model_weights,
                )
                print(f"ACCEPTED numerical complete degree-six certificate: {args.output}")
                return

        if np.all(minimum_reduced >= -args.reduced_cost_tolerance):
            save_archive(
                checkpoint,
                complete=False,
                iteration=iteration,
                target=target,
                residual=residual,
                margin=margin,
                minimum_reduced=minimum_reduced,
                fixed=fixed,
                fixed_model_weights=fixed_model_weights,
                rays=rays,
                ray_model_weights=ray_model_weights,
            )
            print("all three spectral pricing oracles converged at a negative margin")
            return

        if args.prune_after >= 0 and rays:
            delete_dynamic = [
                index
                for index, (ray, weight) in enumerate(zip(rays, ray_model_weights))
                if iteration - ray.created > args.prune_after
                and weight <= args.prune_weight
            ]
            if delete_dynamic:
                model_indices = np.asarray(
                    [1 + len(fixed) + index for index in delete_dynamic], dtype=np.int32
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
                degree4_vectors = [[] for _ in degree4_matrices]
                dynamic_degree2 = [[] for _ in degree2_matrices]
                dynamic_cubic: list[np.ndarray] = []
                for ray in rays:
                    if ray.tier == TIER_DEGREE4:
                        degree4_vectors[ray.block].append(ray.vector)
                    elif ray.tier == TIER_DEGREE2:
                        dynamic_degree2[ray.block].append(ray.vector)
                    else:
                        dynamic_cubic.append(ray.vector)
                degree2_vectors = [
                    list(fixed_vectors) + dynamic_vectors
                    for fixed_vectors, dynamic_vectors in zip(
                        degree2_fixed_vectors,
                        dynamic_degree2,
                    )
                ]
                cubic_vectors = list(cubic_fixed_vectors) + dynamic_cubic
                print(f"pruned={len(delete_dynamic)} retained-dynamic={len(rays)}")

        # Keep the globally best rays so one large family cannot swamp the LP.
        selected = heapq.nsmallest(args.max_new_rays, candidates, key=lambda item: item[0])
        added = 0
        for _, tier, block, vector, expected_scale in selected:
            if tier == TIER_DEGREE4:
                existing = degree4_vectors[block]
            elif tier == TIER_DEGREE2:
                existing = degree2_vectors[block]
            else:
                existing = cubic_vectors
            if is_duplicate(vector, existing, args.duplicate_cosine):
                continue
            probe = Ray(tier, block, vector, 0.0, iteration)
            column = dynamic_column(
                probe,
                degree4_matrices,
                degree2_matrices,
                pair_orbits,
                orbit_factors,
                len(target),
                args.cubic_operation_block,
            )
            scale = add_column(highs, column)
            if not np.isclose(scale, expected_scale, rtol=1e-12, atol=0):
                raise AssertionError("inconsistent candidate column scale")
            probe.scale = scale
            rays.append(probe)
            existing.append(vector)
            added += 1
        ray_model_weights = np.concatenate((ray_model_weights, np.zeros(added)))
        print(f"priced-candidates={len(candidates)} added={added} total-dynamic={len(rays)}", flush=True)
        if not added:
            print("no nonduplicate negative-priced ray could be added")
            return

        if args.solver == "hybrid" and active_solver == "ipm":
            require_ok(highs.setOptionValue("solver", "simplex"), "switch solver")
            require_ok(highs.setOptionValue("simplex_strategy", 1), "select dual simplex")
            active_solver = "simplex"
            print("switched solver=dual-simplex", flush=True)

        if (iteration + 1) % args.checkpoint_every == 0:
            save_archive(
                checkpoint,
                complete=False,
                iteration=iteration,
                target=target,
                residual=residual,
                margin=margin,
                minimum_reduced=minimum_reduced,
                fixed=fixed,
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
        residual=residual,
        margin=margin,
        minimum_reduced=minimum_reduced,
        fixed=fixed,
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
