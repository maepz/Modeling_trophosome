"""Nested terminal-lobule sampling for the Phase 0 saturation experiment.

Each host is simulated once with the largest requested terminal-lobule sample.
Smaller samples are deterministic, randomly ordered subsets of that parent
sample.  This separates uncertainty caused by sampling too few lobules from
biological variation among independently simulated hosts.
"""

from __future__ import annotations

import json
import math
import os
import tempfile
from collections import defaultdict
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from trophosome.phase0_multilobule_selection import (
    MILESTONE_NAMES,
    HostStructureSummary,
    MultiLobuleHostResult,
    _flatten_populations,
    _pair_coordinates,
    _simulation_seed,
    _topology_seed,
    design_conditions,
    simulate_sampled_terminal_host,
    summarize_terminal_collection,
)
from trophosome.phase0_recurrent_selection import (
    DEFAULT_MASTER_SEED,
    FocalPopulation,
    RecurrentSelectionCondition,
    _design_hash,
    _write_csv,
)

IntArray = NDArray[np.int64]

SATURATION_SCHEMA_VERSION = "1.0.0"
DEFAULT_Q_VALUES = (16, 32, 64, 128)
DEFAULT_REPETITIONS = 32


@dataclass(frozen=True)
class SaturationBlockTask:
    condition: RecurrentSelectionCondition
    repetitions: int
    q_values: tuple[int, ...]
    master_seed: int
    seed_block: int
    output_path: str


def validate_q_values(
    q_values: Sequence[int], *, available: int | None = None
) -> tuple[int, ...]:
    """Return a strictly increasing tuple of valid nested sample sizes."""

    values = tuple(int(value) for value in q_values)
    if not values or any(value < 2 for value in values):
        raise ValueError("q values must contain integers of at least two")
    if tuple(sorted(set(values))) != values:
        raise ValueError("q values must be unique and strictly increasing")
    if available is not None and values[-1] > available:
        raise ValueError("largest q exceeds the number of terminal lobules")
    return values


def nested_terminal_sample(
    depth: int,
    maximum_q: int,
    rng: np.random.Generator,
) -> tuple[IntArray, IntArray]:
    """Draw terminals once and return sorted addresses plus random sample ranks."""

    available = 1 << depth
    if not 2 <= maximum_q <= available:
        raise ValueError("maximum q is outside the architecture")
    ordered = rng.choice(available, size=maximum_q, replace=False).astype(np.int64)
    order = np.argsort(ordered)
    addresses = ordered[order]
    sample_rank = order.astype(np.int64, copy=False)
    if not np.array_equal(np.sort(sample_rank), np.arange(maximum_q)):
        raise RuntimeError("nested terminal ranks are not a permutation")
    return addresses, sample_rank


def _simulate_host(
    condition: RecurrentSelectionCondition,
    maximum_q: int,
    master_seed: int,
    seed_block: int,
    replicate_index: int,
) -> tuple[MultiLobuleHostResult, IntArray, IntArray]:
    addresses, sample_rank = nested_terminal_sample(
        condition.depth,
        maximum_q,
        np.random.default_rng(
            _topology_seed(condition, master_seed, seed_block, replicate_index)
        ),
    )
    result = simulate_sampled_terminal_host(
        condition,
        maximum_q,
        np.random.default_rng(
            _simulation_seed(condition, master_seed, seed_block, replicate_index)
        ),
        terminal_addresses=addresses,
    )
    return result, addresses, sample_rank


def simulate_saturation_block(
    condition: RecurrentSelectionCondition,
    repetitions: int,
    q_values: Sequence[int] = DEFAULT_Q_VALUES,
    *,
    master_seed: int = DEFAULT_MASTER_SEED,
    seed_block: int = 0,
) -> dict[str, NDArray[Any]]:
    """Simulate one condition block at maximum q and preserve nested ranks."""

    if repetitions < 1:
        raise ValueError("repetitions must be positive")
    values = validate_q_values(q_values, available=1 << condition.depth)
    maximum_q = values[-1]
    simulated = [
        _simulate_host(
            condition,
            maximum_q,
            master_seed,
            seed_block,
            replicate_index,
        )
        for replicate_index in range(repetitions)
    ]
    results = [item[0] for item in simulated]
    arrays: dict[str, NDArray[Any]] = {
        "replicate_index": np.arange(repetitions, dtype=np.int64),
        "terminal_address": np.stack([item[1] for item in simulated]),
        "terminal_sample_rank": np.stack([item[2] for item in simulated]),
        "total_mutations": np.asarray(
            [item.counters.mutations for item in results], dtype=np.int64
        ),
        "explicit_wf_generations": np.asarray(
            [item.counters.explicit_wf_generations for item in results],
            dtype=np.int64,
        ),
        "skipped_wf_generations": np.asarray(
            [item.counters.skipped_wf_generations for item in results],
            dtype=np.int64,
        ),
        "branch_partitions": np.asarray(
            [item.counters.branch_partitions for item in results], dtype=np.int64
        ),
        "maximum_richness": np.asarray(
            [item.counters.maximum_richness for item in results], dtype=np.int64
        ),
        "elapsed_seconds": np.asarray(
            [item.elapsed_seconds for item in results], dtype=np.float64
        ),
    }
    for field_name in HostStructureSummary.__dataclass_fields__:
        arrays[f"host_maxq_{field_name}"] = np.asarray(
            [getattr(item.host_summary, field_name) for item in results]
        )

    snapshots: list[tuple[int, int, str, int, FocalPopulation]] = []
    for replicate_index, result in enumerate(results):
        for terminal in result.terminals:
            snapshots.extend(
                (
                    (
                        replicate_index,
                        terminal.terminal_id,
                        MILESTONE_NAMES[0],
                        terminal.birth_generation,
                        terminal.birth,
                    ),
                    (
                        replicate_index,
                        terminal.terminal_id,
                        MILESTONE_NAMES[1],
                        terminal.mature_generation,
                        terminal.mature,
                    ),
                    (
                        replicate_index,
                        terminal.terminal_id,
                        MILESTONE_NAMES[2],
                        terminal.death_generation,
                        terminal.death,
                    ),
                )
            )
    arrays.update(_flatten_populations(snapshots))

    arrays["pair_replicate_index"] = np.asarray(
        [replicate for replicate, result in enumerate(results) for _ in result.pairs],
        dtype=np.int64,
    )
    for name in ("terminal_i", "terminal_j", "shared_branch_depth"):
        arrays[f"pair_{name}"] = np.asarray(
            [getattr(pair, name) for result in results for pair in result.pairs],
            dtype=np.int64,
        )
    arrays["pair_total_variation"] = np.asarray(
        [pair.total_variation for result in results for pair in result.pairs],
        dtype=np.float64,
    )
    return arrays


def initialize_saturation_output(
    output_dir: Path,
    conditions: Sequence[RecurrentSelectionCondition],
    *,
    q_values: Sequence[int] = DEFAULT_Q_VALUES,
    master_seed: int = DEFAULT_MASTER_SEED,
) -> dict[str, Any]:
    """Create or validate the immutable experiment manifest."""

    values = validate_q_values(q_values)
    manifest = {
        "schema_version": SATURATION_SCHEMA_VERSION,
        "design": "phase0_nested_lobule_saturation_v1",
        "design_hash": _design_hash(conditions),
        "condition_count": len(conditions),
        "master_seed": master_seed,
        "q_values": list(values),
        "maximum_q": values[-1],
        "topology_pairing": "shared_between_neutral_and_selected_arms",
        "nested_sampling": "random_rank_prefixes_from_one_maximum_q_host",
        "full_pairwise_export": False,
    }
    path = output_dir / "manifest.json"
    if path.is_file():
        observed = json.loads(path.read_text(encoding="utf-8"))
        if observed != manifest:
            raise RuntimeError("existing lobule-saturation manifest differs")
        return manifest
    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", dir=output_dir, delete=False, encoding="utf-8"
    ) as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
        temporary = Path(handle.name)
    os.replace(temporary, path)
    condition_rows: list[dict[str, object]] = []
    for condition in conditions:
        row = asdict(condition)
        row["split_generations"] = ";".join(
            str(value) for value in condition.split_generations
        )
        condition_rows.append(row)
    _write_csv(output_dir / "conditions.csv", condition_rows)
    (output_dir / "blocks").mkdir(exist_ok=True)
    return manifest


def saturation_block_path(output_dir: Path, condition_id: str, seed_block: int) -> Path:
    return output_dir / "blocks" / condition_id / f"seed-block-{seed_block:05d}.npz"


def validate_saturation_block(
    path: Path,
    condition_id: str,
    seed_block: int,
    *,
    repetitions: int | None = None,
    q_values: Sequence[int] | None = None,
) -> dict[str, Any]:
    """Validate block coordinates, nesting metadata and array dimensions."""

    try:
        with np.load(path, allow_pickle=False) as block:
            actual_id = str(block["condition_id"].item())
            actual_seed = int(block["seed_block"].item())
            actual_repetitions = int(block["repetitions"].item())
            actual_q = tuple(int(value) for value in block["q_values"])
            addresses = block["terminal_address"]
            ranks = block["terminal_sample_rank"]
            snapshot_offsets = block["snapshot_offsets"]
            pair_replicates = block["pair_replicate_index"]
    except Exception as error:
        raise RuntimeError(
            f"invalid lobule-saturation block {path}: {error}"
        ) from error
    if actual_id != condition_id or actual_seed != seed_block:
        raise RuntimeError(f"block coordinates differ in {path}")
    if repetitions is not None and actual_repetitions != repetitions:
        raise RuntimeError(f"block replicate count differs in {path}")
    if q_values is not None and actual_q != validate_q_values(q_values):
        raise RuntimeError(f"block q values differ in {path}")
    maximum_q = actual_q[-1]
    if addresses.shape != (actual_repetitions, maximum_q):
        raise RuntimeError(f"terminal-address dimensions differ in {path}")
    if ranks.shape != addresses.shape:
        raise RuntimeError(f"terminal-rank dimensions differ in {path}")
    expected_ranks = np.arange(maximum_q)
    if any(not np.array_equal(np.sort(row), expected_ranks) for row in ranks):
        raise RuntimeError(f"terminal ranks are not permutations in {path}")
    expected_snapshots = actual_repetitions * maximum_q * len(MILESTONE_NAMES)
    if len(snapshot_offsets) != expected_snapshots + 1:
        raise RuntimeError(f"snapshot offsets are invalid in {path}")
    expected_pairs = actual_repetitions * maximum_q * (maximum_q - 1) // 2
    if len(pair_replicates) != expected_pairs:
        raise RuntimeError(f"terminal-pair count is invalid in {path}")
    return {
        "repetitions": actual_repetitions,
        "q_values": actual_q,
        "maximum_q": maximum_q,
    }


def _run_block_task(task: SaturationBlockTask) -> str:
    path = Path(task.output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    arrays = simulate_saturation_block(
        task.condition,
        task.repetitions,
        task.q_values,
        master_seed=task.master_seed,
        seed_block=task.seed_block,
    )
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    with temporary.open("wb") as handle:
        np.savez_compressed(
            handle,
            condition_id=np.asarray(task.condition.condition_id),
            seed_block=np.asarray(task.seed_block, dtype=np.int64),
            repetitions=np.asarray(task.repetitions, dtype=np.int64),
            q_values=np.asarray(task.q_values, dtype=np.int64),
            **arrays,
        )
    os.replace(temporary, path)
    validate_saturation_block(
        path,
        task.condition.condition_id,
        task.seed_block,
        repetitions=task.repetitions,
        q_values=task.q_values,
    )
    return str(path)


def run_saturation_blocks(
    output_dir: Path,
    conditions: Sequence[RecurrentSelectionCondition],
    *,
    repetitions: int,
    q_values: Sequence[int],
    master_seed: int,
    seed_block: int,
    jobs: int,
    resume: bool,
) -> tuple[list[str], int]:
    """Run restartable condition blocks, optionally in parallel."""

    values = validate_q_values(q_values)
    if repetitions < 1 or jobs < 1 or seed_block < 0:
        raise ValueError("replicates/jobs must be positive and seed block nonnegative")
    tasks: list[SaturationBlockTask] = []
    skipped = 0
    for condition in conditions:
        validate_q_values(values, available=1 << condition.depth)
        path = saturation_block_path(output_dir, condition.condition_id, seed_block)
        if path.is_file():
            if not resume:
                raise FileExistsError(f"block exists: {path}; repeat with --resume")
            validate_saturation_block(
                path,
                condition.condition_id,
                seed_block,
                repetitions=repetitions,
                q_values=values,
            )
            skipped += 1
            continue
        tasks.append(
            SaturationBlockTask(
                condition,
                repetitions,
                values,
                master_seed,
                seed_block,
                str(path),
            )
        )
    completed: list[str] = []
    if jobs == 1:
        for index, task in enumerate(tasks, start=1):
            completed.append(_run_block_task(task))
            print(f"Completed {index}/{len(tasks)} saturation blocks", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=jobs) as executor:
            futures = {executor.submit(_run_block_task, task): task for task in tasks}
            for index, future in enumerate(as_completed(futures), start=1):
                completed.append(future.result())
                print(f"Completed {index}/{len(tasks)} saturation blocks", flush=True)
    return completed, skipped


def _snapshot_state(block: Any, snapshot_index: int) -> FocalPopulation:
    start, stop = block["snapshot_offsets"][snapshot_index : snapshot_index + 2]
    return FocalPopulation(
        block["snapshot_strain_id"][start:stop],
        block["snapshot_strain_count"][start:stop],
        block["snapshot_strain_within_host_fitness"][start:stop],
    )


def _death_states(
    block: Any, replicate_index: int, maximum_q: int
) -> list[FocalPopulation]:
    base = replicate_index * maximum_q * len(MILESTONE_NAMES)
    death_offset = len(MILESTONE_NAMES) - 1
    return [
        _snapshot_state(block, base + terminal_id * len(MILESTONE_NAMES) + death_offset)
        for terminal_id in range(maximum_q)
    ]


def _condition_summary(
    host_rows: Sequence[dict[str, object]], metrics: Sequence[str]
) -> list[dict[str, object]]:
    grouped: dict[tuple[str, int], list[dict[str, object]]] = defaultdict(list)
    for row in host_rows:
        grouped[(str(row["condition_id"]), int(row["q"]))].append(row)
    rows: list[dict[str, object]] = []
    for key in sorted(grouped):
        selected = grouped[key]
        row: dict[str, object] = {
            "condition_id": key[0],
            "history_id": selected[0]["history_id"],
            "architecture_id": selected[0]["architecture_id"],
            "within_host_selection": selected[0]["within_host_selection"],
            "q": key[1],
            "hosts": len(selected),
        }
        for metric in metrics:
            values = np.asarray([float(item[metric]) for item in selected])
            sd = float(np.std(values, ddof=1)) if len(values) > 1 else 0.0
            row[f"mean_{metric}"] = float(np.mean(values))
            row[f"sd_{metric}"] = sd
            row[f"se_{metric}"] = sd / math.sqrt(len(values))
            row[f"median_{metric}"] = float(np.median(values))
            row[f"q025_{metric}"] = float(np.quantile(values, 0.025))
            row[f"q975_{metric}"] = float(np.quantile(values, 0.975))
        rows.append(row)
    return rows


def _convergence_summary(
    host_rows: Sequence[dict[str, object]],
    q_values: Sequence[int],
    metrics: Sequence[str],
) -> list[dict[str, object]]:
    maximum_q = q_values[-1]
    by_host: dict[tuple[str, int, int], dict[int, dict[str, object]]] = defaultdict(
        dict
    )
    for row in host_rows:
        key = (
            str(row["condition_id"]),
            int(row["seed_block"]),
            int(row["replicate_index"]),
        )
        by_host[key][int(row["q"])] = row
    grouped: dict[tuple[str, int, str], list[float]] = defaultdict(list)
    signed: dict[tuple[str, int, str], list[float]] = defaultdict(list)
    for rows in by_host.values():
        reference = rows[maximum_q]
        for q in q_values:
            for metric in metrics:
                delta = float(rows[q][metric]) - float(reference[metric])
                grouped[(str(rows[q]["condition_id"]), q, metric)].append(abs(delta))
                signed[(str(rows[q]["condition_id"]), q, metric)].append(delta)
    output: list[dict[str, object]] = []
    for key in sorted(grouped):
        values = np.asarray(grouped[key])
        deltas = np.asarray(signed[key])
        output.append(
            {
                "condition_id": key[0],
                "q": key[1],
                "metric": key[2],
                "hosts": len(values),
                "mean_absolute_difference_from_qmax": float(np.mean(values)),
                "median_absolute_difference_from_qmax": float(np.median(values)),
                "mean_signed_difference_from_qmax": float(np.mean(deltas)),
            }
        )
    return output


def compile_saturation_tables(
    output_dir: Path,
    conditions: Sequence[RecurrentSelectionCondition] | None = None,
    *,
    q_values: Sequence[int] = DEFAULT_Q_VALUES,
) -> dict[str, Any]:
    """Compile nested-q summaries without exporting millions of raw pairs."""

    conditions = tuple(conditions if conditions is not None else design_conditions())
    values = validate_q_values(q_values)
    maximum_q = values[-1]
    metrics = tuple(HostStructureSummary.__dataclass_fields__)
    host_rows: list[dict[str, object]] = []
    address_rows: list[dict[str, object]] = []
    pair_accumulator: dict[tuple[str, int, int], list[float]] = defaultdict(
        lambda: [0.0, 0.0, 0.0]
    )
    completed_blocks = 0
    for condition in conditions:
        directory = output_dir / "blocks" / condition.condition_id
        for path in sorted(directory.glob("seed-block-*.npz")):
            seed_block = int(path.stem.rsplit("-", 1)[1])
            metadata = validate_saturation_block(
                path, condition.condition_id, seed_block, q_values=values
            )
            completed_blocks += 1
            with np.load(path, allow_pickle=False) as block:
                for replicate_index in range(metadata["repetitions"]):
                    addresses = block["terminal_address"][replicate_index]
                    ranks = block["terminal_sample_rank"][replicate_index]
                    states = _death_states(block, replicate_index, maximum_q)
                    base = {
                        "condition_id": condition.condition_id,
                        "history_id": condition.history_id,
                        "architecture_id": condition.architecture_id,
                        "within_host_selection": condition.within_host_selection,
                        "seed_block": seed_block,
                        "replicate_index": replicate_index,
                    }
                    for terminal_id, (address, rank) in enumerate(
                        zip(addresses, ranks, strict=True)
                    ):
                        address_rows.append(
                            {
                                **base,
                                "terminal_id": terminal_id,
                                "terminal_address": int(address),
                                "sample_rank": int(rank),
                                "first_nested_q": next(
                                    q for q in values if int(rank) < q
                                ),
                            }
                        )
                    for q in values:
                        selected_ids = np.flatnonzero(ranks < q)
                        selected_states = [states[int(index)] for index in selected_ids]
                        selected_addresses = addresses[selected_ids]
                        summary, pairs, _ids, _occupancy, _counts = (
                            summarize_terminal_collection(
                                selected_states,
                                _pair_coordinates(selected_addresses, condition.depth),
                            )
                        )
                        host_rows.append(
                            {
                                **base,
                                "q": q,
                                **asdict(summary),
                                "parent_elapsed_seconds": float(
                                    block["elapsed_seconds"][replicate_index]
                                ),
                                "parent_total_mutations": int(
                                    block["total_mutations"][replicate_index]
                                ),
                                "parent_branch_partitions": int(
                                    block["branch_partitions"][replicate_index]
                                ),
                            }
                        )
                        for pair in pairs:
                            key = (
                                condition.condition_id,
                                q,
                                pair.shared_branch_depth,
                            )
                            accumulator = pair_accumulator[key]
                            accumulator[0] += 1
                            accumulator[1] += pair.total_variation
                            accumulator[2] += pair.total_variation**2

    condition_rows = _condition_summary(host_rows, metrics) if host_rows else []
    convergence_metrics = (
        "fst",
        "mean_pairwise_total_variation",
        "gamma_hill_q1",
        "beta_hill_q1",
    )
    convergence_rows = (
        _convergence_summary(host_rows, values, convergence_metrics)
        if host_rows
        else []
    )
    pair_rows: list[dict[str, object]] = []
    condition_lookup = {condition.condition_id: condition for condition in conditions}
    for (condition_id, q, depth), (count, total, total_sq) in sorted(
        pair_accumulator.items()
    ):
        condition = condition_lookup[condition_id]
        variance = (
            max(0.0, (total_sq - total**2 / count) / (count - 1)) if count > 1 else 0
        )
        pair_rows.append(
            {
                "condition_id": condition_id,
                "history_id": condition.history_id,
                "architecture_id": condition.architecture_id,
                "within_host_selection": condition.within_host_selection,
                "q": q,
                "shared_branch_depth": depth,
                "pairs": int(count),
                "mean_total_variation": total / count,
                "sd_total_variation": math.sqrt(variance),
            }
        )

    _write_csv(output_dir / "saturation-host-summary.csv", host_rows)
    _write_csv(output_dir / "saturation-condition-summary.csv", condition_rows)
    _write_csv(output_dir / "saturation-convergence-summary.csv", convergence_rows)
    _write_csv(output_dir / "saturation-pair-depth-summary.csv", pair_rows)
    _write_csv(output_dir / "saturation-terminal-addresses.csv", address_rows)
    result = {
        "completed_blocks": completed_blocks,
        "host_q_rows": len(host_rows),
        "condition_q_rows": len(condition_rows),
        "terminal_address_rows": len(address_rows),
        "pair_depth_rows": len(pair_rows),
        "q_values": list(values),
        "note": (
            "Full q=128 pairwise arrays and endpoint strain states remain in the "
            "restartable NPZ blocks; compiled tables contain nested-q host metrics "
            "and depth-aggregated pair summaries."
        ),
    }
    with tempfile.NamedTemporaryFile(
        "w", dir=output_dir, delete=False, encoding="utf-8"
    ) as handle:
        json.dump(result, handle, indent=2, sort_keys=True)
        handle.write("\n")
        temporary = Path(handle.name)
    os.replace(temporary, output_dir / "saturation-compilation.json")
    return result
