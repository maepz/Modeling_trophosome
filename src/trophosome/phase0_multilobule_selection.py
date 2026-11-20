"""Exact recurrent mutation and selection in several terminal lobules.

The complete trophosome can contain more than one hundred thousand terminal
lobules, but a comparison among a finite set of endpoint lobules only depends
on the minimal binary subtree connecting those lobules.  This module simulates
that connecting subtree forward in time.  A parental population is partitioned
exactly at every retained branch, and separated daughters never exchange cells.

Mutation-free monomorphic intervals use the exact waiting-time optimisation
from :mod:`trophosome.phase0_recurrent_selection`.  Once variation is present,
every Wright--Fisher generation is evaluated at strain-count resolution.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import tempfile
import time
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from trophosome.phase0_recurrent_selection import (
    DEFAULT_MASTER_SEED,
    FocalPopulation,
    MutationRecorder,
    RecurrentSelectionCondition,
    SimulationCounters,
    StateSummary,
    _advance_interval,
    _design_hash,
    _growth_targets,
    _state_summary,
    _validate_population,
    _write_csv,
    build_recurrent_selection_conditions,
)

IntArray = NDArray[np.int64]
FloatArray = NDArray[np.float64]

MULTILOBULE_SCHEMA_VERSION = "1.0.0"
DEFAULT_TERMINAL_LOBULES = 32
DEFAULT_REPETITIONS = 64
MILESTONE_NAMES = ("terminal_birth", "mature", "host_death")


@dataclass
class SpatialMutationRecorder(MutationRecorder):
    """Mutation-parent graph with the branch depth at mutation origin."""

    origin_depth: list[int]
    current_depth: int = 0

    @classmethod
    def empty(cls) -> SpatialMutationRecorder:
        return cls([], [], [], [], [])

    def append(
        self,
        strain_ids: IntArray,
        parent_ids: IntArray,
        generation: int,
        fitness: FloatArray,
    ) -> None:
        super().append(strain_ids, parent_ids, generation, fitness)
        self.origin_depth.extend([self.current_depth] * len(strain_ids))


@dataclass(frozen=True)
class TerminalTrajectory:
    """The same sampled terminal lobule at three biological milestones."""

    terminal_id: int
    birth_generation: int
    birth: FocalPopulation
    mature_generation: int
    mature: FocalPopulation
    death_generation: int
    death: FocalPopulation


@dataclass(frozen=True)
class TerminalPair:
    """Compositional distance and shared branching history for two terminals."""

    terminal_i: int
    terminal_j: int
    shared_branch_depth: int
    total_variation: float


@dataclass(frozen=True)
class HostStructureSummary:
    """Within- and among-lobule diversity at host death."""

    terminal_lobules: int
    alpha_richness: float
    alpha_hill_q1: float
    alpha_hill_q2: float
    gamma_richness: int
    gamma_hill_q1: float
    gamma_hill_q2: float
    beta_hill_q1: float
    beta_hill_q2: float
    mean_within_lobule_heterozygosity: float
    pooled_heterozygosity: float
    fst: float
    mean_pairwise_total_variation: float
    founder_loss_fraction: float
    novel_fixation_fraction: float


@dataclass(frozen=True)
class MultiLobuleHostResult:
    """One simulated host and its sampled endpoint-lobule collection."""

    terminals: tuple[TerminalTrajectory, ...]
    pairs: tuple[TerminalPair, ...]
    host_summary: HostStructureSummary
    strain_ids: IntArray
    occupancy: IntArray
    pooled_counts: IntArray
    counters: SimulationCounters
    recorder: SpatialMutationRecorder
    elapsed_seconds: float


@dataclass(frozen=True)
class MultiLobuleBlockTask:
    condition: RecurrentSelectionCondition
    repetitions: int
    terminal_lobules: int
    master_seed: int
    seed_block: int
    output_path: str


def sample_terminal_addresses(
    depth: int,
    terminal_lobules: int,
    rng: np.random.Generator,
) -> IntArray:
    """Choose unique terminal addresses; addresses remain internal to simulation."""

    available = 1 << depth
    if not 1 <= terminal_lobules <= available:
        raise ValueError(
            f"terminal_lobules must be between 1 and {available:,} at depth {depth}"
        )
    return np.sort(
        rng.choice(available, size=terminal_lobules, replace=False).astype(np.int64)
    )


def shared_branch_depth(left: int, right: int, depth: int) -> int:
    """Number of binary branching levels shared by two terminal addresses."""

    if left == right:
        return depth
    return depth - (left ^ right).bit_length()


def _partition_pair(
    state: FocalPopulation,
    daughter_size: int,
    rng: np.random.Generator,
) -> tuple[FocalPopulation, FocalPopulation]:
    """Partition every parental cell exactly between two daughters."""

    if daughter_size * 2 != state.size:
        raise ValueError("binary daughters must each receive half of the parent")
    left_counts = rng.multivariate_hypergeometric(state.counts, daughter_size)
    right_counts = state.counts - left_counts

    def materialize(counts: IntArray) -> FocalPopulation:
        keep = counts > 0
        return FocalPopulation(
            state.strain_ids[keep].copy(),
            counts[keep].astype(np.int64, copy=False),
            state.within_host_fitness[keep].copy(),
        )

    return materialize(left_counts), materialize(right_counts)


def _copy_population(state: FocalPopulation) -> FocalPopulation:
    return FocalPopulation(
        state.strain_ids.copy(),
        state.counts.copy(),
        state.within_host_fitness.copy(),
    )


def _population_matrix(
    states: Sequence[FocalPopulation],
) -> tuple[IntArray, IntArray]:
    strain_ids = np.unique(np.concatenate([state.strain_ids for state in states]))
    matrix = np.zeros((len(states), len(strain_ids)), dtype=np.int64)
    for row, state in enumerate(states):
        columns = np.searchsorted(strain_ids, state.strain_ids)
        matrix[row, columns] = state.counts
    return strain_ids, matrix


def summarize_terminal_collection(
    states: Sequence[FocalPopulation],
    shared_depths: Sequence[tuple[int, int, int]],
) -> tuple[
    HostStructureSummary,
    tuple[TerminalPair, ...],
    IntArray,
    IntArray,
    IntArray,
]:
    """Calculate alpha, gamma, beta, FST, occupancy and pair distances."""

    if not states:
        raise ValueError("at least one terminal population is required")
    sizes = np.asarray([state.size for state in states], dtype=np.int64)
    if np.any(sizes != sizes[0]):
        raise ValueError("terminal populations must have equal sizes")
    strain_ids, matrix = _population_matrix(states)
    frequencies = matrix.astype(np.float64) / sizes[:, None]
    positive = frequencies > 0
    shannon = -np.sum(
        np.where(positive, frequencies * np.log(np.where(positive, frequencies, 1)), 0),
        axis=1,
    )
    alpha_q1_values = np.exp(shannon)
    alpha_q2_values = 1.0 / np.sum(frequencies * frequencies, axis=1)

    pooled_counts = matrix.sum(axis=0)
    pooled_frequency = pooled_counts / pooled_counts.sum()
    pooled_positive = pooled_frequency > 0
    pooled_shannon = -float(
        np.sum(
            pooled_frequency[pooled_positive]
            * np.log(pooled_frequency[pooled_positive])
        )
    )
    gamma_q1 = math.exp(pooled_shannon)
    gamma_q2 = 1.0 / float(np.sum(pooled_frequency * pooled_frequency))
    alpha_q1 = float(np.mean(alpha_q1_values))
    alpha_q2 = float(np.mean(alpha_q2_values))
    hs = float(np.mean(1.0 - np.sum(frequencies * frequencies, axis=1)))
    ht = 1.0 - float(np.sum(pooled_frequency * pooled_frequency))
    fst = (ht - hs) / ht if ht > 0 else 0.0

    pairs: list[TerminalPair] = []
    for terminal_i, terminal_j, depth in shared_depths:
        tv = 0.5 * float(
            np.abs(frequencies[terminal_i] - frequencies[terminal_j]).sum()
        )
        pairs.append(TerminalPair(terminal_i, terminal_j, depth, tv))
    mean_tv = float(np.mean([item.total_variation for item in pairs])) if pairs else 0.0

    founder_column = int(np.searchsorted(strain_ids, 0))
    if founder_column >= len(strain_ids) or strain_ids[founder_column] != 0:
        founder_loss = 1.0
    else:
        founder_loss = float(np.mean(matrix[:, founder_column] == 0))
    novel = strain_ids != 0
    if np.any(novel):
        max_novel = frequencies[:, novel].max(axis=1)
        novel_fixation = float(np.mean(max_novel >= 0.999))
    else:
        novel_fixation = 0.0

    occupancy = np.count_nonzero(matrix, axis=0).astype(np.int64)
    summary = HostStructureSummary(
        terminal_lobules=len(states),
        alpha_richness=float(np.mean(np.count_nonzero(matrix, axis=1))),
        alpha_hill_q1=alpha_q1,
        alpha_hill_q2=alpha_q2,
        gamma_richness=int(np.count_nonzero(pooled_counts)),
        gamma_hill_q1=gamma_q1,
        gamma_hill_q2=gamma_q2,
        beta_hill_q1=gamma_q1 / alpha_q1,
        beta_hill_q2=gamma_q2 / alpha_q2,
        mean_within_lobule_heterozygosity=hs,
        pooled_heterozygosity=ht,
        fst=float(max(0.0, fst)),
        mean_pairwise_total_variation=mean_tv,
        founder_loss_fraction=founder_loss,
        novel_fixation_fraction=novel_fixation,
    )
    return summary, tuple(pairs), strain_ids, occupancy, pooled_counts


def _pair_coordinates(addresses: IntArray, depth: int) -> list[tuple[int, int, int]]:
    return [
        (
            left,
            right,
            shared_branch_depth(
                int(addresses[left]), int(addresses[right]), depth
            ),
        )
        for left in range(len(addresses))
        for right in range(left + 1, len(addresses))
    ]


def simulate_sampled_terminal_host(
    condition: RecurrentSelectionCondition,
    terminal_lobules: int,
    rng: np.random.Generator,
    *,
    topology_rng: np.random.Generator | None = None,
    terminal_addresses: IntArray | None = None,
) -> MultiLobuleHostResult:
    """Simulate the minimal forward subtree connecting sampled terminals."""

    started = time.perf_counter()
    if terminal_addresses is None:
        topology_rng = topology_rng if topology_rng is not None else rng
        addresses = sample_terminal_addresses(
            condition.depth, terminal_lobules, topology_rng
        )
    else:
        addresses = np.sort(np.asarray(terminal_addresses, dtype=np.int64))
        if len(addresses) != terminal_lobules or len(np.unique(addresses)) != len(
            addresses
        ):
            raise ValueError("terminal addresses must be unique and match requested q")
        if np.any(addresses < 0) or np.any(addresses >= (1 << condition.depth)):
            raise ValueError("terminal address is outside the architecture")

    state = FocalPopulation(
        np.asarray([0], dtype=np.int64),
        np.asarray([condition.infection_bottleneck], dtype=np.int64),
        np.asarray([1.0], dtype=np.float64),
    )
    _validate_population(state)
    recorder = SpatialMutationRecorder.empty()
    counters = SimulationCounters()
    next_strain_id = 1
    half_capacity = condition.lobule_capacity // 2

    recorder.current_depth = 0
    state, next_strain_id = _advance_interval(
        state,
        _growth_targets(
            condition.infection_bottleneck,
            condition.lobule_capacity,
            condition.split_generations[0],
        ),
        0,
        condition,
        rng,
        recorder,
        counters,
        next_strain_id,
    )

    terminals: list[TerminalTrajectory] = []

    def descend(
        parent: FocalPopulation,
        node_depth: int,
        address_indices: IntArray,
        next_id: int,
    ) -> int:
        """Split a capacity-sized node and visit only required descendants."""

        bit_shift = condition.depth - node_depth - 1
        bits = (addresses[address_indices] >> bit_shift) & 1
        left_indices = address_indices[bits == 0]
        right_indices = address_indices[bits == 1]
        if len(left_indices) and len(right_indices):
            left_state, right_state = _partition_pair(parent, half_capacity, rng)
        elif len(left_indices):
            left_state, _ = _partition_pair(parent, half_capacity, rng)
            right_state = None
        else:
            _, right_state = _partition_pair(parent, half_capacity, rng)
            left_state = None
        counters.branch_partitions += 1

        for child_indices, child_state in (
            (left_indices, left_state),
            (right_indices, right_state),
        ):
            if not len(child_indices):
                continue
            assert child_state is not None
            child_depth = node_depth + 1
            birth_generation = condition.split_generations[node_depth]
            recorder.current_depth = child_depth
            if child_depth == condition.depth:
                birth = _copy_population(child_state)
                child_state, next_id = _advance_interval(
                    child_state,
                    _growth_targets(
                        half_capacity,
                        condition.lobule_capacity,
                        condition.growth_generations - birth_generation,
                    ),
                    birth_generation,
                    condition,
                    rng,
                    recorder,
                    counters,
                    next_id,
                )
                mature = _copy_population(child_state)
                if condition.steady_generations:
                    child_state, next_id = _advance_interval(
                        child_state,
                        np.full(
                            condition.steady_generations,
                            condition.lobule_capacity,
                            dtype=np.int64,
                        ),
                        condition.growth_generations,
                        condition,
                        rng,
                        recorder,
                        counters,
                        next_id,
                    )
                terminals.append(
                    TerminalTrajectory(
                        terminal_id=int(child_indices[0]),
                        birth_generation=birth_generation,
                        birth=birth,
                        mature_generation=condition.growth_generations,
                        mature=mature,
                        death_generation=condition.total_generations,
                        death=_copy_population(child_state),
                    )
                )
                continue

            next_split = condition.split_generations[child_depth]
            child_state, next_id = _advance_interval(
                child_state,
                _growth_targets(
                    half_capacity,
                    condition.lobule_capacity,
                    next_split - birth_generation,
                ),
                birth_generation,
                condition,
                rng,
                recorder,
                counters,
                next_id,
            )
            next_id = descend(child_state, child_depth, child_indices, next_id)
        return next_id

    next_strain_id = descend(
        state,
        0,
        np.arange(terminal_lobules, dtype=np.int64),
        next_strain_id,
    )
    del next_strain_id
    terminals.sort(key=lambda item: item.terminal_id)
    if [item.terminal_id for item in terminals] != list(range(terminal_lobules)):
        raise RuntimeError("sampled terminals were not simulated exactly once")
    death_states = [item.death for item in terminals]
    summary, pairs, strain_ids, occupancy, pooled_counts = (
        summarize_terminal_collection(
            death_states,
            _pair_coordinates(addresses, condition.depth),
        )
    )
    if counters.mutations != len(recorder.strain_id):
        raise RuntimeError("mutation counter and parent graph differ")
    if len(recorder.origin_depth) != len(recorder.strain_id):
        raise RuntimeError("mutation origin depths are incomplete")
    return MultiLobuleHostResult(
        terminals=tuple(terminals),
        pairs=pairs,
        host_summary=summary,
        strain_ids=strain_ids,
        occupancy=occupancy,
        pooled_counts=pooled_counts,
        counters=counters,
        recorder=recorder,
        elapsed_seconds=time.perf_counter() - started,
    )


def _simulation_seed(
    condition: RecurrentSelectionCondition,
    master_seed: int,
    seed_block: int,
    replicate_index: int,
) -> np.random.SeedSequence:
    digest = hashlib.sha256(condition.condition_id.encode()).digest()
    return np.random.SeedSequence(
        [
            master_seed,
            seed_block,
            replicate_index,
            int.from_bytes(digest[:4], "little"),
            int.from_bytes(digest[4:8], "little"),
        ]
    )


def _topology_seed(
    condition: RecurrentSelectionCondition,
    master_seed: int,
    seed_block: int,
    replicate_index: int,
) -> np.random.SeedSequence:
    paired_id = f"{condition.history_id}|{condition.architecture_id}"
    digest = hashlib.sha256(paired_id.encode()).digest()
    return np.random.SeedSequence(
        [
            master_seed,
            seed_block,
            replicate_index,
            int.from_bytes(digest[:4], "little"),
            int.from_bytes(digest[4:8], "little"),
        ]
    )


def _flatten_populations(
    records: Sequence[tuple[int, int, str, int, FocalPopulation]],
) -> dict[str, NDArray[Any]]:
    lengths = [state.richness for *_, state in records]
    return {
        "snapshot_replicate_index": np.asarray(
            [item[0] for item in records], dtype=np.int64
        ),
        "snapshot_terminal_id": np.asarray(
            [item[1] for item in records], dtype=np.int64
        ),
        "snapshot_milestone": np.asarray([item[2] for item in records]),
        "snapshot_generation": np.asarray(
            [item[3] for item in records], dtype=np.int64
        ),
        "snapshot_offsets": np.asarray(
            (0, *np.cumsum(lengths).tolist()), dtype=np.int64
        ),
        "snapshot_strain_id": np.concatenate([item[4].strain_ids for item in records]),
        "snapshot_strain_count": np.concatenate([item[4].counts for item in records]),
        "snapshot_strain_within_host_fitness": np.concatenate(
            [item[4].within_host_fitness for item in records]
        ),
    }


def simulate_multilobule_block(
    condition: RecurrentSelectionCondition,
    repetitions: int,
    terminal_lobules: int,
    *,
    master_seed: int = DEFAULT_MASTER_SEED,
    seed_block: int = 0,
) -> dict[str, NDArray[Any]]:
    """Simulate one restartable condition/seed block."""

    if repetitions < 1:
        raise ValueError("repetitions must be positive")
    if not 1 <= terminal_lobules <= (1 << condition.depth):
        raise ValueError("terminal_lobules is outside the architecture")
    results: list[MultiLobuleHostResult] = []
    for replicate_index in range(repetitions):
        addresses = sample_terminal_addresses(
            condition.depth,
            terminal_lobules,
            np.random.default_rng(
                _topology_seed(condition, master_seed, seed_block, replicate_index)
            ),
        )
        results.append(
            simulate_sampled_terminal_host(
                condition,
                terminal_lobules,
                np.random.default_rng(
                    _simulation_seed(
                        condition, master_seed, seed_block, replicate_index
                    )
                ),
                terminal_addresses=addresses,
            )
        )

    host_fields = tuple(HostStructureSummary.__dataclass_fields__)
    arrays: dict[str, NDArray[Any]] = {
        "replicate_index": np.arange(repetitions, dtype=np.int64),
        "total_mutations": np.asarray(
            [item.counters.mutations for item in results], dtype=np.int64
        ),
        "explicit_wf_generations": np.asarray(
            [item.counters.explicit_wf_generations for item in results], dtype=np.int64
        ),
        "skipped_wf_generations": np.asarray(
            [item.counters.skipped_wf_generations for item in results], dtype=np.int64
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
    for field_name in host_fields:
        arrays[f"host_{field_name}"] = np.asarray(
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

    event_lengths = [len(item.recorder.strain_id) for item in results]
    arrays["event_offsets"] = np.asarray(
        (0, *np.cumsum(event_lengths).tolist()), dtype=np.int64
    )
    for name, dtype in (
        ("strain_id", np.int64),
        ("parent_strain_id", np.int64),
        ("generation", np.int64),
        ("within_host_fitness", np.float64),
        ("origin_depth", np.int64),
    ):
        arrays[f"event_{name}"] = np.concatenate(
            [np.asarray(getattr(item.recorder, name), dtype=dtype) for item in results]
        )

    occupancy_lengths = [len(item.strain_ids) for item in results]
    arrays["occupancy_offsets"] = np.asarray(
        (0, *np.cumsum(occupancy_lengths).tolist()), dtype=np.int64
    )
    arrays["occupancy_strain_id"] = np.concatenate(
        [item.strain_ids for item in results]
    )
    arrays["occupancy_terminal_count"] = np.concatenate(
        [item.occupancy for item in results]
    )
    arrays["occupancy_pooled_count"] = np.concatenate(
        [item.pooled_counts for item in results]
    )
    return arrays


def initialize_multilobule_output(
    output_dir: Path,
    conditions: Sequence[RecurrentSelectionCondition],
    *,
    master_seed: int = DEFAULT_MASTER_SEED,
) -> dict[str, Any]:
    manifest = {
        "schema_version": MULTILOBULE_SCHEMA_VERSION,
        "design": "phase0_exact_sampled_terminal_subtree_v1",
        "design_hash": _design_hash(conditions),
        "condition_count": len(conditions),
        "master_seed": master_seed,
        "terminal_lobules_default": DEFAULT_TERMINAL_LOBULES,
        "replicates_default": DEFAULT_REPETITIONS,
        "topology_pairing": "shared_between_neutral_and_selected_arms",
        "branch_partition": "exact_complementary_multivariate_hypergeometric",
        "monomorphic_waiting": "exact_cumulative_cell_generation_hazard",
    }
    manifest_path = output_dir / "manifest.json"
    if manifest_path.exists():
        observed = json.loads(manifest_path.read_text())
        if observed != manifest:
            raise RuntimeError("existing multi-lobule manifest differs")
        return manifest
    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", dir=output_dir, delete=False, encoding="utf-8"
    ) as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
        temporary = Path(handle.name)
    os.replace(temporary, manifest_path)
    rows: list[dict[str, object]] = []
    for condition in conditions:
        row = asdict(condition)
        row["split_generations"] = ";".join(
            str(value) for value in condition.split_generations
        )
        rows.append(row)
    _write_csv(output_dir / "conditions.csv", rows)
    (output_dir / "blocks").mkdir(exist_ok=True)
    return manifest


def multilobule_block_path(
    output_dir: Path, condition_id: str, seed_block: int
) -> Path:
    return output_dir / "blocks" / condition_id / f"seed-block-{seed_block:05d}.npz"


def _validate_block(
    path: Path,
    condition_id: str,
    seed_block: int,
    repetitions: int | None = None,
    terminal_lobules: int | None = None,
) -> dict[str, int]:
    try:
        with np.load(path, allow_pickle=False) as block:
            actual_id = str(block["condition_id"].item())
            actual_seed_block = int(block["seed_block"].item())
            actual_repetitions = int(block["repetitions"].item())
            actual_terminal_lobules = int(block["terminal_lobules"].item())
            snapshot_offsets = block["snapshot_offsets"]
            snapshot_counts = block["snapshot_strain_count"]
            event_offsets = block["event_offsets"]
            event_ids = block["event_strain_id"]
            occupancy_offsets = block["occupancy_offsets"]
            occupancy_ids = block["occupancy_strain_id"]
            pair_replicates = block["pair_replicate_index"]
    except Exception as error:
        raise RuntimeError(f"invalid multi-lobule block {path}: {error}") from error
    if actual_id != condition_id or actual_seed_block != seed_block:
        raise RuntimeError(f"block coordinates differ in {path}")
    if repetitions is not None and actual_repetitions != repetitions:
        raise RuntimeError(f"block replicate count differs in {path}")
    if terminal_lobules is not None and actual_terminal_lobules != terminal_lobules:
        raise RuntimeError(f"block terminal-lobule count differs in {path}")
    expected_snapshots = actual_repetitions * actual_terminal_lobules * len(
        MILESTONE_NAMES
    )
    if len(snapshot_offsets) != expected_snapshots + 1 or int(
        snapshot_offsets[-1]
    ) != len(snapshot_counts):
        raise RuntimeError(f"snapshot offsets are invalid in {path}")
    if len(event_offsets) != actual_repetitions + 1 or int(event_offsets[-1]) != len(
        event_ids
    ):
        raise RuntimeError(f"mutation event offsets are invalid in {path}")
    if len(occupancy_offsets) != actual_repetitions + 1 or int(
        occupancy_offsets[-1]
    ) != len(occupancy_ids):
        raise RuntimeError(f"occupancy offsets are invalid in {path}")
    expected_pairs = actual_repetitions * actual_terminal_lobules * (
        actual_terminal_lobules - 1
    ) // 2
    if len(pair_replicates) != expected_pairs:
        raise RuntimeError(f"terminal-pair count is invalid in {path}")
    return {
        "repetitions": actual_repetitions,
        "terminal_lobules": actual_terminal_lobules,
    }


def _run_block_task(task: MultiLobuleBlockTask) -> str:
    path = Path(task.output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    arrays = simulate_multilobule_block(
        task.condition,
        task.repetitions,
        task.terminal_lobules,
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
            terminal_lobules=np.asarray(task.terminal_lobules, dtype=np.int64),
            **arrays,
        )
    os.replace(temporary, path)
    _validate_block(
        path,
        task.condition.condition_id,
        task.seed_block,
        task.repetitions,
        task.terminal_lobules,
    )
    return str(path)


def run_multilobule_blocks(
    output_dir: Path,
    conditions: Sequence[RecurrentSelectionCondition],
    *,
    repetitions: int,
    terminal_lobules: int,
    master_seed: int,
    seed_block: int,
    jobs: int,
    resume: bool,
) -> tuple[list[str], int]:
    if repetitions < 1 or terminal_lobules < 1 or jobs < 1 or seed_block < 0:
        raise ValueError("replicates/lobules/jobs must be positive and seed block >= 0")
    tasks: list[MultiLobuleBlockTask] = []
    skipped = 0
    for condition in conditions:
        if terminal_lobules > (1 << condition.depth):
            raise ValueError(
                f"q={terminal_lobules} exceeds {condition.condition_id} capacity"
            )
        path = multilobule_block_path(output_dir, condition.condition_id, seed_block)
        if path.exists():
            if not resume:
                raise FileExistsError(f"block exists: {path}; repeat with --resume")
            _validate_block(
                path,
                condition.condition_id,
                seed_block,
                repetitions,
                terminal_lobules,
            )
            skipped += 1
            continue
        tasks.append(
            MultiLobuleBlockTask(
                condition,
                repetitions,
                terminal_lobules,
                master_seed,
                seed_block,
                str(path),
            )
        )
    completed: list[str] = []
    if jobs == 1:
        for index, task in enumerate(tasks, start=1):
            completed.append(_run_block_task(task))
            print(f"Completed {index}/{len(tasks)} multi-lobule blocks", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=jobs) as executor:
            futures = {executor.submit(_run_block_task, task): task for task in tasks}
            for index, future in enumerate(as_completed(futures), start=1):
                completed.append(future.result())
                print(
                    f"Completed {index}/{len(tasks)} multi-lobule blocks",
                    flush=True,
                )
    return completed, skipped


def _snapshot_state(block: Any, snapshot_index: int) -> FocalPopulation:
    start, stop = block["snapshot_offsets"][snapshot_index : snapshot_index + 2]
    return FocalPopulation(
        block["snapshot_strain_id"][start:stop],
        block["snapshot_strain_count"][start:stop],
        block["snapshot_strain_within_host_fitness"][start:stop],
    )


def compile_multilobule_tables(
    output_dir: Path,
    conditions: Sequence[RecurrentSelectionCondition],
) -> dict[str, Any]:
    """Stream restartable blocks into analysis-ready long tables.

    Only the small host table is retained in memory.  Terminal strain counts can
    contain millions of rows in the full experiment, so all long tables are
    written one row at a time to keep Mac memory use bounded.
    """

    host_fields = tuple(HostStructureSummary.__dataclass_fields__)
    base_fields = [
        "condition_id",
        "history_id",
        "architecture_id",
        "within_host_selection",
        "seed_block",
        "replicate_index",
    ]
    fieldnames = {
        "terminal": [
            *base_fields,
            "terminal_id",
            "milestone",
            *tuple(StateSummary.__dataclass_fields__),
        ],
        "strain_counts": [
            *base_fields,
            "terminal_id",
            "milestone",
            "generation",
            "strain_id",
            "count",
            "within_host_fitness",
        ],
        "pairs": [
            *base_fields,
            "terminal_i",
            "terminal_j",
            "shared_branch_depth",
            "total_variation",
        ],
        "occupancy": [
            *base_fields,
            "strain_id",
            "occupied_terminal_lobules",
            "pooled_count",
        ],
    }
    filenames = {
        "terminal": "terminal-summary.csv",
        "strain_counts": "terminal-strain-counts.csv",
        "pairs": "terminal-pairwise.csv",
        "occupancy": "strain-occupancy.csv",
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    handles: dict[str, Any] = {}
    temporary_paths: dict[str, Path] = {}
    writers: dict[str, csv.DictWriter] = {}
    row_counts = {name: 0 for name in filenames}
    host_rows: list[dict[str, object]] = []
    try:
        for name, filename in filenames.items():
            handle = tempfile.NamedTemporaryFile(
                "w",
                dir=output_dir,
                delete=False,
                newline="",
                encoding="utf-8",
                prefix=f".{filename}.",
            )
            handles[name] = handle
            temporary_paths[name] = Path(handle.name)
            writer = csv.DictWriter(handle, fieldnames=fieldnames[name])
            writer.writeheader()
            writers[name] = writer

        for condition in conditions:
            directory = output_dir / "blocks" / condition.condition_id
            for path in sorted(directory.glob("seed-block-*.npz")):
                seed_block = int(path.stem.rsplit("-", 1)[1])
                metadata = _validate_block(path, condition.condition_id, seed_block)
                with np.load(path, allow_pickle=False) as block:
                    for replicate_index in range(metadata["repetitions"]):
                        base = {
                            "condition_id": condition.condition_id,
                            "history_id": condition.history_id,
                            "architecture_id": condition.architecture_id,
                            "within_host_selection": (
                                condition.within_host_selection
                            ),
                            "seed_block": seed_block,
                            "replicate_index": replicate_index,
                        }
                        host_rows.append(
                            {
                                **base,
                                **{
                                    field: block[f"host_{field}"][
                                        replicate_index
                                    ].item()
                                    for field in host_fields
                                },
                                "total_mutations": int(
                                    block["total_mutations"][replicate_index]
                                ),
                                "explicit_wf_generations": int(
                                    block["explicit_wf_generations"][
                                        replicate_index
                                    ]
                                ),
                                "skipped_wf_generations": int(
                                    block["skipped_wf_generations"][
                                        replicate_index
                                    ]
                                ),
                                "branch_partitions": int(
                                    block["branch_partitions"][replicate_index]
                                ),
                                "elapsed_seconds": float(
                                    block["elapsed_seconds"][replicate_index]
                                ),
                            }
                        )

                    snapshot_replicates = block["snapshot_replicate_index"]
                    for snapshot_index in range(len(snapshot_replicates)):
                        replicate_index = int(snapshot_replicates[snapshot_index])
                        state = _snapshot_state(block, snapshot_index)
                        generation = int(
                            block["snapshot_generation"][snapshot_index]
                        )
                        summary = _state_summary(state, generation)
                        base = {
                            "condition_id": condition.condition_id,
                            "history_id": condition.history_id,
                            "architecture_id": condition.architecture_id,
                            "within_host_selection": (
                                condition.within_host_selection
                            ),
                            "seed_block": seed_block,
                            "replicate_index": replicate_index,
                            "terminal_id": int(
                                block["snapshot_terminal_id"][snapshot_index]
                            ),
                            "milestone": str(
                                block["snapshot_milestone"][snapshot_index]
                            ),
                        }
                        writers["terminal"].writerow({**base, **asdict(summary)})
                        row_counts["terminal"] += 1
                        start, stop = block["snapshot_offsets"][
                            snapshot_index : snapshot_index + 2
                        ]
                        for entry in range(int(start), int(stop)):
                            writers["strain_counts"].writerow(
                                {
                                    **base,
                                    "generation": generation,
                                    "strain_id": int(
                                        block["snapshot_strain_id"][entry]
                                    ),
                                    "count": int(
                                        block["snapshot_strain_count"][entry]
                                    ),
                                    "within_host_fitness": float(
                                        block[
                                            "snapshot_strain_within_host_fitness"
                                        ][entry]
                                    ),
                                }
                            )
                            row_counts["strain_counts"] += 1

                    for pair_index in range(len(block["pair_replicate_index"])):
                        writers["pairs"].writerow(
                            {
                                "condition_id": condition.condition_id,
                                "history_id": condition.history_id,
                                "architecture_id": condition.architecture_id,
                                "within_host_selection": (
                                    condition.within_host_selection
                                ),
                                "seed_block": seed_block,
                                "replicate_index": int(
                                    block["pair_replicate_index"][pair_index]
                                ),
                                "terminal_i": int(
                                    block["pair_terminal_i"][pair_index]
                                ),
                                "terminal_j": int(
                                    block["pair_terminal_j"][pair_index]
                                ),
                                "shared_branch_depth": int(
                                    block["pair_shared_branch_depth"][pair_index]
                                ),
                                "total_variation": float(
                                    block["pair_total_variation"][pair_index]
                                ),
                            }
                        )
                        row_counts["pairs"] += 1

                    offsets = block["occupancy_offsets"]
                    for replicate_index in range(metadata["repetitions"]):
                        start, stop = offsets[replicate_index : replicate_index + 2]
                        for entry in range(int(start), int(stop)):
                            writers["occupancy"].writerow(
                                {
                                    "condition_id": condition.condition_id,
                                    "history_id": condition.history_id,
                                    "architecture_id": condition.architecture_id,
                                    "within_host_selection": (
                                        condition.within_host_selection
                                    ),
                                    "seed_block": seed_block,
                                    "replicate_index": replicate_index,
                                    "strain_id": int(
                                        block["occupancy_strain_id"][entry]
                                    ),
                                    "occupied_terminal_lobules": int(
                                        block["occupancy_terminal_count"][entry]
                                    ),
                                    "pooled_count": int(
                                        block["occupancy_pooled_count"][entry]
                                    ),
                                }
                            )
                            row_counts["occupancy"] += 1
    finally:
        for handle in handles.values():
            handle.close()

    _write_csv(output_dir / "host-summary.csv", host_rows)
    for name, filename in filenames.items():
        os.replace(temporary_paths[name], output_dir / filename)
    return {"host": host_rows, "row_counts": row_counts}


def design_conditions() -> tuple[RecurrentSelectionCondition, ...]:
    """Public alias for the frozen eight-cell design."""

    return build_recurrent_selection_conditions()
