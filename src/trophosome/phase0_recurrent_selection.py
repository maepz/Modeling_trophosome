"""Exact recurrent-mutation selection along one continuous trophosome path.

The full trophosome is a binary tree of isolated central-zone patches.  This
module follows one randomly chosen root-to-terminal path.  At every branch the
entire parental population is partitioned between the two daughters and one
daughter is retained as an exact without-replacement sample.

Forward Wright--Fisher generations are evaluated at strain-count resolution.
When only one strain is extant, mutation-free generations are skipped with the
exact waiting distribution.  The active forward state contains within-host
fitness only; independent environmental fitness can be assigned later from the
stored mutation-parent graph.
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

IntArray = NDArray[np.int64]
FloatArray = NDArray[np.float64]

RECURRENT_SELECTION_SCHEMA_VERSION = "1.0.0"
DEFAULT_MASTER_SEED = 20261023
DEFAULT_REPETITIONS = 10
DEFAULT_SAMPLE_SIZE = 1_000
WINDOW_NAMES = (
    "founder_lobule",
    "internal_daughter",
    "terminal_from_birth",
    "already_mature_terminal",
)


@dataclass(frozen=True)
class RecurrentSelectionCondition:
    """One architecture, growth history and selection state."""

    condition_id: str
    history_id: str
    history_label: str
    architecture_id: str
    architecture_label: str
    depth: int
    lobule_capacity: int
    infection_bottleneck: int
    total_generations: int
    growth_generations: int
    split_generations: tuple[int, ...]
    mutation_probability: float
    within_host_selection: bool
    mutation_effect_mean: float = -0.01
    mutation_effect_sd: float = 0.01
    fitness_floor: float = 0.0

    @property
    def steady_generations(self) -> int:
        return self.total_generations - self.growth_generations


@dataclass(frozen=True)
class FocalPopulation:
    """Extant strain counts and the selected within-host fitness trait."""

    strain_ids: IntArray
    counts: IntArray
    within_host_fitness: FloatArray

    @property
    def size(self) -> int:
        return int(self.counts.sum())

    @property
    def richness(self) -> int:
        return len(self.counts)


@dataclass
class MutationRecorder:
    """Append-only mutation-parent graph for post-hoc trait assignment."""

    strain_id: list[int]
    parent_strain_id: list[int]
    generation: list[int]
    within_host_fitness: list[float]

    @classmethod
    def empty(cls) -> MutationRecorder:
        return cls([], [], [], [])

    def append(
        self,
        strain_ids: IntArray,
        parent_ids: IntArray,
        generation: int,
        fitness: FloatArray,
    ) -> None:
        self.strain_id.extend(int(value) for value in strain_ids)
        self.parent_strain_id.extend(int(value) for value in parent_ids)
        self.generation.extend([generation] * len(strain_ids))
        self.within_host_fitness.extend(float(value) for value in fitness)


@dataclass
class SimulationCounters:
    mutations: int = 0
    explicit_wf_generations: int = 0
    skipped_wf_generations: int = 0
    branch_partitions: int = 0
    maximum_richness: int = 1

    def copy(self) -> SimulationCounters:
        return SimulationCounters(**asdict(self))


@dataclass(frozen=True)
class StateSummary:
    generation: int
    population_size: int
    richness: int
    hill_q1: float
    hill_q2: float
    evenness: float
    dominance: float
    novel_fraction: float
    largest_novel_fraction: float
    mean_within_host_fitness: float
    variance_within_host_fitness: float


@dataclass(frozen=True)
class WindowSummary:
    window: str
    start: StateSummary
    end: StateSummary
    new_mutations: int
    explicit_wf_generations: int
    skipped_wf_generations: int


@dataclass(frozen=True)
class FocalPathResult:
    endpoint: StateSummary
    release_sample: StateSummary
    windows: tuple[WindowSummary, ...]
    window_start_states: tuple[FocalPopulation, ...]
    window_end_states: tuple[FocalPopulation, ...]
    counters: SimulationCounters
    recorder: MutationRecorder
    sample_strain_ids: IntArray
    sample_counts: IntArray
    sample_within_host_fitness: FloatArray
    elapsed_seconds: float


@dataclass(frozen=True)
class RecurrentSelectionBlockTask:
    condition: RecurrentSelectionCondition
    repetitions: int
    sample_size: int
    master_seed: int
    seed_block: int
    output_path: str


def build_recurrent_selection_conditions() -> tuple[RecurrentSelectionCondition, ...]:
    """Cross two architectures, two histories and selection off/on."""

    result: list[RecurrentSelectionCondition] = []
    architectures = (
        (
            "large-lobules",
            r"8,192 larger lobules ($K_{lobule}=122,070$)",
            13,
            122_070,
        ),
        (
            "small-lobules",
            r"131,072 smaller lobules ($K_{lobule}=7,630$)",
            17,
            7_630,
        ),
    )
    histories = (
        ("blue", "Blue: reaches total capacity at T/10", 1_000),
        ("yellow", "Yellow: reaches total capacity at T", 10_000),
    )
    infection_bottleneck = 10
    total_generations = 10_000
    mutation_probability = 1.0e-5
    for history_id, history_label, growth_generations in histories:
        for (
            architecture_id,
            architecture_label,
            depth,
            lobule_capacity,
        ) in architectures:
            total_capacity = (1 << depth) * lobule_capacity
            net_growth_rate = (
                math.log(total_capacity / infection_bottleneck) / growth_generations
            )
            first_split = (
                math.log(lobule_capacity / infection_bottleneck) / net_growth_rate
            )
            branching_cycle = math.log(2.0) / net_growth_rate
            split_generations = tuple(
                round(first_split + (level - 1) * branching_cycle)
                for level in range(1, depth + 1)
            )
            if tuple(sorted(set(split_generations))) != split_generations:
                raise RuntimeError(
                    "rounded branch generations must be strictly increasing"
                )
            if split_generations[-1] >= growth_generations:
                raise RuntimeError("terminal lobule must be born before growth ends")
            if lobule_capacity % 2:
                raise RuntimeError("exact binary partition requires an even capacity")
            for selected in (False, True):
                selection_id = "selected" if selected else "neutral"
                result.append(
                    RecurrentSelectionCondition(
                        condition_id=(
                            f"{history_id}--{architecture_id}--{selection_id}"
                        ),
                        history_id=history_id,
                        history_label=history_label,
                        architecture_id=architecture_id,
                        architecture_label=architecture_label,
                        depth=depth,
                        lobule_capacity=lobule_capacity,
                        infection_bottleneck=infection_bottleneck,
                        total_generations=total_generations,
                        growth_generations=growth_generations,
                        split_generations=split_generations,
                        mutation_probability=mutation_probability,
                        within_host_selection=selected,
                    )
                )
    if len(result) != 8 or len({item.condition_id for item in result}) != 8:
        raise RuntimeError("recurrent focal-path design must contain eight cells")
    return tuple(result)


def _validate_population(state: FocalPopulation) -> None:
    lengths = {
        len(state.strain_ids),
        len(state.counts),
        len(state.within_host_fitness),
    }
    if len(lengths) != 1:
        raise ValueError("population arrays must have equal length")
    if len(state.counts) < 1 or np.any(state.counts <= 0):
        raise ValueError("extant strain counts must be positive")
    if len(np.unique(state.strain_ids)) != len(state.strain_ids):
        raise ValueError("strain IDs must be unique")
    if np.any(~np.isfinite(state.within_host_fitness)) or np.any(
        state.within_host_fitness < 0
    ):
        raise ValueError("within-host fitness must be finite and non-negative")


def _state_summary(state: FocalPopulation, generation: int) -> StateSummary:
    frequencies = state.counts.astype(np.float64) / state.size
    positive = frequencies > 0
    shannon = -float(np.sum(frequencies[positive] * np.log(frequencies[positive])))
    hill_q1 = math.exp(shannon)
    hill_q2 = 1.0 / float(np.sum(frequencies * frequencies))
    novel = state.strain_ids != 0
    novel_fraction = float(frequencies[novel].sum()) if np.any(novel) else 0.0
    largest_novel = float(frequencies[novel].max()) if np.any(novel) else 0.0
    mean_fitness = float(np.average(state.within_host_fitness, weights=state.counts))
    variance_fitness = float(
        np.average(
            (state.within_host_fitness - mean_fitness) ** 2,
            weights=state.counts,
        )
    )
    return StateSummary(
        generation=generation,
        population_size=state.size,
        richness=state.richness,
        hill_q1=hill_q1,
        hill_q2=hill_q2,
        evenness=(hill_q1 / state.richness),
        dominance=float(frequencies.max()),
        novel_fraction=novel_fraction,
        largest_novel_fraction=largest_novel,
        mean_within_host_fitness=mean_fitness,
        variance_within_host_fitness=variance_fitness,
    )


def _window_summary(
    name: str,
    start_state: FocalPopulation,
    start_generation: int,
    start_counters: SimulationCounters,
    end_state: FocalPopulation,
    end_generation: int,
    end_counters: SimulationCounters,
) -> WindowSummary:
    return WindowSummary(
        window=name,
        start=_state_summary(start_state, start_generation),
        end=_state_summary(end_state, end_generation),
        new_mutations=end_counters.mutations - start_counters.mutations,
        explicit_wf_generations=(
            end_counters.explicit_wf_generations
            - start_counters.explicit_wf_generations
        ),
        skipped_wf_generations=(
            end_counters.skipped_wf_generations - start_counters.skipped_wf_generations
        ),
    )


def _mutation_fitness(
    parent_fitness: FloatArray,
    condition: RecurrentSelectionCondition,
    rng: np.random.Generator,
) -> FloatArray:
    values = parent_fitness + rng.normal(
        condition.mutation_effect_mean,
        condition.mutation_effect_sd,
        size=len(parent_fitness),
    )
    return np.maximum(values, condition.fitness_floor).astype(np.float64)


def _materialize_mutants(
    state: FocalPopulation,
    offspring: IntArray,
    mutant_counts: IntArray,
    condition: RecurrentSelectionCondition,
    rng: np.random.Generator,
    recorder: MutationRecorder,
    next_strain_id: int,
    generation: int,
) -> tuple[FocalPopulation, int, int]:
    retained = offspring - mutant_counts
    keep = retained > 0
    survivor_ids = state.strain_ids[keep]
    survivor_counts = retained[keep]
    survivor_fitness = state.within_host_fitness[keep]
    total_mutants = int(mutant_counts.sum())
    if total_mutants == 0:
        result = FocalPopulation(
            survivor_ids.copy(),
            survivor_counts.astype(np.int64, copy=False),
            survivor_fitness.copy(),
        )
        return result, next_strain_id, 0

    parent_index = np.repeat(np.arange(state.richness), mutant_counts)
    parent_ids = state.strain_ids[parent_index]
    parent_fitness = state.within_host_fitness[parent_index]
    mutant_ids = np.arange(
        next_strain_id,
        next_strain_id + total_mutants,
        dtype=np.int64,
    )
    mutant_fitness = _mutation_fitness(parent_fitness, condition, rng)
    recorder.append(mutant_ids, parent_ids, generation, mutant_fitness)
    result = FocalPopulation(
        np.concatenate((survivor_ids, mutant_ids)),
        np.concatenate((survivor_counts, np.ones(total_mutants, dtype=np.int64))),
        np.concatenate((survivor_fitness, mutant_fitness)),
    )
    return result, next_strain_id + total_mutants, total_mutants


def _wright_fisher_generation(
    state: FocalPopulation,
    target_size: int,
    condition: RecurrentSelectionCondition,
    rng: np.random.Generator,
    recorder: MutationRecorder,
    next_strain_id: int,
    generation: int,
) -> tuple[FocalPopulation, int, int]:
    if condition.within_host_selection:
        weights = state.counts.astype(np.float64) * state.within_host_fitness
    else:
        weights = state.counts.astype(np.float64)
    total_weight = float(weights.sum())
    if not math.isfinite(total_weight) or total_weight <= 0:
        raise RuntimeError("population has no positive reproductive weight")
    offspring = rng.multinomial(target_size, weights / total_weight).astype(np.int64)
    mutant_counts = rng.binomial(
        offspring,
        condition.mutation_probability,
    ).astype(np.int64)
    return _materialize_mutants(
        state,
        offspring,
        mutant_counts,
        condition,
        rng,
        recorder,
        next_strain_id,
        generation,
    )


def _zero_truncated_binomial(
    rng: np.random.Generator, trials: int, probability: float
) -> int:
    if probability <= 0:
        raise ValueError("zero-truncated binomial requires positive probability")
    if probability >= 1:
        return trials
    while True:
        value = int(rng.binomial(trials, probability))
        if value:
            return value


def _first_mutation_offset(
    targets: IntArray,
    mutation_probability: float,
    rng: np.random.Generator,
) -> int | None:
    """Return the zero-based first mutating generation, or ``None``."""

    if len(targets) == 0 or mutation_probability <= 0:
        return None
    if mutation_probability >= 1:
        return 0
    per_cell_hazard = -math.log1p(-mutation_probability)
    cumulative = np.cumsum(targets.astype(np.float64) * per_cell_hazard)
    threshold = float(rng.exponential())
    offset = int(np.searchsorted(cumulative, threshold, side="left"))
    return offset if offset < len(targets) else None


def _advance_interval(
    state: FocalPopulation,
    targets: IntArray,
    start_generation: int,
    condition: RecurrentSelectionCondition,
    rng: np.random.Generator,
    recorder: MutationRecorder,
    counters: SimulationCounters,
    next_strain_id: int,
) -> tuple[FocalPopulation, int]:
    """Advance through targets using exact event-driven monomorphic waits."""

    offset = 0
    while offset < len(targets):
        if state.richness == 1:
            remaining = targets[offset:]
            event_offset = _first_mutation_offset(
                remaining,
                condition.mutation_probability,
                rng,
            )
            if event_offset is None:
                final_size = int(remaining[-1])
                state = FocalPopulation(
                    state.strain_ids.copy(),
                    np.asarray([final_size], dtype=np.int64),
                    state.within_host_fitness.copy(),
                )
                counters.skipped_wf_generations += len(remaining)
                break

            counters.skipped_wf_generations += event_offset
            offset += event_offset
            target_size = int(targets[offset])
            mutants = _zero_truncated_binomial(
                rng,
                target_size,
                condition.mutation_probability,
            )
            offspring = np.asarray([target_size], dtype=np.int64)
            mutant_counts = np.asarray([mutants], dtype=np.int64)
            generation = start_generation + offset + 1
            state, next_strain_id, materialized = _materialize_mutants(
                state,
                offspring,
                mutant_counts,
                condition,
                rng,
                recorder,
                next_strain_id,
                generation,
            )
            counters.mutations += materialized
            counters.explicit_wf_generations += 1
            counters.maximum_richness = max(counters.maximum_richness, state.richness)
            offset += 1
            continue

        generation = start_generation + offset + 1
        state, next_strain_id, materialized = _wright_fisher_generation(
            state,
            int(targets[offset]),
            condition,
            rng,
            recorder,
            next_strain_id,
            generation,
        )
        counters.mutations += materialized
        counters.explicit_wf_generations += 1
        counters.maximum_richness = max(counters.maximum_richness, state.richness)
        offset += 1
    return state, next_strain_id


def _partition_daughter(
    state: FocalPopulation,
    daughter_size: int,
    rng: np.random.Generator,
) -> FocalPopulation:
    if daughter_size < 1 or daughter_size >= state.size:
        raise ValueError("daughter size must be between zero and parental size")
    sampled = rng.multivariate_hypergeometric(state.counts, daughter_size)
    keep = sampled > 0
    return FocalPopulation(
        state.strain_ids[keep].copy(),
        sampled[keep].astype(np.int64),
        state.within_host_fitness[keep].copy(),
    )


def _sample_release(
    state: FocalPopulation,
    sample_size: int,
    rng: np.random.Generator,
) -> FocalPopulation:
    if not 1 <= sample_size <= state.size:
        raise ValueError("release sample size must be between one and endpoint size")
    sampled = rng.multivariate_hypergeometric(state.counts, sample_size)
    keep = sampled > 0
    return FocalPopulation(
        state.strain_ids[keep].copy(),
        sampled[keep].astype(np.int64),
        state.within_host_fitness[keep].copy(),
    )


def _growth_targets(start: int, stop: int, generations: int) -> IntArray:
    if start < 1:
        raise ValueError("starting population must be positive")
    if stop < start:
        raise ValueError("target population must be at least the starting size")
    if generations < 0:
        raise ValueError("growth generations must be non-negative")
    if start == stop:
        if generations != 0:
            raise ValueError("growth duration must be zero when start equals target")
        return np.empty(0, dtype=np.int64)
    if generations < 1:
        raise ValueError("growth requires at least one generation")
    log_start = math.log(start)
    log_range = math.log(stop / start)
    targets: list[int] = []
    previous = start
    for generation in range(1, generations + 1):
        if generation == generations:
            target = stop
        else:
            expected = math.exp(log_start + log_range * generation / generations)
            target = min(math.floor(expected + 0.5), stop - 1)
        target = max(previous, target)
        targets.append(target)
        previous = target
    return np.asarray(targets, dtype=np.int64)


def simulate_focal_path(
    condition: RecurrentSelectionCondition,
    sample_size: int,
    rng: np.random.Generator,
) -> FocalPathResult:
    """Simulate one exact recurrent-mutation root-to-terminal trajectory."""

    started = time.perf_counter()
    state = FocalPopulation(
        np.asarray([0], dtype=np.int64),
        np.asarray([condition.infection_bottleneck], dtype=np.int64),
        np.asarray([1.0], dtype=np.float64),
    )
    _validate_population(state)
    recorder = MutationRecorder.empty()
    counters = SimulationCounters()
    next_strain_id = 1
    half_capacity = condition.lobule_capacity // 2
    split_generations = condition.split_generations
    windows: list[WindowSummary] = []
    window_start_states: list[FocalPopulation] = []
    window_end_states: list[FocalPopulation] = []

    # Founder/root lobule: infection founders to the first branch.
    founder_start = state
    founder_counter_start = counters.copy()
    founder_end_generation = split_generations[0]
    state, next_strain_id = _advance_interval(
        state,
        _growth_targets(
            condition.infection_bottleneck,
            condition.lobule_capacity,
            founder_end_generation,
        ),
        0,
        condition,
        rng,
        recorder,
        counters,
        next_strain_id,
    )
    windows.append(
        _window_summary(
            WINDOW_NAMES[0],
            founder_start,
            0,
            founder_counter_start,
            state,
            founder_end_generation,
            counters.copy(),
        )
    )
    window_start_states.append(founder_start)
    window_end_states.append(state)

    # Every branch partitions the entire parent. The first daughter supplies
    # the explicit internal-daughter reporting window.
    state = _partition_daughter(state, half_capacity, rng)
    counters.branch_partitions += 1
    internal_start = state
    internal_counter_start = counters.copy()
    internal_start_generation = split_generations[0]

    for level in range(1, condition.depth):
        stage_start = split_generations[level - 1]
        stage_end = split_generations[level]
        state, next_strain_id = _advance_interval(
            state,
            _growth_targets(
                half_capacity,
                condition.lobule_capacity,
                stage_end - stage_start,
            ),
            stage_start,
            condition,
            rng,
            recorder,
            counters,
            next_strain_id,
        )
        if level == 1:
            windows.append(
                _window_summary(
                    WINDOW_NAMES[1],
                    internal_start,
                    internal_start_generation,
                    internal_counter_start,
                    state,
                    stage_end,
                    counters.copy(),
                )
            )
            window_start_states.append(internal_start)
            window_end_states.append(state)
        state = _partition_daughter(state, half_capacity, rng)
        counters.branch_partitions += 1

    # State now represents the terminal lobule immediately after its birth.
    terminal_start = state
    terminal_start_generation = split_generations[-1]
    terminal_counter_start = counters.copy()
    state, next_strain_id = _advance_interval(
        state,
        _growth_targets(
            half_capacity,
            condition.lobule_capacity,
            condition.growth_generations - terminal_start_generation,
        ),
        terminal_start_generation,
        condition,
        rng,
        recorder,
        counters,
        next_strain_id,
    )

    mature_start = state
    mature_counter_start = counters.copy()
    if condition.steady_generations:
        plateau_targets = np.full(
            condition.steady_generations,
            condition.lobule_capacity,
            dtype=np.int64,
        )
        state, next_strain_id = _advance_interval(
            state,
            plateau_targets,
            condition.growth_generations,
            condition,
            rng,
            recorder,
            counters,
            next_strain_id,
        )

    windows.append(
        _window_summary(
            WINDOW_NAMES[2],
            terminal_start,
            terminal_start_generation,
            terminal_counter_start,
            state,
            condition.total_generations,
            counters.copy(),
        )
    )
    window_start_states.append(terminal_start)
    window_end_states.append(state)
    windows.append(
        _window_summary(
            WINDOW_NAMES[3],
            mature_start,
            condition.growth_generations,
            mature_counter_start,
            state,
            condition.total_generations,
            counters.copy(),
        )
    )
    window_start_states.append(mature_start)
    window_end_states.append(state)
    if tuple(item.window for item in windows) != WINDOW_NAMES:
        raise RuntimeError("reporting windows are incomplete")
    if (
        counters.explicit_wf_generations + counters.skipped_wf_generations
        != condition.total_generations
    ):
        raise RuntimeError("every bacterial generation must be explicit or skipped")
    if counters.branch_partitions != condition.depth:
        raise RuntimeError("branch partition count differs from architecture depth")

    release = _sample_release(state, sample_size, rng)
    elapsed = time.perf_counter() - started
    return FocalPathResult(
        endpoint=_state_summary(state, condition.total_generations),
        release_sample=_state_summary(release, condition.total_generations),
        windows=tuple(windows),
        window_start_states=tuple(window_start_states),
        window_end_states=tuple(window_end_states),
        counters=counters,
        recorder=recorder,
        sample_strain_ids=release.strain_ids,
        sample_counts=release.counts,
        sample_within_host_fitness=release.within_host_fitness,
        elapsed_seconds=elapsed,
    )


def _condition_seed(
    condition_id: str,
    master_seed: int,
    seed_block: int,
    replicate_index: int,
) -> np.random.SeedSequence:
    digest = hashlib.sha256(condition_id.encode("utf-8")).digest()
    return np.random.SeedSequence(
        [
            master_seed,
            seed_block,
            replicate_index,
            int.from_bytes(digest[:4], "little"),
            int.from_bytes(digest[4:8], "little"),
        ]
    )


def simulate_focal_path_block(
    condition: RecurrentSelectionCondition,
    repetitions: int,
    sample_size: int,
    *,
    master_seed: int = DEFAULT_MASTER_SEED,
    seed_block: int = 0,
) -> dict[str, NDArray[Any]]:
    """Simulate one restartable condition/seed block."""

    if repetitions < 1 or sample_size < 1:
        raise ValueError("repetitions and sample size must be positive")
    results: list[FocalPathResult] = []
    for replicate_index in range(repetitions):
        rng = np.random.default_rng(
            _condition_seed(
                condition.condition_id,
                master_seed,
                seed_block,
                replicate_index,
            )
        )
        results.append(simulate_focal_path(condition, sample_size, rng))

    endpoint_fields = tuple(StateSummary.__dataclass_fields__)
    arrays: dict[str, NDArray[Any]] = {
        "replicate_index": np.arange(repetitions, dtype=np.int64),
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
        "maximum_richness": np.asarray(
            [item.counters.maximum_richness for item in results], dtype=np.int64
        ),
        "elapsed_seconds": np.asarray(
            [item.elapsed_seconds for item in results], dtype=np.float64
        ),
    }
    for prefix, getter in (
        ("endpoint", lambda item: item.endpoint),
        ("sample", lambda item: item.release_sample),
    ):
        for field_name in endpoint_fields:
            values = [getattr(getter(item), field_name) for item in results]
            arrays[f"{prefix}_{field_name}"] = np.asarray(values)

    for window_index, window_name in enumerate(WINDOW_NAMES):
        for boundary in ("start", "end"):
            for field_name in endpoint_fields:
                values = [
                    getattr(getattr(item.windows[window_index], boundary), field_name)
                    for item in results
                ]
                arrays[f"window_{window_name}_{boundary}_{field_name}"] = np.asarray(
                    values
                )
        for field_name in (
            "new_mutations",
            "explicit_wf_generations",
            "skipped_wf_generations",
        ):
            arrays[f"window_{window_name}_{field_name}"] = np.asarray(
                [getattr(item.windows[window_index], field_name) for item in results],
                dtype=np.int64,
            )

    event_lengths = [len(item.recorder.strain_id) for item in results]
    arrays["event_offsets"] = np.asarray(
        (0, *np.cumsum(event_lengths).tolist()), dtype=np.int64
    )
    arrays["event_strain_id"] = np.concatenate(
        [np.asarray(item.recorder.strain_id, dtype=np.int64) for item in results]
    )
    arrays["event_parent_strain_id"] = np.concatenate(
        [np.asarray(item.recorder.parent_strain_id, dtype=np.int64) for item in results]
    )
    arrays["event_generation"] = np.concatenate(
        [np.asarray(item.recorder.generation, dtype=np.int64) for item in results]
    )
    arrays["event_within_host_fitness"] = np.concatenate(
        [
            np.asarray(item.recorder.within_host_fitness, dtype=np.float64)
            for item in results
        ]
    )

    sample_lengths = [len(item.sample_counts) for item in results]
    arrays["sample_offsets"] = np.asarray(
        (0, *np.cumsum(sample_lengths).tolist()), dtype=np.int64
    )
    arrays["sample_strain_id"] = np.concatenate(
        [item.sample_strain_ids for item in results]
    )
    arrays["sample_strain_count"] = np.concatenate(
        [item.sample_counts for item in results]
    )
    arrays["sample_strain_within_host_fitness"] = np.concatenate(
        [item.sample_within_host_fitness for item in results]
    )
    return arrays


def _design_hash(conditions: Sequence[RecurrentSelectionCondition]) -> str:
    payload = json.dumps(
        [asdict(item) for item in conditions],
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _atomic_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", dir=path.parent, delete=False, encoding="utf-8"
    ) as handle:
        json.dump(value, handle, indent=2, sort_keys=True)
        handle.write("\n")
        temporary = Path(handle.name)
    os.replace(temporary, path)


def _write_csv(path: Path, rows: Sequence[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", dir=path.parent, delete=False, newline="", encoding="utf-8"
    ) as handle:
        fieldnames = list(rows[0]) if rows else []
        if fieldnames:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)
        temporary = Path(handle.name)
    os.replace(temporary, path)


def initialize_recurrent_selection_output(
    output_dir: Path,
    conditions: Sequence[RecurrentSelectionCondition],
    *,
    master_seed: int = DEFAULT_MASTER_SEED,
) -> dict[str, Any]:
    manifest = {
        "schema_version": RECURRENT_SELECTION_SCHEMA_VERSION,
        "design": "phase0_recurrent_selection_continuous_focal_path_v1",
        "design_hash": _design_hash(conditions),
        "condition_count": len(conditions),
        "master_seed": master_seed,
        "endpoint_sample_size_default": DEFAULT_SAMPLE_SIZE,
        "forward_trait": "within_host_fitness",
        "post_hoc_trait": "free_living_fitness",
        "monomorphic_waiting": "exact_cumulative_cell_generation_hazard",
        "branch_partition": "exact_multivariate_hypergeometric_half_sample",
    }
    manifest_path = output_dir / "manifest.json"
    if manifest_path.exists():
        observed = json.loads(manifest_path.read_text())
        if observed != manifest:
            raise RuntimeError("existing recurrent-selection manifest differs")
        return manifest
    output_dir.mkdir(parents=True, exist_ok=True)
    _atomic_json(manifest_path, manifest)
    rows = []
    for condition in conditions:
        row = asdict(condition)
        row["split_generations"] = ";".join(
            str(value) for value in condition.split_generations
        )
        rows.append(row)
    _write_csv(output_dir / "conditions.csv", rows)
    (output_dir / "blocks").mkdir(exist_ok=True)
    return manifest


def recurrent_selection_block_path(
    output_dir: Path, condition_id: str, seed_block: int
) -> Path:
    return output_dir / "blocks" / condition_id / f"seed-block-{seed_block:05d}.npz"


def _validate_block(
    path: Path,
    condition_id: str,
    seed_block: int,
    repetitions: int | None = None,
    sample_size: int | None = None,
) -> dict[str, int]:
    try:
        with np.load(path, allow_pickle=False) as block:
            actual_id = str(block["condition_id"].item())
            actual_seed_block = int(block["seed_block"].item())
            actual_repetitions = int(block["repetitions"].item())
            actual_sample_size = int(block["sample_size"].item())
            event_offsets = block["event_offsets"]
            sample_offsets = block["sample_offsets"]
            sample_counts = block["sample_strain_count"]
            event_ids = block["event_strain_id"]
    except Exception as error:
        raise RuntimeError(
            f"invalid recurrent-selection block {path}: {error}"
        ) from error
    if actual_id != condition_id or actual_seed_block != seed_block:
        raise RuntimeError(f"block coordinates differ in {path}")
    if repetitions is not None and actual_repetitions != repetitions:
        raise RuntimeError(f"block replicate count differs in {path}")
    if sample_size is not None and actual_sample_size != sample_size:
        raise RuntimeError(f"block sample size differs in {path}")
    if len(event_offsets) != actual_repetitions + 1 or event_offsets[-1] != len(
        event_ids
    ):
        raise RuntimeError(f"mutation event offsets are invalid in {path}")
    if len(sample_offsets) != actual_repetitions + 1 or sample_offsets[-1] != len(
        sample_counts
    ):
        raise RuntimeError(f"release sample offsets are invalid in {path}")
    for index in range(actual_repetitions):
        start, stop = sample_offsets[index : index + 2]
        if int(sample_counts[start:stop].sum()) != actual_sample_size:
            raise RuntimeError(f"release sample total differs in {path}")
    return {"repetitions": actual_repetitions, "sample_size": actual_sample_size}


def _run_block_task(task: RecurrentSelectionBlockTask) -> str:
    path = Path(task.output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    arrays = simulate_focal_path_block(
        task.condition,
        task.repetitions,
        task.sample_size,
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
            sample_size=np.asarray(task.sample_size, dtype=np.int64),
            **arrays,
        )
    os.replace(temporary, path)
    _validate_block(
        path,
        task.condition.condition_id,
        task.seed_block,
        task.repetitions,
        task.sample_size,
    )
    return str(path)


def run_recurrent_selection_blocks(
    output_dir: Path,
    conditions: Sequence[RecurrentSelectionCondition],
    *,
    repetitions: int,
    sample_size: int,
    master_seed: int,
    seed_block: int,
    jobs: int,
    resume: bool,
) -> tuple[list[str], int]:
    if repetitions < 1 or sample_size < 1 or jobs < 1 or seed_block < 0:
        raise ValueError("replicates/sample/jobs must be positive and seed block >= 0")
    tasks: list[RecurrentSelectionBlockTask] = []
    skipped = 0
    for condition in conditions:
        path = recurrent_selection_block_path(
            output_dir, condition.condition_id, seed_block
        )
        if path.exists():
            if not resume:
                raise FileExistsError(f"block exists: {path}; repeat with --resume")
            _validate_block(
                path,
                condition.condition_id,
                seed_block,
                repetitions,
                sample_size,
            )
            skipped += 1
            continue
        tasks.append(
            RecurrentSelectionBlockTask(
                condition=condition,
                repetitions=repetitions,
                sample_size=sample_size,
                master_seed=master_seed,
                seed_block=seed_block,
                output_path=str(path),
            )
        )

    completed: list[str] = []
    if jobs == 1:
        for index, task in enumerate(tasks, start=1):
            completed.append(_run_block_task(task))
            print(
                f"Completed {index}/{len(tasks)} recurrent-selection blocks",
                flush=True,
            )
    else:
        with ProcessPoolExecutor(max_workers=jobs) as executor:
            futures = {executor.submit(_run_block_task, task): task for task in tasks}
            for index, future in enumerate(as_completed(futures), start=1):
                completed.append(future.result())
                print(
                    f"Completed {index}/{len(tasks)} recurrent-selection blocks",
                    flush=True,
                )
    return completed, skipped


def compile_recurrent_selection_tables(
    output_dir: Path,
    conditions: Sequence[RecurrentSelectionCondition],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Compile raw blocks into one replicate and one window table."""

    replicate_rows: list[dict[str, object]] = []
    window_rows: list[dict[str, object]] = []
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
                        "within_host_selection": condition.within_host_selection,
                        "seed_block": seed_block,
                        "replicate_index": replicate_index,
                    }
                    replicate_rows.append(
                        {
                            **base,
                            "endpoint_richness": int(
                                block["endpoint_richness"][replicate_index]
                            ),
                            "endpoint_hill_q1": float(
                                block["endpoint_hill_q1"][replicate_index]
                            ),
                            "endpoint_evenness": float(
                                block["endpoint_evenness"][replicate_index]
                            ),
                            "endpoint_dominance": float(
                                block["endpoint_dominance"][replicate_index]
                            ),
                            "endpoint_novel_fraction": float(
                                block["endpoint_novel_fraction"][replicate_index]
                            ),
                            "endpoint_mean_within_host_fitness": float(
                                block["endpoint_mean_within_host_fitness"][
                                    replicate_index
                                ]
                            ),
                            "sample_richness": int(
                                block["sample_richness"][replicate_index]
                            ),
                            "sample_hill_q1": float(
                                block["sample_hill_q1"][replicate_index]
                            ),
                            "sample_novel_fraction": float(
                                block["sample_novel_fraction"][replicate_index]
                            ),
                            "sample_mean_within_host_fitness": float(
                                block["sample_mean_within_host_fitness"][
                                    replicate_index
                                ]
                            ),
                            "total_mutations": int(
                                block["total_mutations"][replicate_index]
                            ),
                            "explicit_wf_generations": int(
                                block["explicit_wf_generations"][replicate_index]
                            ),
                            "skipped_wf_generations": int(
                                block["skipped_wf_generations"][replicate_index]
                            ),
                            "maximum_richness": int(
                                block["maximum_richness"][replicate_index]
                            ),
                            "elapsed_seconds": float(
                                block["elapsed_seconds"][replicate_index]
                            ),
                        }
                    )
                    for window_name in WINDOW_NAMES:
                        prefix = f"window_{window_name}"
                        window_rows.append(
                            {
                                **base,
                                "window": window_name,
                                "start_generation": int(
                                    block[f"{prefix}_start_generation"][replicate_index]
                                ),
                                "end_generation": int(
                                    block[f"{prefix}_end_generation"][replicate_index]
                                ),
                                "duration_generations": int(
                                    block[f"{prefix}_end_generation"][replicate_index]
                                    - block[f"{prefix}_start_generation"][
                                        replicate_index
                                    ]
                                ),
                                "start_population_size": int(
                                    block[f"{prefix}_start_population_size"][
                                        replicate_index
                                    ]
                                ),
                                "end_population_size": int(
                                    block[f"{prefix}_end_population_size"][
                                        replicate_index
                                    ]
                                ),
                                "start_richness": int(
                                    block[f"{prefix}_start_richness"][replicate_index]
                                ),
                                "end_richness": int(
                                    block[f"{prefix}_end_richness"][replicate_index]
                                ),
                                "start_hill_q1": float(
                                    block[f"{prefix}_start_hill_q1"][replicate_index]
                                ),
                                "end_hill_q1": float(
                                    block[f"{prefix}_end_hill_q1"][replicate_index]
                                ),
                                "start_evenness": float(
                                    block[f"{prefix}_start_evenness"][replicate_index]
                                ),
                                "end_evenness": float(
                                    block[f"{prefix}_end_evenness"][replicate_index]
                                ),
                                "start_dominance": float(
                                    block[f"{prefix}_start_dominance"][replicate_index]
                                ),
                                "end_dominance": float(
                                    block[f"{prefix}_end_dominance"][replicate_index]
                                ),
                                "start_novel_fraction": float(
                                    block[f"{prefix}_start_novel_fraction"][
                                        replicate_index
                                    ]
                                ),
                                "end_novel_fraction": float(
                                    block[f"{prefix}_end_novel_fraction"][
                                        replicate_index
                                    ]
                                ),
                                "start_mean_within_host_fitness": float(
                                    block[f"{prefix}_start_mean_within_host_fitness"][
                                        replicate_index
                                    ]
                                ),
                                "end_mean_within_host_fitness": float(
                                    block[f"{prefix}_end_mean_within_host_fitness"][
                                        replicate_index
                                    ]
                                ),
                                "new_mutations": int(
                                    block[f"{prefix}_new_mutations"][replicate_index]
                                ),
                                "explicit_wf_generations": int(
                                    block[f"{prefix}_explicit_wf_generations"][
                                        replicate_index
                                    ]
                                ),
                                "skipped_wf_generations": int(
                                    block[f"{prefix}_skipped_wf_generations"][
                                        replicate_index
                                    ]
                                ),
                            }
                        )
    _write_csv(output_dir / "replicate-summary.csv", replicate_rows)
    _write_csv(output_dir / "window-summary.csv", window_rows)
    return replicate_rows, window_rows
