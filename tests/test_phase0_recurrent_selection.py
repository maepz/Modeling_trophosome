from __future__ import annotations

import tempfile
from dataclasses import replace
from pathlib import Path

import numpy as np

from trophosome.phase0_recurrent_selection import (
    WINDOW_NAMES,
    FocalPopulation,
    MutationRecorder,
    RecurrentSelectionCondition,
    _first_mutation_offset,
    _wright_fisher_generation,
    build_recurrent_selection_conditions,
    compile_recurrent_selection_tables,
    initialize_recurrent_selection_output,
    run_recurrent_selection_blocks,
    simulate_focal_path,
)


def _small_condition(
    *, mutation_probability: float = 0.05, selected: bool = False
) -> RecurrentSelectionCondition:
    return RecurrentSelectionCondition(
        condition_id=f"small--{'selected' if selected else 'neutral'}",
        history_id="small",
        history_label="small synthetic history",
        architecture_id="four-lobules",
        architecture_label="four lobules",
        depth=2,
        lobule_capacity=20,
        infection_bottleneck=2,
        total_generations=8,
        growth_generations=6,
        split_generations=(2, 4),
        mutation_probability=mutation_probability,
        within_host_selection=selected,
    )


def test_design_has_eight_conditions_and_expected_stage_boundaries() -> None:
    conditions = build_recurrent_selection_conditions()
    assert len(conditions) == 8
    assert {item.within_host_selection for item in conditions} == {False, True}
    assert {item.architecture_id for item in conditions} == {
        "large-lobules",
        "small-lobules",
    }
    assert {item.history_id for item in conditions} == {"blue", "yellow"}
    lookup = {item.condition_id: item for item in conditions}
    assert lookup["blue--large-lobules--neutral"].split_generations[:2] == (
        511,
        548,
    )
    assert lookup["blue--small-lobules--neutral"].split_generations[:2] == (
        360,
        398,
    )
    assert lookup["yellow--large-lobules--neutral"].split_generations[-1] == 9624


def test_zero_mutation_path_skips_every_wright_fisher_generation() -> None:
    condition = _small_condition(mutation_probability=0)
    result = simulate_focal_path(
        condition, sample_size=10, rng=np.random.default_rng(3)
    )
    assert result.counters.explicit_wf_generations == 0
    assert result.counters.skipped_wf_generations == condition.total_generations
    assert result.counters.branch_partitions == condition.depth
    assert result.endpoint.richness == 1
    assert result.release_sample.richness == 1
    assert tuple(item.window for item in result.windows) == WINDOW_NAMES
    assert len(result.window_start_states) == len(WINDOW_NAMES)
    assert len(result.window_end_states) == len(WINDOW_NAMES)
    assert [state.size for state in result.window_start_states] == [2, 10, 10, 20]
    assert [state.size for state in result.window_end_states] == [20, 20, 20, 20]
    assert result.windows[0].start.generation == 0
    assert result.windows[0].end.generation == 2
    assert result.windows[1].start.generation == 2
    assert result.windows[1].end.generation == 4
    assert result.windows[2].start.generation == 4
    assert result.windows[2].end.generation == 8
    assert result.windows[3].start.generation == 6
    assert result.windows[3].end.generation == 8


def test_first_mutation_wait_matches_cumulative_cell_hazard() -> None:
    targets = np.asarray([3, 5], dtype=np.int64)
    mutation_probability = 0.1
    rng = np.random.default_rng(9)
    draws = [
        _first_mutation_offset(targets, mutation_probability, rng)
        for _ in range(40_000)
    ]
    observed_none = sum(value is None for value in draws) / len(draws)
    expected_none = (1 - mutation_probability) ** int(targets.sum())
    assert abs(observed_none - expected_none) < 0.008


def test_selected_generation_uses_count_times_fitness_weights() -> None:
    condition = _small_condition(mutation_probability=0, selected=True)
    state = FocalPopulation(
        np.asarray([0, 1], dtype=np.int64),
        np.asarray([1, 1], dtype=np.int64),
        np.asarray([1.0, 2.0], dtype=np.float64),
    )
    rng = np.random.default_rng(17)
    copies_of_second = 0
    repetitions = 30_000
    for _ in range(repetitions):
        offspring, _, mutations = _wright_fisher_generation(
            state,
            1,
            condition,
            rng,
            MutationRecorder.empty(),
            2,
            1,
        )
        assert mutations == 0
        copies_of_second += int(offspring.strain_ids[0] == 1)
    assert abs(copies_of_second / repetitions - 2 / 3) < 0.01


def test_recurrent_path_retains_parent_graph_and_exact_sample() -> None:
    condition = _small_condition(mutation_probability=0.2, selected=True)
    result = simulate_focal_path(
        condition, sample_size=10, rng=np.random.default_rng(5)
    )
    assert int(result.sample_counts.sum()) == 10
    assert result.counters.mutations == len(result.recorder.strain_id)
    assert all(
        parent < child
        for parent, child in zip(
            result.recorder.parent_strain_id,
            result.recorder.strain_id,
            strict=True,
        )
    )
    assert all(value >= 0 for value in result.recorder.within_host_fitness)


def test_restartable_blocks_compile_replicate_and_window_tables() -> None:
    base = _small_condition(mutation_probability=0.05)
    conditions = (
        base,
        replace(
            base,
            condition_id="small--selected",
            within_host_selection=True,
        ),
    )
    with tempfile.TemporaryDirectory() as temporary:
        output = Path(temporary) / "recurrent"
        initialize_recurrent_selection_output(output, conditions, master_seed=7)
        completed, skipped = run_recurrent_selection_blocks(
            output,
            conditions,
            repetitions=2,
            sample_size=10,
            master_seed=7,
            seed_block=0,
            jobs=1,
            resume=False,
        )
        assert len(completed) == 2
        assert skipped == 0
        completed, skipped = run_recurrent_selection_blocks(
            output,
            conditions,
            repetitions=2,
            sample_size=10,
            master_seed=7,
            seed_block=0,
            jobs=1,
            resume=True,
        )
        assert completed == []
        assert skipped == 2
        replicates, windows = compile_recurrent_selection_tables(output, conditions)
        assert len(replicates) == 4
        assert len(windows) == 4 * len(WINDOW_NAMES)
        assert "duration_generations" in windows[0]
        assert "start_hill_q1" in windows[0]
        assert "start_novel_fraction" in windows[0]
        assert "start_mean_within_host_fitness" in windows[0]
        assert (output / "replicate-summary.csv").exists()
        assert (output / "window-summary.csv").exists()
