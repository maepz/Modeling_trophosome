from __future__ import annotations

import tempfile
from dataclasses import replace
from pathlib import Path

import numpy as np

from trophosome.phase0_multilobule_selection import (
    MILESTONE_NAMES,
    _partition_pair,
    compile_multilobule_tables,
    initialize_multilobule_output,
    run_multilobule_blocks,
    sample_terminal_addresses,
    shared_branch_depth,
    simulate_multilobule_block,
    simulate_sampled_terminal_host,
    summarize_terminal_collection,
)
from trophosome.phase0_recurrent_selection import (
    FocalPopulation,
    RecurrentSelectionCondition,
)


def _condition(
    *, mutation_probability: float = 0.05, selected: bool = False
) -> RecurrentSelectionCondition:
    return RecurrentSelectionCondition(
        condition_id=f"tiny--{'selected' if selected else 'neutral'}",
        history_id="tiny",
        history_label="tiny synthetic history",
        architecture_id="eight-lobules",
        architecture_label="eight lobules",
        depth=3,
        lobule_capacity=20,
        infection_bottleneck=2,
        total_generations=10,
        growth_generations=8,
        split_generations=(2, 4, 6),
        mutation_probability=mutation_probability,
        within_host_selection=selected,
    )


def test_terminal_sampling_and_shared_depth_are_well_defined() -> None:
    addresses = sample_terminal_addresses(5, 8, np.random.default_rng(3))
    assert len(addresses) == len(np.unique(addresses)) == 8
    assert np.all(np.diff(addresses) > 0)
    assert shared_branch_depth(0b00000, 0b00001, 5) == 4
    assert shared_branch_depth(0b00000, 0b10000, 5) == 0
    assert shared_branch_depth(0b10101, 0b10101, 5) == 5


def test_exact_partition_allocates_every_parental_cell() -> None:
    state = FocalPopulation(
        np.asarray([0, 3, 7], dtype=np.int64),
        np.asarray([5, 8, 7], dtype=np.int64),
        np.asarray([1.0, 0.9, 1.1], dtype=np.float64),
    )
    left, right = _partition_pair(state, 10, np.random.default_rng(9))
    assert left.size == right.size == 10
    combined = {
        int(strain): 0 for strain in state.strain_ids
    }
    for daughter in (left, right):
        for strain, count in zip(daughter.strain_ids, daughter.counts, strict=True):
            combined[int(strain)] += int(count)
    assert list(combined.values()) == list(state.counts)


def test_zero_mutation_collection_is_monomorphic_at_all_milestones() -> None:
    condition = _condition(mutation_probability=0)
    result = simulate_sampled_terminal_host(
        condition,
        terminal_lobules=4,
        rng=np.random.default_rng(11),
        terminal_addresses=np.asarray([0, 1, 4, 7], dtype=np.int64),
    )
    assert len(result.terminals) == 4
    assert len(result.pairs) == 6
    assert result.host_summary.alpha_richness == 1
    assert result.host_summary.gamma_richness == 1
    assert result.host_summary.fst == 0
    assert result.host_summary.mean_pairwise_total_variation == 0
    assert result.host_summary.founder_loss_fraction == 0
    assert result.host_summary.novel_fixation_fraction == 0
    assert result.counters.explicit_wf_generations == 0
    for terminal in result.terminals:
        assert terminal.birth.size == 10
        assert terminal.mature.size == 20
        assert terminal.death.size == 20
        assert terminal.birth.strain_ids.tolist() == [0]
        assert terminal.death.strain_ids.tolist() == [0]


def test_collection_metrics_match_two_completely_different_lobules() -> None:
    states = (
        FocalPopulation(
            np.asarray([0]), np.asarray([10]), np.asarray([1.0])
        ),
        FocalPopulation(
            np.asarray([1]), np.asarray([10]), np.asarray([1.0])
        ),
    )
    summary, pairs, strain_ids, occupancy, pooled = summarize_terminal_collection(
        states, [(0, 1, 0)]
    )
    assert summary.alpha_hill_q1 == 1
    assert np.isclose(summary.gamma_hill_q1, 2)
    assert np.isclose(summary.beta_hill_q1, 2)
    assert summary.fst == 1
    assert pairs[0].total_variation == 1
    assert summary.founder_loss_fraction == 0.5
    assert summary.novel_fixation_fraction == 0.5
    assert strain_ids.tolist() == [0, 1]
    assert occupancy.tolist() == [1, 1]
    assert pooled.tolist() == [10, 10]


def test_neutral_and_selected_blocks_share_sampled_topology() -> None:
    neutral = _condition(mutation_probability=0.02)
    selected = replace(
        neutral,
        condition_id="tiny--selected",
        within_host_selection=True,
    )
    first = simulate_multilobule_block(
        neutral, 2, 4, master_seed=17, seed_block=2
    )
    second = simulate_multilobule_block(
        selected, 2, 4, master_seed=17, seed_block=2
    )
    assert np.array_equal(
        first["pair_shared_branch_depth"],
        second["pair_shared_branch_depth"],
    )
    assert len(first["pair_total_variation"]) == 2 * 6


def test_restartable_blocks_compile_all_analysis_tables() -> None:
    neutral = _condition(mutation_probability=0.02)
    selected = replace(
        neutral,
        condition_id="tiny--selected",
        within_host_selection=True,
    )
    conditions = (neutral, selected)
    with tempfile.TemporaryDirectory() as temporary:
        output = Path(temporary) / "multi"
        initialize_multilobule_output(output, conditions, master_seed=7)
        completed, skipped = run_multilobule_blocks(
            output,
            conditions,
            repetitions=2,
            terminal_lobules=4,
            master_seed=7,
            seed_block=0,
            jobs=1,
            resume=False,
        )
        assert len(completed) == 2
        assert skipped == 0
        completed, skipped = run_multilobule_blocks(
            output,
            conditions,
            repetitions=2,
            terminal_lobules=4,
            master_seed=7,
            seed_block=0,
            jobs=1,
            resume=True,
        )
        assert completed == []
        assert skipped == 2
        tables = compile_multilobule_tables(output, conditions)
        assert len(tables["host"]) == 4
        assert tables["row_counts"]["terminal"] == 4 * 4 * len(MILESTONE_NAMES)
        assert tables["row_counts"]["pairs"] == 4 * 6
        assert (output / "host-summary.csv").exists()
        assert (output / "terminal-strain-counts.csv").exists()
        assert (output / "strain-occupancy.csv").exists()
