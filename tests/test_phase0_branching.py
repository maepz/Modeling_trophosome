from __future__ import annotations

from dataclasses import replace

import numpy as np

from trophosome.phase0_branching import (
    BranchingArchitecture,
    BranchingCondition,
    build_branching_pilot_conditions,
    build_pruned_branching_demography,
    sample_endpoint_lobules,
    simulate_branching_replicates,
)


def _small_condition() -> BranchingCondition:
    return BranchingCondition(
        condition_id="small-blue-branching",
        history_id="blue",
        history_label="small test",
        architecture=BranchingArchitecture(
            architecture_id="small-tree",
            label="eight patches",
            depth=3,
            lobule_capacity=80,
        ),
        infection_bottleneck=10,
        total_generations=20,
        growth_generations=8,
        mutation_probability=0,
    )


def test_pilot_architectures_match_the_requested_scale() -> None:
    conditions = build_branching_pilot_conditions()
    assert len(conditions) == 4
    architectures = {
        item.architecture.architecture_id: item.architecture
        for item in conditions
    }
    assert architectures["large-lobules"].max_lobules == 2**13
    assert architectures["large-lobules"].lobule_capacity == 122_070
    assert architectures["small-lobules"].max_lobules == 2**17
    assert architectures["small-lobules"].lobule_capacity == 7_630
    assert all(
        abs(item.total_capacity / 1.0e9 - 1) < 1.0e-4
        for item in architectures.values()
    )


def test_split_schedule_reaches_total_capacity_at_growth_endpoint() -> None:
    condition = _small_condition()
    assert np.isclose(condition.first_split_forward_time, 4)
    assert np.isclose(condition.branching_cycle_generations, 4 / 3)
    terminal_growth_endpoint = condition.split_forward_time(3) + (
        condition.branching_cycle_generations
    )
    assert np.isclose(terminal_growth_endpoint, condition.growth_generations)


def test_endpoint_sampling_is_reproducible_and_capacity_bounded() -> None:
    condition = _small_condition()
    first = sample_endpoint_lobules(condition, sample_size=32, random_seed=11)
    second = sample_endpoint_lobules(condition, sample_size=32, random_seed=11)
    assert first == second
    assert sum(first.values()) == 32
    assert max(first) < condition.architecture.max_lobules
    assert max(first.values()) <= condition.architecture.lobule_capacity


def test_pruned_demography_uses_only_the_occupied_binary_subtree() -> None:
    condition = _small_condition()
    leaf_counts = {0: 2, 3: 1, 7: 1}
    demography, samples, population_count = build_pruned_branching_demography(
        condition,
        leaf_counts,
    )
    assert sum(sample.num_samples for sample in samples) == 4
    assert population_count <= 2 * len(leaf_counts) - 1
    assert np.count_nonzero(demography.migration_matrix) == 0
    demography.validate()


def test_zero_mutation_branching_simulation_preserves_sample_and_founders() -> None:
    result = simulate_branching_replicates(
        _small_condition(),
        sample_size=24,
        replicate_indices=(0, 1, 2),
        master_seed=31,
    )
    endpoint = result.endpoint
    assert np.all(endpoint.total_novel == 0)
    assert np.all(endpoint.largest_novel == 0)
    assert np.all(endpoint.root_count <= 10)
    assert np.all(endpoint.original_lineage_sizes.sum(axis=1) == 24)
    assert np.all(result.diagnostics.explicit_populations <= 2 * 24 - 1)


def test_branching_simulation_is_reproducible() -> None:
    condition = replace(_small_condition(), mutation_probability=0.01)
    first = simulate_branching_replicates(
        condition,
        sample_size=16,
        replicate_indices=(8, 9),
        master_seed=47,
    )
    second = simulate_branching_replicates(
        condition,
        sample_size=16,
        replicate_indices=(8, 9),
        master_seed=47,
    )
    assert np.array_equal(first.endpoint.total_novel, second.endpoint.total_novel)
    assert np.array_equal(
        first.endpoint.novel_lineage_sizes,
        second.endpoint.novel_lineage_sizes,
    )
    assert np.array_equal(
        first.diagnostics.occupied_lobules,
        second.diagnostics.occupied_lobules,
    )
