from __future__ import annotations

from dataclasses import replace

import msprime
import numpy as np

from trophosome.phase0_demography import globally_rounded_exponential_growth
from trophosome.phase0_msprime import (
    ancestry_models,
    build_msprime_demography,
    build_msprime_validation_conditions,
    extend_roots_to_end_time,
    haploid_population_schedule,
    simulate_msprime_condition,
)


def _short_condition():
    condition = build_msprime_validation_conditions()[0]
    return replace(
        condition,
        condition_id="short-msprime-test",
        history_id="short-msprime-test",
        carrying_capacity=100,
        growth_factor=2.0,
        growth_generations=4,
        steady_generations=6,
        total_generations=10,
        mutation_probability=0.0,
    )


def test_validation_conditions_have_requested_order_and_growth_times() -> None:
    conditions = build_msprime_validation_conditions()
    assert [item.carrying_capacity for item in conditions] == [
        10**9,
        10**9,
        10**5,
        10**5,
    ]
    assert [item.growth_generations for item in conditions] == [
        1_000,
        10_000,
        1_000,
        10_000,
    ]


def test_matched_demography_uses_every_discrete_population_change() -> None:
    condition = _short_condition()
    schedule = haploid_population_schedule(condition)
    assert schedule[0] == condition.infection_bottleneck
    assert schedule[-1] == condition.carrying_capacity

    demography = build_msprime_demography(condition)
    assert demography.populations[0].initial_size == condition.carrying_capacity / 2
    expected_changes = []
    current_size = schedule[-1]
    for backward_time in range(1, condition.total_generations + 1):
        parent_size = schedule[-1 - backward_time]
        if parent_size != current_size:
            expected_changes.append((backward_time, parent_size / 2))
            current_size = parent_size
    assert [
        (int(event.time), event.initial_size) for event in demography.events
    ] == expected_changes


def test_smooth_demography_remains_available_as_explicit_alternative() -> None:
    condition = _short_condition()
    demography = build_msprime_demography(
        condition,
        mode="smooth_exponential",
    )
    assert len(demography.events) == 1
    assert demography.events[0].time == condition.steady_generations
    assert demography.events[0].initial_size == condition.carrying_capacity / 2
    expected_rate = (
        np.log(condition.carrying_capacity / condition.infection_bottleneck)
        / condition.growth_generations
    )
    assert np.isclose(demography.events[0].growth_rate, expected_rate)


def test_global_rounding_does_not_feed_rounding_back_into_growth() -> None:
    schedule = globally_rounded_exponential_growth(10, 20, 100)
    assert len(schedule) == 100
    assert schedule[-1] == 20
    assert all(
        left <= right for left, right in zip(schedule, schedule[1:], strict=False)
    )
    assert schedule[:5] == (10, 10, 10, 10, 10)


def test_zero_mutation_msprime_preserves_sample_and_founder_limit() -> None:
    result = simulate_msprime_condition(
        _short_condition(),
        sample_size=32,
        repetitions=3,
        mode="dtwf",
        master_seed=71,
    )
    assert np.all(result.total_novel == 0)
    assert np.all(result.largest_novel == 0)
    assert np.all(result.root_count <= 10)
    assert np.all(result.original_lineage_sizes.sum(axis=1) == result.sample_size)


def test_root_extension_restores_full_mutation_exposure() -> None:
    ancestry = msprime.sim_ancestry(
        samples=8,
        population_size=100,
        ploidy=1,
        end_time=10,
        random_seed=17,
        record_provenance=False,
    )
    extended = extend_roots_to_end_time(ancestry, end_time=10)
    assert all(
        np.isclose(extended.node(root).time, 10) for root in extended.first().roots
    )


def test_msprime_modes_are_reproducible() -> None:
    condition = replace(_short_condition(), mutation_probability=0.02)
    for mode in ("dtwf", "hybrid"):
        first = simulate_msprime_condition(
            condition,
            sample_size=24,
            repetitions=2,
            mode=mode,
            master_seed=19,
            hybrid_dtwf_generations=3,
        )
        second = simulate_msprime_condition(
            condition,
            sample_size=24,
            repetitions=2,
            mode=mode,
            master_seed=19,
            hybrid_dtwf_generations=3,
        )
        assert np.array_equal(first.total_novel, second.total_novel)
        assert np.array_equal(first.novel_lineage_sizes, second.novel_lineage_sizes)


def test_tree_callback_receives_annotated_lossless_replicates() -> None:
    condition = replace(_short_condition(), mutation_probability=0.02)
    exported = []
    simulate_msprime_condition(
        condition,
        sample_size=24,
        repetitions=2,
        mode="hybrid",
        master_seed=29,
        hybrid_dtwf_generations=3,
        tree_sequence_callback=lambda replicate, tree_sequence: exported.append(
            (replicate, tree_sequence)
        ),
    )
    assert [replicate for replicate, _tree_sequence in exported] == [0, 1]
    for replicate, tree_sequence in exported:
        assert tree_sequence.num_samples == 24
        assert tree_sequence.time_units == "generations"
        assert tree_sequence.metadata["replicate_index"] == replicate
        assert tree_sequence.metadata["condition"]["history_id"] == (
            "short-msprime-test"
        )
        assert tree_sequence.metadata["ancestry_model"] == "hybrid"
        assert tree_sequence.first().num_roots <= 10


def test_hybrid_model_reserves_final_generation_for_dtwf() -> None:
    model = ancestry_models(
        "hybrid",
        total_generations=10_000,
        hybrid_dtwf_generations=1,
    )
    assert isinstance(model, list)
    assert model[0].duration == 9_999
    assert model[1].duration is None
