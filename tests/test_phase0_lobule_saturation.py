from __future__ import annotations

import csv
import tempfile
from dataclasses import replace
from pathlib import Path

import numpy as np

from trophosome.phase0_lobule_saturation import (
    compile_saturation_tables,
    initialize_saturation_output,
    nested_terminal_sample,
    run_saturation_blocks,
    saturation_block_path,
    simulate_saturation_block,
    validate_q_values,
)
from trophosome.phase0_recurrent_selection import RecurrentSelectionCondition


def _condition(*, selected: bool = False) -> RecurrentSelectionCondition:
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
        mutation_probability=0.02,
        within_host_selection=selected,
    )


def test_nested_terminal_sample_is_ranked_and_reproducible() -> None:
    first_addresses, first_ranks = nested_terminal_sample(
        8, 128, np.random.default_rng(17)
    )
    second_addresses, second_ranks = nested_terminal_sample(
        8, 128, np.random.default_rng(17)
    )
    assert np.array_equal(first_addresses, second_addresses)
    assert np.array_equal(first_ranks, second_ranks)
    assert np.array_equal(np.sort(first_ranks), np.arange(128))
    assert np.all(np.diff(first_addresses) > 0)
    q16 = set(first_addresses[first_ranks < 16])
    q32 = set(first_addresses[first_ranks < 32])
    q64 = set(first_addresses[first_ranks < 64])
    assert q16 < q32 < q64 < set(first_addresses)


def test_neutral_and_selected_saturation_blocks_share_nested_topology() -> None:
    neutral = _condition()
    selected = replace(
        neutral, condition_id="tiny--selected", within_host_selection=True
    )
    first = simulate_saturation_block(
        neutral, 2, (2, 4, 8), master_seed=23, seed_block=3
    )
    second = simulate_saturation_block(
        selected, 2, (2, 4, 8), master_seed=23, seed_block=3
    )
    assert np.array_equal(first["terminal_address"], second["terminal_address"])
    assert np.array_equal(first["terminal_sample_rank"], second["terminal_sample_rank"])
    assert len(first["pair_total_variation"]) == 2 * 8 * 7 // 2


def test_restartable_saturation_blocks_compile_nested_summaries() -> None:
    neutral = _condition()
    selected = replace(
        neutral, condition_id="tiny--selected", within_host_selection=True
    )
    conditions = (neutral, selected)
    with tempfile.TemporaryDirectory() as temporary:
        output = Path(temporary) / "saturation"
        initialize_saturation_output(
            output, conditions, q_values=(2, 4, 8), master_seed=7
        )
        completed, skipped = run_saturation_blocks(
            output,
            conditions,
            repetitions=2,
            q_values=(2, 4, 8),
            master_seed=7,
            seed_block=0,
            jobs=1,
            resume=False,
        )
        assert len(completed) == 2
        assert skipped == 0
        completed, skipped = run_saturation_blocks(
            output,
            conditions,
            repetitions=2,
            q_values=(2, 4, 8),
            master_seed=7,
            seed_block=0,
            jobs=1,
            resume=True,
        )
        assert completed == []
        assert skipped == 2
        compiled = compile_saturation_tables(output, conditions, q_values=(2, 4, 8))
        assert compiled["completed_blocks"] == 2
        assert compiled["host_q_rows"] == 2 * 2 * 3
        assert compiled["condition_q_rows"] == 2 * 3
        assert compiled["terminal_address_rows"] == 2 * 2 * 8
        assert (output / "saturation-convergence-summary.csv").is_file()
        assert (output / "saturation-pair-depth-summary.csv").is_file()
        with (output / "saturation-host-summary.csv").open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        compiled_maximum = next(
            row
            for row in rows
            if row["condition_id"] == neutral.condition_id
            and row["replicate_index"] == "0"
            and row["q"] == "8"
        )
        with np.load(
            saturation_block_path(output, neutral.condition_id, 0),
            allow_pickle=False,
        ) as block:
            assert np.isclose(
                float(compiled_maximum["fst"]), float(block["host_maxq_fst"][0])
            )
            assert np.isclose(
                float(compiled_maximum["gamma_hill_q1"]),
                float(block["host_maxq_gamma_hill_q1"][0]),
            )


def test_q_values_must_be_strictly_increasing() -> None:
    assert validate_q_values((16, 32, 64, 128)) == (16, 32, 64, 128)
    for invalid in ((32, 16), (16, 16), (1, 2), ()):
        try:
            validate_q_values(invalid)
        except ValueError:
            pass
        else:
            raise AssertionError(f"invalid q values accepted: {invalid}")
