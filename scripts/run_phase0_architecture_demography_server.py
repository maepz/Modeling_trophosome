#!/usr/bin/env python3
"""Restartable server run for the full panmictic/arborescent comparison."""

from __future__ import annotations

import argparse
import base64
import hashlib
import html
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

REPOSITORY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY / "src"))
sys.path.insert(0, str(REPOSITORY / "scripts"))

import analyse_phase0_architecture_demography as factor_analysis  # noqa: E402
import analyse_phase0_jackpot_influence as jackpot_analysis  # noqa: E402
import analyse_phase0_variance_influence as variance_analysis  # noqa: E402
import plot_phase0_panmictic_arborescent_comparison as plotter  # noqa: E402

from trophosome.phase0_branching import (  # noqa: E402
    BranchingArchitecture,
    BranchingCondition,
    simulate_branching_replicates,
)
from trophosome.phase0_msprime import (  # noqa: E402
    build_msprime_validation_conditions,
    simulate_msprime_condition,
)

DEFAULT_OUTPUT = REPOSITORY / "results/phase0-architecture-demography-full"
DEFAULT_REPETITIONS = 2_048
DEFAULT_SAMPLE_SIZE = 1_000
DEFAULT_BLOCK_SIZE = 16
DEFAULT_JOBS = 8
DEFAULT_MASTER_SEED = 20261124
DEFAULT_ANALYSIS_BOOTSTRAPS = 30_000


def _seed(*values: object) -> int:
    encoded = "|".join(str(value) for value in values).encode("utf-8")
    value = int.from_bytes(hashlib.sha256(encoded).digest()[:4], "little")
    return max(1, value)


def _block_path(output: Path, cell_id: str, start: int, stop: int) -> Path:
    return output / "blocks" / cell_id / f"replicates-{start:05d}-{stop - 1:05d}.npz"


def _save_block(
    path: Path,
    *,
    total_novel: np.ndarray,
    largest_novel: np.ndarray,
    sample_size: int,
    start: int,
    stop: int,
    master_seed: int,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp.npz")
    np.savez_compressed(
        temporary,
        total_novel=total_novel,
        largest_novel=largest_novel,
        sample_size=np.asarray(sample_size),
        start=np.asarray(start),
        stop=np.asarray(stop),
        master_seed=np.asarray(master_seed),
    )
    temporary.replace(path)


def _valid_block(
    path: Path,
    *,
    sample_size: int,
    start: int,
    stop: int,
    master_seed: int,
) -> bool:
    if not path.is_file():
        return False
    try:
        with np.load(path, allow_pickle=False) as archive:
            return bool(
                int(archive["sample_size"]) == sample_size
                and int(archive["start"]) == start
                and int(archive["stop"]) == stop
                and int(archive["master_seed"]) == master_seed
                and archive["total_novel"].shape == (stop - start,)
                and archive["largest_novel"].shape == (stop - start,)
            )
    except (OSError, KeyError, ValueError):
        return False


def _simulate_block(
    task: tuple[plotter.Cell, int, int, int, int],
) -> tuple[str, int, int, np.ndarray, np.ndarray]:
    cell, start, stop, sample_size, master_seed = task
    count = stop - start
    if cell.architecture_id == "panmictic":
        condition = {
            item.history_id: item for item in build_msprime_validation_conditions()
        }[cell.history_id]
        result = simulate_msprime_condition(
            condition,
            sample_size=sample_size,
            repetitions=count,
            mode="hybrid",
            master_seed=_seed(master_seed, cell.cell_id, start, stop),
            demography_mode="smooth_exponential",
        )
        return cell.cell_id, start, stop, result.total_novel, result.largest_novel

    assert cell.depth is not None and cell.lobule_capacity is not None
    architecture = BranchingArchitecture(
        architecture_id=cell.architecture_id,
        label=plotter.ARCH_LABELS[cell.architecture_id],
        depth=cell.depth,
        lobule_capacity=cell.lobule_capacity,
    )
    condition = BranchingCondition(
        condition_id=cell.cell_id,
        history_id=("blue" if cell.target_generation == 1_000 else "yellow"),
        history_label=plotter.HISTORY_LABELS[cell.history_id],
        architecture=architecture,
        infection_bottleneck=10,
        total_generations=10_000,
        growth_generations=cell.target_generation,
        mutation_probability=1.0e-5,
    )
    result = simulate_branching_replicates(
        condition,
        sample_size=sample_size,
        replicate_indices=tuple(range(start, stop)),
        master_seed=master_seed,
    )
    return (
        cell.cell_id,
        start,
        stop,
        result.endpoint.total_novel,
        result.endpoint.largest_novel,
    )


def _manifest(
    output: Path,
    *,
    repetitions: int,
    sample_size: int,
    block_size: int,
    master_seed: int,
    analysis_bootstraps: int,
) -> dict[str, object]:
    configured_cells = plotter.cells()
    return {
        "experiment": "phase0-panmictic-arborescent-demography-comparison",
        "repetitions_per_cell": repetitions,
        "sample_size": sample_size,
        "block_size": block_size,
        "master_seed": master_seed,
        "analysis_bootstraps": analysis_bootstraps,
        "cells": [
            {
                "cell_id": cell.cell_id,
                "history_id": cell.history_id,
                "architecture_id": cell.architecture_id,
                "target_total_capacity": cell.total_capacity,
                "target_generation": cell.target_generation,
                "depth": cell.depth,
                "terminal_lobules": None if cell.depth is None else 2**cell.depth,
                "lobule_capacity": cell.lobule_capacity,
            }
            for cell in configured_cells
        ],
        "expected_blocks": len(configured_cells) * math.ceil(repetitions / block_size),
        "output": str(output),
    }


def _compile(
    output: Path,
    *,
    repetitions: int,
    sample_size: int,
    block_size: int,
    master_seed: int,
) -> dict[str, plotter.Data]:
    compiled: dict[str, plotter.Data] = {}
    for cell in plotter.cells():
        total_parts: list[np.ndarray] = []
        largest_parts: list[np.ndarray] = []
        for start in range(0, repetitions, block_size):
            stop = min(repetitions, start + block_size)
            path = _block_path(output, cell.cell_id, start, stop)
            if not _valid_block(
                path,
                sample_size=sample_size,
                start=start,
                stop=stop,
                master_seed=master_seed,
            ):
                raise RuntimeError(f"missing or invalid block: {path}")
            with np.load(path, allow_pickle=False) as archive:
                total_parts.append(archive["total_novel"].copy())
                largest_parts.append(archive["largest_novel"].copy())
        compiled[cell.cell_id] = plotter.Data(
            np.concatenate(total_parts),
            np.concatenate(largest_parts),
        )
    return compiled


def _write_outputs(
    output: Path,
    data: dict[str, plotter.Data],
    *,
    repetitions: int,
    sample_size: int,
    analysis_bootstraps: int,
) -> None:
    plotter.RESULTS = output
    plotter.SUMMARY = output / "architecture-demography-summary.csv"
    plotter.FIGURES = output
    plotter.PNG = output / "phase0-panmictic-arborescent-demography-comparison-full.png"
    plotter.SVG = output / "phase0-panmictic-arborescent-demography-comparison-full.svg"
    plotter.PDF = output / "phase0-panmictic-arborescent-demography-comparison-full.pdf"
    plotter.FACTOR_TESTS = output / "factor-tests.csv"
    plotter.VARIANCE_INFLUENCE = output / "variance-factor-influence.csv"
    plotter.VARIANCE_COMPONENTS = output / "variance-anova-components.csv"
    plotter.JACKPOT_INFLUENCE = output / "jackpot-factor-influence.csv"
    plotter.JACKPOT_COMPONENTS = output / "jackpot-anova-components.csv"
    plotter.REPETITIONS = repetitions
    plotter.SAMPLE_SIZE = sample_size
    rows = plotter.summaries(data)

    factor_tests = factor_analysis.write_tests(
        plotter, data, output=plotter.FACTOR_TESTS
    )
    variance_influence, variance_components = variance_analysis.write_analysis(
        plotter,
        data,
        output=plotter.VARIANCE_INFLUENCE,
        components=plotter.VARIANCE_COMPONENTS,
        bootstraps=analysis_bootstraps,
    )
    jackpot_influence, jackpot_components = jackpot_analysis.write_analysis(
        plotter,
        data,
        output=plotter.JACKPOT_INFLUENCE,
        components=plotter.JACKPOT_COMPONENTS,
        bootstraps=analysis_bootstraps,
    )
    plotter.make_figure(data, rows)

    payload: dict[str, np.ndarray] = {
        "repetitions": np.asarray(repetitions),
        "sample_size": np.asarray(sample_size),
    }
    for cell_id, values in data.items():
        safe = cell_id.replace("-", "_")
        payload[f"{safe}__total_novel"] = values.total_novel
        payload[f"{safe}__largest_novel"] = values.largest_novel
    np.savez_compressed(output / "compiled-endpoint-distributions.npz", **payload)
    _write_report(
        output,
        summary_rows=rows,
        factor_tests=factor_tests,
        variance_influence=variance_influence,
        variance_components=variance_components,
        jackpot_influence=jackpot_influence,
        jackpot_components=jackpot_components,
        repetitions=repetitions,
        sample_size=sample_size,
        analysis_bootstraps=analysis_bootstraps,
    )


def _table(headers: list[str], rows: list[list[object]]) -> str:
    heading = "".join(f"<th>{html.escape(item)}</th>" for item in headers)
    body = "".join(
        "<tr>" + "".join(f"<td>{html.escape(str(item))}</td>" for item in row) + "</tr>"
        for row in rows
    )
    return f"<table><thead><tr>{heading}</tr></thead><tbody>{body}</tbody></table>"


def _write_report(
    output: Path,
    *,
    summary_rows: list[dict[str, object]],
    factor_tests,
    variance_influence: list[dict[str, object]],
    variance_components: list[dict[str, object]],
    jackpot_influence: list[dict[str, object]],
    jackpot_components: list[dict[str, object]],
    repetitions: int,
    sample_size: int,
    analysis_bootstraps: int,
) -> Path:
    """Write a self-contained, biologist-readable report for the full run."""
    image = base64.b64encode(plotter.PNG.read_bytes()).decode("ascii")
    summary_table = _table(
        [
            "Demography",
            "Architecture",
            "Mean novelty (%)",
            "Variance (pp²)",
            "Median novelty (%)",
            "P(largest lineage ≥1%)",
        ],
        [
            [
                row["history_id"],
                row["architecture_id"],
                f"{float(row['mean_total_novel_percent']):.3f}",
                f"{float(row['variance_total_novel_pp2']):.3f}",
                f"{float(row['median_total_novel_percent']):.3f}",
                f"{float(row['probability_largest_novel_ge_1pct']):.3f}",
            ]
            for row in summary_rows
        ],
    )
    test_table = _table(
        ["Outcome", "Factor", "Conditional comparison", "Test", "Effect", "Holm p"],
        [
            [
                test.outcome,
                test.factor,
                test.stratum,
                test.test,
                f"{test.effect:.4g}",
                f"{test.p_holm:.4g}",
            ]
            for test in factor_tests
        ],
    )

    def primary_influence(rows: list[dict[str, object]], scale: str) -> str:
        return _table(
            ["Factor", "Influence (%)", "Bootstrap 95% interval"],
            [
                [
                    row["factor"],
                    f"{float(row['influence_percent']):.2f}",
                    f"{float(row['bootstrap_95_low']):.2f}–{float(row['bootstrap_95_high']):.2f}",
                ]
                for row in rows
                if row["scale"] == scale
            ],
        )

    def primary_components(rows: list[dict[str, object]], scale: str) -> str:
        return _table(
            ["Component", "Share (%)", "Bootstrap 95% interval"],
            [
                [
                    row["component"],
                    f"{float(row['share_percent']):.2f}",
                    f"{float(row['bootstrap_95_low']):.2f}–{float(row['bootstrap_95_high']):.2f}",
                ]
                for row in rows
                if row["scale"] == scale
            ],
        )

    report = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Phase 0 architecture × demography report</title>
<style>
body{{font-family:Arial,sans-serif;max-width:1100px;margin:2rem auto;
padding:0 1rem;color:#172033;line-height:1.48}}
h1,h2,h3{{color:#172033}}
.note{{background:#eef6ff;border-left:4px solid #3b82f6;padding:.8rem 1rem}}
img{{max-width:100%;height:auto;border:1px solid #e2e8f0}}
table{{border-collapse:collapse;width:100%;font-size:.88rem;
margin:1rem 0 2rem}}
th,td{{border:1px solid #cbd5e1;padding:.4rem .5rem;text-align:left;
vertical-align:top}}
th{{background:#f1f5f9}}
code{{background:#f1f5f9;padding:.1rem .25rem}}
.small{{color:#526070;font-size:.9rem}}
</style></head><body>
<h1>Phase 0: panmictic versus arborescent trophosome architectures</h1>
<p class="note"><strong>This report was computed from the completed blocks.</strong>
It uses {repetitions:,} independent hosts per experimental cell and an endpoint
sample of {sample_size:,} bacteria per host. Statistical annotations and
decomposition percentages were regenerated before the figure; no pilot values
are reused.</p>
<h2>Figure</h2>
<img alt="Panmictic and arborescent demographic comparison"
src="data:image/png;base64,{image}">
<h2>What was compared</h2>
<p>Four demographic histories (two final population sizes, each reached at
<em>T</em>/10 or <em>T</em>) were crossed with three architectures: one panmictic
population, 8,192 larger lobules, and 131,072 smaller lobules. The
reduced-capacity histories preserve the same four-level architectural contrast
as far as integer bacterial counts allow.</p>
<h2>Endpoint summaries</h2>{summary_table}
<h2>Conditional statistical tests used in the figure</h2>
<p>Variance comparisons use Brown–Forsythe tests, which are less sensitive than
classical variance tests to the strongly skewed endpoint distributions. Jackpot
occurrence is defined as a largest novel lineage occupying at least 1% of the
endpoint sample. Three-architecture comparisons use a Pearson χ² omnibus test;
two-level comparisons use Fisher’s exact test. P-values are Holm-adjusted
separately within each outcome × factor family.</p>
{test_table}
<h2>Which factor explains variation among cell-specific variances?</h2>
<p>The primary decomposition is performed on log-transformed replicate variance.
A balanced architecture × K × t<sub>K</sub> decomposition gives seven main and
interaction components. Each interaction is divided equally among its
participating factors to produce influence percentages that sum to 100%.
Uncertainty uses {analysis_bootstraps:,} nonparametric bootstrap resamples
within each cell.</p>
{primary_influence(variance_influence, "log_variance")}
{primary_components(variance_components, "log_variance")}
<h2>Which factor explains jackpot occurrence?</h2>
<p>The same balanced decomposition is applied to empirical jackpot log-odds.
Uncertainty uses {analysis_bootstraps:,} parametric binomial bootstrap samples
with the observed cell probabilities and replicate counts.</p>
{primary_influence(jackpot_influence, "log_odds")}
{primary_components(jackpot_components, "log_odds")}
<h2>Interpretation cautions</h2>
<p>The endpoint sample measures genealogical novelty among sampled bacteria, not
every bacterium in a trophosome. The Venn-style circle areas are schematic; the
percentages printed in their regions are the exact decomposition values.
Statistical significance indicates evidence in these simulated populations and
should be interpreted alongside effect sizes and the displayed distributions.</p>
<p class="small">Machine-readable tables and the compiled endpoint
distributions are stored beside this report.</p>
</body></html>"""
    path = output / "phase0-architecture-demography-report.html"
    path.write_text(report, encoding="utf-8")
    return path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--repetitions", type=int, default=DEFAULT_REPETITIONS)
    parser.add_argument("--sample-size", type=int, default=DEFAULT_SAMPLE_SIZE)
    parser.add_argument("--block-size", type=int, default=DEFAULT_BLOCK_SIZE)
    parser.add_argument("--jobs", type=int, default=DEFAULT_JOBS)
    parser.add_argument("--master-seed", type=int, default=DEFAULT_MASTER_SEED)
    parser.add_argument(
        "--analysis-bootstraps", type=int, default=DEFAULT_ANALYSIS_BOOTSTRAPS
    )
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--report-only", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if (
        min(
            args.repetitions,
            args.sample_size,
            args.block_size,
            args.jobs,
            args.analysis_bootstraps,
        )
        < 1
    ):
        raise SystemExit(
            "repetitions, sample size, block size and jobs must be positive"
        )
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = _manifest(
        args.output,
        repetitions=args.repetitions,
        sample_size=args.sample_size,
        block_size=args.block_size,
        master_seed=args.master_seed,
        analysis_bootstraps=args.analysis_bootstraps,
    )
    manifest_path = args.output / "manifest.json"
    if args.dry_run:
        print(json.dumps(manifest, indent=2))
        return
    if manifest_path.exists():
        observed = json.loads(manifest_path.read_text(encoding="utf-8"))
        for key in (
            "repetitions_per_cell",
            "sample_size",
            "block_size",
            "master_seed",
            "analysis_bootstraps",
            "cells",
        ):
            if observed.get(key) != manifest[key]:
                raise RuntimeError(f"existing manifest differs for {key}")
    else:
        manifest_path.write_text(
            json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
        )

    tasks: list[tuple[plotter.Cell, int, int, int, int]] = []
    if not args.report_only:
        for cell in plotter.cells():
            for start in range(0, args.repetitions, args.block_size):
                stop = min(args.repetitions, start + args.block_size)
                path = _block_path(args.output, cell.cell_id, start, stop)
                if not _valid_block(
                    path,
                    sample_size=args.sample_size,
                    start=start,
                    stop=stop,
                    master_seed=args.master_seed,
                ):
                    tasks.append(
                        (cell, start, stop, args.sample_size, args.master_seed)
                    )
        print(f"Pending blocks: {len(tasks)}; workers: {args.jobs}", flush=True)
        with ProcessPoolExecutor(max_workers=args.jobs) as executor:
            futures = {executor.submit(_simulate_block, task): task for task in tasks}
            for index, future in enumerate(as_completed(futures), start=1):
                cell_id, start, stop, total, largest = future.result()
                path = _block_path(args.output, cell_id, start, stop)
                _save_block(
                    path,
                    total_novel=total,
                    largest_novel=largest,
                    sample_size=args.sample_size,
                    start=start,
                    stop=stop,
                    master_seed=args.master_seed,
                )
                print(
                    f"Completed {index}/{len(tasks)}: {cell_id} {start}-{stop - 1}",
                    flush=True,
                )

    data = _compile(
        args.output,
        repetitions=args.repetitions,
        sample_size=args.sample_size,
        block_size=args.block_size,
        master_seed=args.master_seed,
    )
    _write_outputs(
        args.output,
        data,
        repetitions=args.repetitions,
        sample_size=args.sample_size,
        analysis_bootstraps=args.analysis_bootstraps,
    )
    print(args.output)


if __name__ == "__main__":
    main()
