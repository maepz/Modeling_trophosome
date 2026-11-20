#!/usr/bin/env python3
"""Run the exact sampled-terminal-subtree selection experiment."""

from __future__ import annotations

import argparse
import base64
import html
import os
from pathlib import Path

import numpy as np

from trophosome.phase0_multilobule_selection import (
    DEFAULT_REPETITIONS,
    DEFAULT_TERMINAL_LOBULES,
    compile_multilobule_tables,
    design_conditions,
    initialize_multilobule_output,
    run_multilobule_blocks,
)
from trophosome.phase0_recurrent_selection import (
    DEFAULT_MASTER_SEED,
    RecurrentSelectionCondition,
)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Compare collections of terminal trophosome lobules with and without "
            "within-host selection. The simulation follows only the smallest "
            "branching subtree needed to connect the sampled lobules, while "
            "retaining exact parental partitions, strain counts and mutation events."
        ),
        epilog=(
            "Recommended Mac workflow: use --dry-run, then --smoke --jobs 1. "
            "The full default is 32 terminal lobules from each of 64 simulated "
            "hosts in every condition. Use --resume after interruption."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/phase0-multilobule-selection"),
        help="Folder for restartable blocks, tables, figures and reports.",
    )
    parser.add_argument(
        "--replicates",
        type=int,
        default=DEFAULT_REPETITIONS,
        help="Independent simulated hosts per condition in this seed block.",
    )
    parser.add_argument(
        "--terminal-lobules",
        type=int,
        default=DEFAULT_TERMINAL_LOBULES,
        help="Terminal lobules sampled from each simulated host.",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="Condition blocks run concurrently; start with one on a Mac.",
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_MASTER_SEED)
    parser.add_argument("--seed-block", type=int, default=0)
    parser.add_argument(
        "--condition",
        action="append",
        help="Run one exact condition ID; repeat to select several.",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Validate and reuse already completed blocks.",
    )
    parser.add_argument(
        "--smoke",
        action="store_true",
        help="Engineering check: two hosts and four terminal lobules per condition.",
    )
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--prepare-only",
        action="store_true",
        help="Freeze the manifest and condition table without simulation.",
    )
    modes.add_argument(
        "--dry-run",
        action="store_true",
        help="Print the resolved experiment without writing or simulating.",
    )
    modes.add_argument(
        "--analysis-only",
        action="store_true",
        help="Rebuild tables and the report from completed blocks only.",
    )
    parser.add_argument(
        "--list-conditions",
        action="store_true",
        help="Print valid condition IDs and exit.",
    )
    return parser


def _select_conditions(
    conditions: tuple[RecurrentSelectionCondition, ...],
    requested: list[str] | None,
) -> tuple[RecurrentSelectionCondition, ...]:
    if not requested:
        return conditions
    lookup = {item.condition_id: item for item in conditions}
    missing = sorted(set(requested) - set(lookup))
    if missing:
        raise SystemExit(f"Unknown condition ID(s): {', '.join(missing)}")
    return tuple(lookup[item] for item in requested)


def _condition_summary(
    host_rows: list[dict[str, object]],
) -> list[dict[str, object]]:
    fields = (
        "alpha_hill_q1",
        "gamma_hill_q1",
        "beta_hill_q1",
        "fst",
        "mean_pairwise_total_variation",
        "founder_loss_fraction",
        "novel_fixation_fraction",
        "elapsed_seconds",
    )
    rows: list[dict[str, object]] = []
    coordinates = sorted(
        {
            (str(item["condition_id"]), int(item["terminal_lobules"]))
            for item in host_rows
        }
    )
    for condition_id, terminal_lobules in coordinates:
        selected = [
            item
            for item in host_rows
            if item["condition_id"] == condition_id
            and int(item["terminal_lobules"]) == terminal_lobules
        ]
        row: dict[str, object] = {
            "condition_id": condition_id,
            "history_id": selected[0]["history_id"],
            "architecture_id": selected[0]["architecture_id"],
            "within_host_selection": selected[0]["within_host_selection"],
            "replicates": len(selected),
            "terminal_lobules": terminal_lobules,
        }
        for field in fields:
            row[f"mean_{field}"] = float(
                np.mean([float(item[field]) for item in selected])
            )
        rows.append(row)
    return rows


def _plot_summary(output: Path, rows: list[dict[str, object]]) -> tuple[Path, Path]:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/trophosome-mpl")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = np.arange(len(rows))
    labels = [
        f"{row['history_id']}\n{str(row['architecture_id']).replace('-lobules', '')}\n"
        f"{'selection' if row['within_host_selection'] else 'neutral'}"
        for row in rows
    ]
    colors = [
        "#B66500" if bool(row["within_host_selection"]) else "#2F6EB5"
        for row in rows
    ]
    figure, axes = plt.subplots(2, 2, figsize=(13.5, 8.5))
    specifications = (
        ("mean_alpha_hill_q1", "Mean within-lobule diversity (Hill q=1)", "A"),
        ("mean_gamma_hill_q1", "Pooled host diversity (Hill q=1)", "B"),
        ("mean_fst", "Differentiation among terminal lobules (FST)", "C"),
        (
            "mean_mean_pairwise_total_variation",
            "Mean compositional distance between lobules",
            "D",
        ),
    )
    for axis, (field, ylabel, panel) in zip(axes.flat, specifications, strict=True):
        axis.bar(x, [float(row[field]) for row in rows], color=colors, width=0.72)
        axis.set_xticks(x, labels, fontsize=7.5)
        axis.set_ylabel(ylabel)
        axis.set_title(panel, loc="left", fontweight="bold")
        axis.grid(axis="y", alpha=0.2)
    figure.suptitle(
        "Population structure across sampled terminal lobules",
        fontsize=16,
        fontweight="bold",
    )
    figure.tight_layout()
    png = output / "phase0-multilobule-selection-summary.png"
    svg = output / "phase0-multilobule-selection-summary.svg"
    figure.savefig(png, dpi=220, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def _write_report(
    output: Path, rows: list[dict[str, object]]
) -> tuple[Path, Path]:
    png, _ = _plot_summary(output, rows)
    header = (
        "| Condition | Hosts | Lobules/host | Alpha D1 | Gamma D1 | FST | Mean TV |\n"
        "|---|---:|---:|---:|---:|---:|---:|"
    )
    body = "\n".join(
        "| {condition_id} | {replicates} | {terminal_lobules} | "
        "{mean_alpha_hill_q1:.3g} | {mean_gamma_hill_q1:.3g} | "
        "{mean_fst:.3g} | {mean_mean_pairwise_total_variation:.3g} |".format(
            **row
        )
        for row in rows
    )
    markdown = "\n".join(
        (
            "# Phase 0 multi-lobule recurrent-selection experiment",
            "",
            "For each simulated host, terminal lobules are selected first. The model "
            "then simulates only the branching subtree that connects them. Every "
            "retained split partitions the complete parental population, and daughter "
            "lobules evolve independently without migration.",
            "",
            "Neutral and selected conditions use the same sampled terminal topology. "
            "Mutation effects are drawn in both arms; only the selected arm uses "
            "within-host fitness as a reproductive weight.",
            "",
            header,
            body,
            "",
            "![Multi-lobule summary](phase0-multilobule-selection-summary.png)",
            "",
            "Analysis-ready files include host summaries, every terminal at birth, "
            "maturity and host death, exact strain counts, pairwise distances with "
            "shared branch depth, and strain occupancy across terminal lobules.",
            "",
        )
    )
    markdown_path = output / "phase0-multilobule-selection-report.md"
    markdown_path.write_text(markdown)

    encoded = base64.b64encode(png.read_bytes()).decode("ascii")
    html_rows = "".join(
        "<tr>"
        f"<td>{html.escape(str(row['condition_id']))}</td>"
        f"<td>{int(row['replicates'])}</td>"
        f"<td>{int(row['terminal_lobules'])}</td>"
        f"<td>{float(row['mean_alpha_hill_q1']):.3g}</td>"
        f"<td>{float(row['mean_gamma_hill_q1']):.3g}</td>"
        f"<td>{float(row['mean_fst']):.3g}</td>"
        f"<td>{float(row['mean_mean_pairwise_total_variation']):.3g}</td>"
        "</tr>"
        for row in rows
    )
    html_path = output / "phase0-multilobule-selection-report.html"
    html_path.write_text(
        "<!doctype html><meta charset='utf-8'><title>Phase 0 multi-lobule "
        "selection</title><style>body{font-family:system-ui;max-width:1100px;"
        "margin:2rem auto;padding:0 1rem;color:#26364A}table{border-collapse:"
        "collapse;width:100%}th,td{padding:.45rem;border-bottom:1px solid #ddd;"
        "text-align:right}th:first-child,td:first-child{text-align:left}img{max-"
        "width:100%}</style><h1>Phase 0 multi-lobule recurrent-selection "
        "experiment</h1><p>The smallest connecting subtree is simulated exactly; "
        "separated daughter lobules never migrate.</p><table><thead><tr><th>"
        "Condition</th><th>Hosts</th><th>Lobules/host</th><th>Alpha D1</th>"
        "<th>Gamma D1</th><th>FST</th><th>Mean TV</th></tr></thead><tbody>"
        f"{html_rows}</tbody></table><img alt='Multi-lobule summary' "
        f"src='data:image/png;base64,{encoded}'>"
    )
    return markdown_path, html_path


def _write_condition_summary(output: Path, rows: list[dict[str, object]]) -> None:
    from trophosome.phase0_recurrent_selection import _write_csv

    _write_csv(output / "condition-summary.csv", rows)


def main() -> int:
    args = _parser().parse_args()
    all_conditions = design_conditions()
    if args.list_conditions:
        for condition in all_conditions:
            print(condition.condition_id)
        return 0
    selected = _select_conditions(all_conditions, args.condition)
    repetitions = 2 if args.smoke else args.replicates
    terminal_lobules = 4 if args.smoke else args.terminal_lobules

    if args.dry_run:
        print(
            f"Resolved {len(selected)} conditions × {repetitions} hosts × "
            f"{terminal_lobules} terminal lobules; jobs={args.jobs}."
        )
        print(
            "Neutral/selected pairs share the sampled terminal topology; "
            "their mutation and reproduction draws remain independent."
        )
        for condition in selected:
            print(
                f"{condition.condition_id}: {1 << condition.depth:,} available "
                f"terminals; depth={condition.depth}; K_lobule="
                f"{condition.lobule_capacity:,}"
            )
        return 0

    initialize_multilobule_output(
        args.output,
        all_conditions,
        master_seed=args.seed,
    )
    if args.prepare_only:
        print(f"Prepared {args.output} with {len(all_conditions)} frozen conditions.")
        return 0

    if not args.analysis_only:
        completed, skipped = run_multilobule_blocks(
            args.output,
            selected,
            repetitions=repetitions,
            terminal_lobules=terminal_lobules,
            master_seed=args.seed,
            seed_block=args.seed_block,
            jobs=args.jobs,
            resume=args.resume,
        )
        print(f"Completed {len(completed)} blocks; reused {skipped} blocks.")

    tables = compile_multilobule_tables(args.output, all_conditions)
    if tables["host"]:
        rows = _condition_summary(tables["host"])
        _write_condition_summary(args.output, rows)
        markdown, html_path = _write_report(args.output, rows)
        print(f"Compiled {len(tables['host'])} simulated hosts.")
        print(markdown)
        print(html_path)
    else:
        print("No completed blocks are available to summarize.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
