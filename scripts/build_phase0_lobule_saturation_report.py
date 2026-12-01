#!/usr/bin/env python3
"""Build a standalone, biologist-friendly lobule-saturation report."""

from __future__ import annotations

import argparse
import base64
import csv
import html
import os
from collections import defaultdict
from pathlib import Path

import numpy as np

os.environ.setdefault("MPLCONFIGDIR", "/tmp/trophosome-mpl")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

NAVY = "#172033"
MUTED = "#65738A"
GRID = "#DCE3EC"
STYLES = {
    ("blue", False): "#7BAAF7",
    ("blue", True): "#1F5AA6",
    ("yellow", False): "#F4BD55",
    ("yellow", True): "#B66500",
}
METRICS = (
    ("fst", "Differentiation among lobules, FST", "A"),
    (
        "mean_pairwise_total_variation",
        "Mean compositional distance between lobules",
        "B",
    ),
    ("gamma_hill_q1", "Pooled within-host diversity, Hill q=1", "C"),
    ("beta_hill_q1", "Among-lobule diversity multiplier", "D"),
)


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _selected(row: dict[str, str]) -> bool:
    return row["within_host_selection"].lower() == "true"


def _style(axis: plt.Axes) -> None:
    axis.spines[["top", "right"]].set_visible(False)
    axis.spines[["left", "bottom"]].set_color(GRID)
    axis.grid(axis="y", color=GRID, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.tick_params(colors=MUTED)


def _condition_label(row: dict[str, str]) -> str:
    history = "Rapid" if row["history_id"] == "blue" else "Prolonged"
    architecture = (
        "larger lobules"
        if row["architecture_id"] == "large-lobules"
        else "smaller lobules"
    )
    selection = "selection" if _selected(row) else "neutral"
    return f"{history}, {architecture}, {selection}"


def _saturation_figure(output: Path, rows: list[dict[str, str]]) -> tuple[Path, Path]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[row["condition_id"]].append(row)
    figure, axes = plt.subplots(2, 2, figsize=(15.5, 10.5))
    for axis, (metric, ylabel, panel) in zip(axes.flat, METRICS, strict=True):
        _style(axis)
        for selected_rows in grouped.values():
            ordered = sorted(selected_rows, key=lambda item: int(item["q"]))
            first = ordered[0]
            q = np.asarray([int(item["q"]) for item in ordered])
            mean = np.asarray([float(item[f"mean_{metric}"]) for item in ordered])
            ci = 1.96 * np.asarray([float(item[f"se_{metric}"]) for item in ordered])
            color = STYLES[(first["history_id"], _selected(first))]
            linestyle = "-" if first["architecture_id"] == "large-lobules" else "--"
            marker = "D" if _selected(first) else "o"
            axis.errorbar(
                q,
                mean,
                yerr=ci,
                color=color,
                linestyle=linestyle,
                marker=marker,
                markersize=5,
                linewidth=1.7,
                capsize=2.5,
                label=_condition_label(first),
            )
        axis.set_xscale("log", base=2)
        axis.set_xticks((16, 32, 64, 128), ("16", "32", "64", "128"))
        axis.set_xlabel("Terminal lobules sampled per host, q")
        axis.set_ylabel(ylabel)
        axis.set_title(panel, loc="left", color=NAVY, fontweight="bold")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    figure.legend(
        handles,
        labels,
        loc="lower center",
        ncol=2,
        frameon=False,
        fontsize=8.5,
        bbox_to_anchor=(0.5, 0.005),
    )
    figure.suptitle(
        "Do within-host heterogeneity estimates stabilize as more lobules are sampled?",
        color=NAVY,
        fontweight="bold",
        fontsize=17,
        y=0.985,
    )
    figure.text(
        0.5,
        0.948,
        "Every curve uses nested subsets of the same 32 simulated hosts; bars are "
        "approximate 95% confidence intervals among hosts.",
        ha="center",
        color=MUTED,
        fontsize=10,
    )
    figure.tight_layout(rect=(0, 0.13, 1, 0.92))
    png = output / "phase0-lobule-saturation-curves.png"
    svg = output / "phase0-lobule-saturation-curves.svg"
    figure.savefig(png, dpi=220, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def _convergence_figure(output: Path, rows: list[dict[str, str]]) -> tuple[Path, Path]:
    wanted = {"fst", "mean_pairwise_total_variation"}
    grouped: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        if row["metric"] in wanted:
            grouped[(row["condition_id"], row["metric"])].append(row)
    figure, axes = plt.subplots(1, 2, figsize=(14.5, 5.3))
    for axis, metric in zip(
        axes, ("fst", "mean_pairwise_total_variation"), strict=True
    ):
        _style(axis)
        for (condition_id, selected_metric), selected_rows in grouped.items():
            if selected_metric != metric:
                continue
            ordered = sorted(selected_rows, key=lambda item: int(item["q"]))
            first = ordered[0]
            q = [int(item["q"]) for item in ordered]
            values = [
                float(item["mean_absolute_difference_from_qmax"]) for item in ordered
            ]
            color = STYLES[(first["history_id"], _selected(first))]
            linestyle = "-" if first["architecture_id"] == "large-lobules" else "--"
            axis.plot(
                q,
                values,
                color=color,
                linestyle=linestyle,
                marker="D" if _selected(first) else "o",
                linewidth=1.7,
                markersize=5,
                label=condition_id,
            )
        axis.set_xscale("log", base=2)
        axis.set_xticks((16, 32, 64, 128), ("16", "32", "64", "128"))
        axis.set_xlabel("Terminal lobules sampled per host, q")
        axis.set_ylabel("Mean absolute difference from q=128")
        title = "A  FST convergence" if metric == "fst" else "B  TV convergence"
        axis.set_title(title, loc="left", color=NAVY, fontweight="bold")
        axis.set_ylim(bottom=0)
    figure.suptitle(
        "Sampling error declines as each host contributes more lobules",
        color=NAVY,
        fontweight="bold",
        fontsize=16,
        y=1.01,
    )
    figure.tight_layout()
    png = output / "phase0-lobule-saturation-convergence.png"
    svg = output / "phase0-lobule-saturation-convergence.svg"
    figure.savefig(png, dpi=220, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def _embed(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("ascii")


def _lookup_convergence(
    rows: list[dict[str, str]], condition_id: str, q: int, metric: str
) -> float:
    return next(
        float(row["mean_absolute_difference_from_qmax"])
        for row in rows
        if row["condition_id"] == condition_id
        and int(row["q"]) == q
        and row["metric"] == metric
    )


def build_report(output: Path) -> tuple[Path, Path]:
    condition_rows = _read(output / "saturation-condition-summary.csv")
    host_rows = _read(output / "saturation-host-summary.csv")
    convergence_rows = _read(output / "saturation-convergence-summary.csv")
    if not condition_rows or not host_rows:
        raise RuntimeError("compiled lobule-saturation tables are empty")
    curve_png, _curve_svg = _saturation_figure(output, condition_rows)

    condition_lookup = {row["condition_id"]: row for row in condition_rows}
    enriched_convergence: list[dict[str, str]] = []
    for row in convergence_rows:
        enriched_convergence.append({**condition_lookup[row["condition_id"]], **row})
    convergence_png, _convergence_svg = _convergence_figure(
        output, enriched_convergence
    )

    q_values = sorted({int(row["q"]) for row in condition_rows})
    condition_ids = sorted({row["condition_id"] for row in condition_rows})
    hosts = len(
        {
            (row["seed_block"], row["replicate_index"])
            for row in host_rows
            if row["condition_id"] == condition_ids[0] and int(row["q"]) == q_values[-1]
        }
    )
    q32_fst = np.asarray(
        [
            _lookup_convergence(convergence_rows, condition_id, 32, "fst")
            for condition_id in condition_ids
        ]
    )
    q32_tv = np.asarray(
        [
            _lookup_convergence(
                convergence_rows,
                condition_id,
                32,
                "mean_pairwise_total_variation",
            )
            for condition_id in condition_ids
        ]
    )
    table_rows = []
    html_rows = []
    for condition_id in condition_ids:
        q32 = next(
            row
            for row in condition_rows
            if row["condition_id"] == condition_id and int(row["q"]) == 32
        )
        q128 = next(
            row
            for row in condition_rows
            if row["condition_id"] == condition_id and int(row["q"]) == 128
        )
        mad_fst = _lookup_convergence(convergence_rows, condition_id, 32, "fst")
        mad_tv = _lookup_convergence(
            convergence_rows,
            condition_id,
            32,
            "mean_pairwise_total_variation",
        )
        table_rows.append(
            f"| {condition_id} | {float(q32['mean_fst']):.3g} | "
            f"{float(q128['mean_fst']):.3g} | {mad_fst:.3g} | {mad_tv:.3g} |"
        )
        html_rows.append(
            "<tr>"
            f"<td>{html.escape(condition_id)}</td>"
            f"<td>{float(q32['mean_fst']):.3g}</td>"
            f"<td>{float(q128['mean_fst']):.3g}</td>"
            f"<td>{mad_fst:.3g}</td><td>{mad_tv:.3g}</td></tr>"
        )

    methods = (
        f"The experiment simulated {hosts} independent hosts in each of 8 "
        "conditions. Each host was generated once with 128 sampled terminal "
        "lobules. A random sampling rank was assigned before simulation, making "
        "q=16 a subset of q=32, q=32 a subset of q=64, and q=64 a subset of "
        "q=128. Therefore changes along a curve reflect lobule sampling, not a "
        "different host pedigree. Neutral and selected arms share terminal "
        "topologies but have independent mutation and reproduction draws."
    )
    summary = (
        f"Across conditions, the mean absolute q=32 versus q=128 difference was "
        f"{float(np.mean(q32_fst)):.3g} for FST and "
        f"{float(np.mean(q32_tv)):.3g} for mean pairwise total variation."
    )
    markdown = "\n".join(
        (
            "# Phase 0 terminal-lobule saturation experiment",
            "",
            methods,
            "",
            summary,
            "",
            "![Saturation curves](phase0-lobule-saturation-curves.png)",
            "",
            "![Convergence](phase0-lobule-saturation-convergence.png)",
            "",
            "## q=32 compared with q=128",
            "",
            "| Condition | Mean FST q=32 | Mean FST q=128 | "
            "Host-level FST MAD | Host-level TV MAD |",
            "|---|---:|---:|---:|---:|",
            *table_rows,
            "",
            "The compiled output deliberately omits a multi-million-row raw "
            "pair table. Exact q=128 pairwise values and strain states remain in "
            "the restartable NPZ blocks; the portable release contains host-level "
            "nested-q metrics and shared-depth aggregates.",
            "",
        )
    )
    markdown_path = output / "phase0-lobule-saturation-report.md"
    markdown_path.write_text(markdown, encoding="utf-8")

    html_path = output / "phase0-lobule-saturation-report.html"
    html_path.write_text(
        "<!doctype html><html><head><meta charset='utf-8'><title>Phase 0 "
        "lobule saturation</title><style>body{font-family:system-ui;max-width:"
        "1200px;margin:2rem auto;padding:0 1rem;color:#172033;line-height:1.5}"
        "h1,h2{color:#172033}img{max-width:100%;height:auto;margin:1rem 0 2rem}"
        "table{border-collapse:collapse;width:100%;font-size:.9rem}th,td{padding:"
        ".45rem;border-bottom:1px solid #dce3ec;text-align:right}th:first-child,"
        "td:first-child{text-align:left}.note{background:#f4f7fa;padding:1rem;"
        "border-left:4px solid #65738a}</style></head><body><h1>Phase 0 "
        "terminal-lobule saturation experiment</h1>"
        f"<p>{html.escape(methods)}</p><p><strong>{html.escape(summary)}</strong>"
        "</p>"
        f"<img alt='Saturation curves' src='data:image/png;base64,{_embed(curve_png)}'>"
        "<img alt='Convergence curves' src='data:image/png;base64,"
        f"{_embed(convergence_png)}'>"
        "<h2>q=32 compared with q=128</h2><table><thead><tr><th>Condition</th>"
        "<th>Mean FST q=32</th><th>Mean FST q=128</th><th>Host-level FST MAD"
        "</th><th>Host-level TV MAD</th></tr></thead><tbody>"
        + "".join(html_rows)
        + "</tbody></table><p class='note'>The portable release contains compact "
        "nested-q and shared-depth summaries. Exact q=128 pairwise values and "
        "endpoint strain states remain in the restartable NPZ blocks.</p></body>"
        "</html>",
        encoding="utf-8",
    )
    return markdown_path, html_path


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/phase0-lobule-saturation"),
    )
    return parser


def main() -> int:
    args = _parser().parse_args()
    markdown, html_path = build_report(args.output.expanduser().resolve())
    print(markdown)
    print(html_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
