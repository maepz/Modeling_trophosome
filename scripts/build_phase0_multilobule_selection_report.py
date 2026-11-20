#!/usr/bin/env python3
"""Build a biologist-friendly report for the multi-lobule selection run."""

from __future__ import annotations

import argparse
import base64
import csv
import html
import os
from collections import defaultdict
from pathlib import Path
from statistics import mean

import numpy as np

os.environ.setdefault("MPLCONFIGDIR", "/tmp/trophosome-mpl")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

NAVY = "#172033"
MUTED = "#65738A"
GRID = "#DCE3EC"
NEUTRAL = "#57718A"
SELECTED = "#C13D64"
BLUE = "#2F6EB5"
YELLOW = "#D88A00"

CELL_ORDER = (
    ("blue", "large-lobules"),
    ("blue", "small-lobules"),
    ("yellow", "large-lobules"),
    ("yellow", "small-lobules"),
)
CELL_LABELS = (
    "Rapid growth\nlarger lobules",
    "Rapid growth\nsmaller lobules",
    "Prolonged growth\nlarger lobules",
    "Prolonged growth\nsmaller lobules",
)
MILESTONES = ("terminal_birth", "mature", "host_death")
MILESTONE_LABELS = ("Terminal birth", "Local maturity", "Host death")


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _selected(row: dict[str, str]) -> bool:
    return row["within_host_selection"].lower() == "true"


def _cell_index(row: dict[str, str]) -> int:
    return CELL_ORDER.index((row["history_id"], row["architecture_id"]))


def _style(axis: plt.Axes) -> None:
    axis.spines[["top", "right"]].set_visible(False)
    axis.spines[["left", "bottom"]].set_color(GRID)
    axis.grid(axis="y", color=GRID, linewidth=0.8, alpha=0.8)
    axis.set_axisbelow(True)
    axis.tick_params(colors=MUTED)


def _host_metric_panel(
    axis: plt.Axes,
    rows: list[dict[str, str]],
    field: str,
    ylabel: str,
    panel: str,
) -> None:
    _style(axis)
    rng = np.random.default_rng(17)
    for cell_index in range(4):
        for selected, offset, color, marker in (
            (False, -0.16, NEUTRAL, "o"),
            (True, 0.16, SELECTED, "D"),
        ):
            values = [
                float(row[field])
                for row in rows
                if _cell_index(row) == cell_index and _selected(row) == selected
            ]
            x = cell_index + offset
            jitter = rng.uniform(-0.025, 0.025, len(values))
            axis.scatter(
                x + jitter,
                values,
                s=33,
                color=color,
                alpha=0.62,
                marker=marker,
                zorder=3,
            )
            if values:
                axis.scatter(
                    [x],
                    [mean(values)],
                    s=95,
                    facecolor="white",
                    edgecolor=color,
                    linewidth=2.0,
                    marker=marker,
                    zorder=4,
                )
        neutral_values = [
            float(row[field])
            for row in rows
            if _cell_index(row) == cell_index and not _selected(row)
        ]
        selected_values = [
            float(row[field])
            for row in rows
            if _cell_index(row) == cell_index and _selected(row)
        ]
        if neutral_values and selected_values:
            axis.plot(
                [cell_index - 0.16, cell_index + 0.16],
                [mean(neutral_values), mean(selected_values)],
                color=GRID,
                linewidth=1.5,
                zorder=2,
            )
    axis.set_xticks(range(4), CELL_LABELS, fontsize=8)
    axis.set_ylabel(ylabel)
    axis.set_title(panel, loc="left", color=NAVY, fontweight="bold")


def _overview_figure(output: Path, rows: list[dict[str, str]]) -> tuple[Path, Path]:
    condition_ids = {row["condition_id"] for row in rows}
    host_coordinates = {
        (row["condition_id"], row["seed_block"], row["replicate_index"])
        for row in rows
    }
    hosts_per_condition = len(host_coordinates) // len(condition_ids)
    terminal_lobules = len({int(row["terminal_lobules"]) for row in rows})
    if terminal_lobules != 1:
        raise RuntimeError("overview requires one sampled-lobule count")
    q = int(rows[0]["terminal_lobules"])
    figure, axes = plt.subplots(2, 2, figsize=(14.5, 9.5))
    panels = (
        ("alpha_hill_q1", "Within-lobule diversity, Hill q=1", "A  Local diversity"),
        ("gamma_hill_q1", "Pooled-host diversity, Hill q=1", "B  Host-wide diversity"),
        ("fst", "Haplotype FST among lobules", "C  Population differentiation"),
        (
            "mean_pairwise_total_variation",
            "Mean pairwise total-variation distance",
            "D  Compositional separation",
        ),
    )
    for axis, (field, ylabel, panel) in zip(axes.flat, panels, strict=True):
        _host_metric_panel(axis, rows, field, ylabel, panel)
    handles = (
        plt.Line2D(
            [], [], color=NEUTRAL, marker="o", linestyle="", label="Neutral"
        ),
        plt.Line2D(
            [], [], color=SELECTED, marker="D", linestyle="", label="Selection"
        ),
    )
    axes[0, 0].legend(handles=handles, loc="upper right", frameon=False)
    figure.suptitle(
        "Selection and terminal-lobule community structure",
        fontsize=18,
        fontweight="bold",
        color=NAVY,
        y=0.985,
    )
    figure.text(
        0.5,
        0.948,
        "Each small point is one simulated host; open symbols are means. "
        f"{hosts_per_condition} hosts and {q} sampled lobules per condition.",
        ha="center",
        color=MUTED,
        fontsize=10,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.92))
    png = output / "phase0-multilobule-selection-pilot-overview.png"
    svg = output / "phase0-multilobule-selection-pilot-overview.svg"
    figure.savefig(png, dpi=220, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def _mechanism_figure(output: Path, rows: list[dict[str, str]]) -> tuple[Path, Path]:
    figure, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    specifications = (
        (
            "beta_hill_q1",
            "Gamma / mean alpha diversity",
            "A  Diversity partitioning",
            None,
        ),
        (
            "founder_loss_fraction",
            "Fraction of terminal lobules",
            "B  Founder strain absent at death",
            (0, 1.04),
        ),
        (
            "novel_fixation_fraction",
            "Fraction of terminal lobules",
            "C  Novel strain ≥99.9%",
            (0, 1.04),
        ),
    )
    for axis, (field, ylabel, title, limits) in zip(
        axes, specifications, strict=True
    ):
        _host_metric_panel(axis, rows, field, ylabel, title)
        if limits is not None:
            axis.set_ylim(*limits)
    figure.suptitle(
        "Why pooled diversity rises while individual lobules remain simple",
        fontsize=17,
        fontweight="bold",
        color=NAVY,
        y=1.03,
    )
    handles = (
        plt.Line2D(
            [], [], color=NEUTRAL, marker="o", linestyle="", label="Neutral"
        ),
        plt.Line2D(
            [], [], color=SELECTED, marker="D", linestyle="", label="Selection"
        ),
    )
    figure.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.03),
        ncol=2,
        frameon=False,
    )
    figure.tight_layout(rect=(0, 0.08, 1, 1))
    png = output / "phase0-multilobule-selection-pilot-mechanism.png"
    svg = output / "phase0-multilobule-selection-pilot-mechanism.svg"
    figure.savefig(png, dpi=220, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def _depth_figure(output: Path, rows: list[dict[str, str]]) -> tuple[Path, Path]:
    terminal_lobules = 1 + max(
        max(int(row["terminal_i"]), int(row["terminal_j"])) for row in rows
    )
    figure, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), sharey=True)
    for axis, selected, title in zip(
        axes,
        (False, True),
        ("A  Neutral", "B  Within-host selection"),
        strict=True,
    ):
        _style(axis)
        selected_rows = [row for row in rows if _selected(row) == selected]
        for history_id, color, marker, label in (
            ("blue", BLUE, "o", "Rapid growth"),
            ("yellow", YELLOW, "s", "Prolonged growth"),
        ):
            subset = [row for row in selected_rows if row["history_id"] == history_id]
            x = np.asarray([int(row["shared_branch_depth"]) for row in subset])
            y = np.asarray([float(row["total_variation"]) for row in subset])
            axis.scatter(x, y, color=color, marker=marker, alpha=0.42, s=30)
            grouped: dict[int, list[float]] = defaultdict(list)
            for depth, value in zip(x, y, strict=True):
                grouped[int(depth)].append(float(value))
            ordered = sorted(grouped)
            if ordered:
                axis.plot(
                    ordered,
                    [mean(grouped[depth]) for depth in ordered],
                    color=color,
                    marker=marker,
                    linewidth=1.8,
                    label=label,
                )
        axis.set_xlabel("Shared branching depth (levels)")
        axis.set_title(title, loc="left", color=NAVY, fontweight="bold")
        axis.set_ylim(-0.04, 1.04)
        axis.set_xticks(sorted({int(row["shared_branch_depth"]) for row in rows}))
    axes[0].set_ylabel("Pairwise total-variation distance")
    axes[0].legend(frameon=False, loc="upper right")
    figure.suptitle(
        (
            "Few sampled lobules provide little power to resolve a "
            "distance–depth relationship"
            if terminal_lobules < 16
            else "Compositional distance across shared branching depths"
        ),
        fontsize=16,
        fontweight="bold",
        color=NAVY,
        y=1.02,
    )
    figure.tight_layout()
    png = output / "phase0-multilobule-selection-pilot-shared-depth.png"
    svg = output / "phase0-multilobule-selection-pilot-shared-depth.svg"
    figure.savefig(png, dpi=220, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def _milestone_figure(output: Path, rows: list[dict[str, str]]) -> tuple[Path, Path]:
    condition_ids = {row["condition_id"] for row in rows}
    host_coordinates = {
        (row["condition_id"], row["seed_block"], row["replicate_index"])
        for row in rows
    }
    hosts_per_condition = len(host_coordinates) // len(condition_ids)
    first = rows[0]
    terminal_lobules = len(
        {
            row["terminal_id"]
            for row in rows
            if row["condition_id"] == first["condition_id"]
            and row["seed_block"] == first["seed_block"]
            and row["replicate_index"] == first["replicate_index"]
            and row["milestone"] == MILESTONES[0]
        }
    )
    observations = hosts_per_condition * terminal_lobules
    figure, axes = plt.subplots(
        2, 2, figsize=(13.5, 9), sharex=True, sharey=True
    )
    for cell_index, axis in enumerate(axes.flat):
        _style(axis)
        cell_rows = [row for row in rows if _cell_index(row) == cell_index]
        for selected, color, marker, label in (
            (False, NEUTRAL, "o", "Neutral"),
            (True, SELECTED, "D", "Selection"),
        ):
            means = []
            for milestone in MILESTONES:
                values = [
                    float(row["hill_q1"])
                    for row in cell_rows
                    if _selected(row) == selected and row["milestone"] == milestone
                ]
                means.append(mean(values))
            axis.plot(
                range(3),
                means,
                color=color,
                marker=marker,
                linewidth=2,
                label=label,
            )
        axis.set_xticks(range(3), MILESTONE_LABELS, rotation=12, ha="right")
        axis.set_ylabel("Mean terminal-lobule Hill q=1")
        axis.set_title(CELL_LABELS[cell_index].replace("\n", " · "), color=NAVY)
    axes[0, 0].legend(frameon=False)
    figure.suptitle(
        "Terminal-lobule diversity through the three recorded milestones",
        fontsize=17,
        fontweight="bold",
        color=NAVY,
        y=0.99,
    )
    figure.text(
        0.5,
        0.945,
        f"Means pool {observations:,} terminal observations per condition "
        f"({terminal_lobules} lobules × {hosts_per_condition} hosts); lobules "
        "from the same host are not independent replicates.",
        ha="center",
        color=MUTED,
        fontsize=9.5,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.92))
    png = output / "phase0-multilobule-selection-pilot-milestones.png"
    svg = output / "phase0-multilobule-selection-pilot-milestones.svg"
    figure.savefig(png, dpi=220, bbox_inches="tight")
    figure.savefig(svg, bbox_inches="tight")
    plt.close(figure)
    return png, svg


def _averages(rows: list[dict[str, str]], selected: bool) -> dict[str, float]:
    subset = [row for row in rows if _selected(row) == selected]
    fields = (
        "alpha_hill_q1",
        "gamma_hill_q1",
        "beta_hill_q1",
        "fst",
        "mean_pairwise_total_variation",
        "founder_loss_fraction",
        "novel_fixation_fraction",
    )
    return {field: mean(float(row[field]) for row in subset) for field in fields}


def _cell_table(rows: list[dict[str, str]]) -> list[dict[str, object]]:
    result: list[dict[str, object]] = []
    for cell_index, (history, architecture) in enumerate(CELL_ORDER):
        for selected in (False, True):
            subset = [
                row
                for row in rows
                if _cell_index(row) == cell_index and _selected(row) == selected
            ]
            result.append(
                {
                    "history": "Rapid" if history == "blue" else "Prolonged",
                    "architecture": (
                        "Larger lobules"
                        if architecture == "large-lobules"
                        else "Smaller lobules"
                    ),
                    "selection": "Selected" if selected else "Neutral",
                    "alpha": mean(float(row["alpha_hill_q1"]) for row in subset),
                    "gamma": mean(float(row["gamma_hill_q1"]) for row in subset),
                    "beta": mean(float(row["beta_hill_q1"]) for row in subset),
                    "fst": mean(float(row["fst"]) for row in subset),
                    "tv": mean(
                        float(row["mean_pairwise_total_variation"])
                        for row in subset
                    ),
                }
            )
    return result


def _markdown_table(rows: list[dict[str, object]]) -> str:
    lines = [
        "| Growth | Lobules | Selection | Alpha D1 | Gamma D1 | Beta D1 | "
        "FST | Mean TV |",
        "|---|---|---|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        lines.append(
            "| {history} | {architecture} | {selection} | {alpha:.2f} | "
            "{gamma:.2f} | {beta:.2f} | {fst:.2f} | {tv:.2f} |".format(**row)
        )
    return "\n".join(lines)


def _html_table(rows: list[dict[str, object]]) -> str:
    body = "".join(
        "<tr>"
        f"<td>{html.escape(str(row['history']))}</td>"
        f"<td>{html.escape(str(row['architecture']))}</td>"
        f"<td>{html.escape(str(row['selection']))}</td>"
        f"<td>{float(row['alpha']):.2f}</td>"
        f"<td>{float(row['gamma']):.2f}</td>"
        f"<td>{float(row['beta']):.2f}</td>"
        f"<td>{float(row['fst']):.2f}</td>"
        f"<td>{float(row['tv']):.2f}</td>"
        "</tr>"
        for row in rows
    )
    return (
        "<table><thead><tr><th>Growth</th><th>Lobules</th><th>Selection</th>"
        "<th>Alpha D1</th><th>Gamma D1</th><th>Beta D1</th><th>FST</th>"
        f"<th>Mean TV</th></tr></thead><tbody>{body}</tbody></table>"
    )


def _data_uri(path: Path) -> str:
    return "data:image/png;base64," + base64.b64encode(path.read_bytes()).decode()


def build_report(output: Path) -> tuple[Path, Path]:
    host_rows = _read(output / "host-summary.csv")
    terminal_rows = _read(output / "terminal-summary.csv")
    pair_rows = _read(output / "terminal-pairwise.csv")
    if not host_rows:
        raise RuntimeError("host-summary.csv contains no completed hosts")
    host_count = len(host_rows)
    conditions = len({row["condition_id"] for row in host_rows})
    host_coordinates = {
        (row["condition_id"], row["seed_block"], row["replicate_index"])
        for row in host_rows
    }
    hosts_per_condition = len(host_coordinates) // conditions
    lobules = sorted({int(row["terminal_lobules"]) for row in host_rows})
    if len(lobules) != 1:
        raise RuntimeError("the report requires one sampled-lobule count")
    overview, _ = _overview_figure(output, host_rows)
    mechanism, _ = _mechanism_figure(output, host_rows)
    depth, _ = _depth_figure(output, pair_rows)
    milestones, _ = _milestone_figure(output, terminal_rows)

    neutral = _averages(host_rows, False)
    selected = _averages(host_rows, True)
    table_rows = _cell_table(host_rows)
    exploratory = hosts_per_condition < 20 or lobules[0] < 16
    scope_text = (
        f"This completed run contains {conditions} conditions, "
        f"{hosts_per_condition} "
        f"simulated hosts per condition and {lobules[0]} sampled terminal lobules "
        f"per host ({host_count} host-condition records in total)."
    )
    caution = (
        "This is an engineering smoke experiment. The estimates are deliberately "
        "too sparse for hypothesis tests, confidence intervals, or firm comparisons "
        "among growth histories and architectures."
        if exploratory
        else "This is the complete planned experiment. Host replicates, rather than "
        "individual lobules or lobule pairs, are the independent units."
    )
    report_label = (
        "Exploratory smoke-run report." if exploratory else "Complete experiment."
    )
    depth_interpretation = (
        "The neutral pilot weakly suggests that lobules sharing more branching "
        "levels may be more similar. Under selection, distances are already near "
        "their maximum for most pairs, leaving little gradient to estimate. Four "
        "sampled lobules generate only six pairs per host and cover few of the "
        "possible shared depths, so this relationship is not resolved here."
        if exploratory
        else "The complete experiment samples enough lobules to cover substantially "
        "more shared branching depths. The plotted host-pair observations can now "
        "be analysed with host-aware models; pairs from the same host must not be "
        "treated as independent replicates."
    )
    conclusion_text = (
        "The run validates the implementation and reveals a strong candidate "
        "selection effect. It does not establish its expected magnitude, "
        "whether smaller lobules are more differentiated, whether rapid and "
        "prolonged growth differ, or whether compositional distance increases "
        "with branch separation. Those comparisons require the planned 64-host, "
        "32-lobule experiment."
        if exploratory
        else "The complete experiment provides the planned replication for estimating "
        "selection, architecture and growth-history effects. Formal inference should "
        "use the host as the independent unit and account for the repeated lobules "
        "and lobule pairs nested within each host."
    )
    statistics_text = (
        "No significance tests are reported because the host is the independent "
        "unit and there are only two hosts per condition. Treating terminal "
        "lobules or lobule pairs as independent would be pseudoreplication."
        if exploratory
        else "The report remains descriptive. The exported host, terminal and pairwise "
        "tables provide the appropriate inputs for host-level or hierarchical "
        "statistical models without pseudoreplicating lobules."
    )
    interpretation = (
        f"Across the four growth–architecture combinations, selection changed mean "
        f"FST from {neutral['fst']:.2f} to {selected['fst']:.2f} and mean pairwise "
        f"total-variation distance from {neutral['mean_pairwise_total_variation']:.2f} "
        f"to {selected['mean_pairwise_total_variation']:.2f}. Mean within-lobule "
        f"diversity remained low ({neutral['alpha_hill_q1']:.2f} neutral; "
        f"{selected['alpha_hill_q1']:.2f} selected), while pooled-host diversity "
        f"rose from {neutral['gamma_hill_q1']:.2f} to "
        f"{selected['gamma_hill_q1']:.2f}."
    )
    fate_text = (
        f"The founder strain was absent from {selected['founder_loss_fraction']:.1%} "
        f"of selected terminal lobules on average, compared with "
        f"{neutral['founder_loss_fraction']:.1%} in neutral runs. A novel strain "
        f"occupied at least 99.9% of a terminal in "
        f"{selected['novel_fixation_fraction']:.1%} of selected lobules on average."
    )

    markdown = "\n".join(
        (
            "# Phase 0 multi-lobule selection report",
            "",
            f"> **{report_label}** " + caution,
            "",
            "## What was simulated",
            "",
            scope_text,
            "",
            "For each host, the model sampled terminal lobules and simulated only "
            "their exact connecting subtree. Every branch partitions the complete "
            "parental population, and daughter lobules do not exchange migrants.",
            "",
            "## Main pilot signal",
            "",
            interpretation,
            "",
            "This is the signature of **different low-diversity communities in "
            "different terminal lobules**: local alpha diversity stays small, but "
            "pooling lobules reveals many more strains and strong differentiation.",
            "",
            f"![Overview]({overview.name})",
            "",
            "## Strain replacement within terminal lobules",
            "",
            fate_text,
            "",
            "The likely mechanism in these pilot trajectories is independent local "
            "replacement after branches separate. Different mutant lineages win in "
            "different lobules, so a host can retain high pooled diversity even when "
            "each lobule is nearly monomorphic.",
            "",
            f"![Mechanism]({mechanism.name})",
            "",
            "## Does shared branching history predict similarity?",
            "",
            depth_interpretation,
            "",
            f"![Shared depth]({depth.name})",
            "",
            "## Changes from terminal birth to host death",
            "",
            "The milestone summaries describe the same sampled lobules at birth, "
            "local maturity and host death. They are repeated measurements, not "
            "independent replicates.",
            "",
            f"![Milestones]({milestones.name})",
            "",
            "## Condition means",
            "",
            _markdown_table(table_rows),
            "",
            "## What can and cannot be concluded",
            "",
            conclusion_text,
            "",
            statistics_text,
            "",
            "## Files available for further analysis",
            "",
            "- `host-summary.csv`: independent host-level summaries;",
            "- `terminal-summary.csv`: birth, maturity and death summaries;",
            "- `terminal-strain-counts.csv`: exact labelled strain counts;",
            "- `terminal-pairwise.csv`: compositional distance and shared depth;",
            "- `strain-occupancy.csv`: strain occupancy and pooled abundance;",
            "- `blocks/`: restartable raw simulation records and mutation graphs.",
            "",
        )
    )
    markdown_path = output / "phase0-multilobule-selection-biologist-report.md"
    markdown_path.write_text(markdown)

    warning_class = "warning" if exploratory else "complete"
    html_document = (
        "<!doctype html><html><head><meta charset='utf-8'><meta name='viewport' "
        "content='width=device-width,initial-scale=1'><title>Phase 0 multi-lobule "
        "selection report</title><style>body{font-family:system-ui,-apple-system,"
        "sans-serif;color:#172033;max-width:1180px;margin:2rem auto;padding:0 "
        "1.2rem;line-height:1.55}h1{font-size:2rem}h2{margin-top:2.2rem}"
        ".warning{background:#fff4dd;border-left:5px solid #d88a00;padding:1rem "
        "1.2rem}.complete{background:#edf6ef;border-left:5px solid #2d8a4b;"
        "padding:1rem 1.2rem}img{max-width:100%;height:auto;margin:.7rem 0 "
        "1.4rem}table{border-collapse:collapse;width:100%;font-size:.92rem}"
        "th,td{padding:.48rem;border-bottom:1px solid #dce3ec;text-align:right}"
        "th:first-child,td:first-child,th:nth-child(2),td:nth-child(2),"
        "th:nth-child(3),td:nth-child(3){text-align:left}code{background:#edf1f6;"
        "padding:.08rem .25rem}small{color:#65738a}</style></head><body>"
        "<h1>Phase 0 multi-lobule selection report</h1>"
        f"<div class='{warning_class}'><strong>{report_label}</strong> "
        f"{html.escape(caution)}</div><h2>What was simulated</h2>"
        f"<p>{html.escape(scope_text)} For each host, the model sampled terminal "
        "lobules and simulated only their exact connecting subtree. Every branch "
        "partitions the complete parental population, and daughter lobules do not "
        "exchange migrants.</p><h2>Main pilot signal</h2>"
        f"<p>{html.escape(interpretation)} This is the signature of <strong>different "
        "low-diversity communities in different terminal lobules</strong>: local "
        "alpha diversity stays small, but pooling lobules reveals many more strains "
        "and strong differentiation.</p>"
        f"<img alt='Diversity and differentiation overview' "
        f"src='{_data_uri(overview)}'>"
        "<h2>Strain replacement within terminal lobules</h2>"
        f"<p>{html.escape(fate_text)} The likely mechanism is independent local "
        "replacement after branches separate. Different mutant lineages win in "
        "different lobules.</p>"
        f"<img alt='Founder loss and novel fixation' src='{_data_uri(mechanism)}'>"
        "<h2>Does shared branching history predict similarity?</h2>"
        f"<p>{html.escape(depth_interpretation)}</p>"
        f"<img alt='Compositional distance by shared depth' src='{_data_uri(depth)}'>"
        "<h2>Changes from terminal birth to host death</h2><p>The milestone summaries "
        "describe repeated measurements of the same sampled lobules. Lobules from "
        "one host are not independent replicates.</p>"
        f"<img alt='Diversity at three terminal milestones' "
        f"src='{_data_uri(milestones)}'>"
        "<h2>Condition means</h2>" + _html_table(table_rows) +
        "<h2>What can and cannot be concluded</h2>"
        f"<p>{html.escape(conclusion_text)}</p>"
        f"<p>{html.escape(statistics_text)}</p>"
        "<h2>Files available for further analysis</h2><ul>"
        "<li><code>host-summary.csv</code>: independent host-level summaries</li>"
        "<li><code>terminal-summary.csv</code>: birth, maturity and death</li>"
        "<li><code>terminal-strain-counts.csv</code>: exact labelled counts</li>"
        "<li><code>terminal-pairwise.csv</code>: distance and shared depth</li>"
        "<li><code>strain-occupancy.csv</code>: occupancy and pooled abundance</li>"
        "<li><code>blocks/</code>: restartable records and mutation graphs</li>"
        "</ul></body></html>"
    )
    html_path = output / "phase0-multilobule-selection-biologist-report.html"
    html_path.write_text(html_document)
    return markdown_path, html_path


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Build the detailed Phase 0 multi-lobule selection report."
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/phase0-multilobule-selection"),
        help="Completed result directory containing compiled CSV tables.",
    )
    return parser


def main() -> int:
    args = _parser().parse_args()
    markdown, html_path = build_report(args.output)
    print(markdown)
    print(html_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
