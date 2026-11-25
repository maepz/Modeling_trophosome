#!/usr/bin/env python3
"""Compare panmictic and two arborescent architectures in four Phase 0 histories."""

from __future__ import annotations

import csv
import math
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import patheffects
from matplotlib.patches import Circle

REPOSITORY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY / "src"))

from trophosome.phase0_branching import (  # noqa: E402
    BranchingArchitecture,
    BranchingCondition,
    simulate_branching_replicates,
)
from trophosome.phase0_msprime import (  # noqa: E402
    build_msprime_validation_conditions,
    simulate_msprime_condition,
)

plt.switch_backend("Agg")

RESULTS = REPOSITORY / "results/phase0-architecture-demography-comparison"
FIGURES = REPOSITORY / "docs/figures/phase0-parameter-sensitivity"
PILOT = REPOSITORY / "results/phase0-branching-pilot/replicate-summary.csv"
PNG = FIGURES / "phase0-panmictic-arborescent-demography-comparison.png"
SVG = FIGURES / "phase0-panmictic-arborescent-demography-comparison.svg"
PDF = FIGURES / "phase0-panmictic-arborescent-demography-comparison.pdf"
SUMMARY = RESULTS / "architecture-demography-summary.csv"
FACTOR_TESTS = RESULTS / "factor-tests.csv"
VARIANCE_INFLUENCE = RESULTS / "variance-factor-influence.csv"
VARIANCE_COMPONENTS = RESULTS / "variance-anova-components.csv"
JACKPOT_INFLUENCE = RESULTS / "jackpot-factor-influence.csv"
JACKPOT_COMPONENTS = RESULTS / "jackpot-anova-components.csv"

REPETITIONS = 256
SAMPLE_SIZE = 256
MASTER_SEED = 20261124

HISTORY_ORDER = (
    "k1e9-reach-tenth",
    "k1e9-reach-end",
    "k1e5-reach-tenth",
    "k1e5-reach-end",
)
ARCHITECTURE_ORDER = ("panmictic", "large-lobules", "small-lobules")

COLORS = {
    "k1e9-reach-tenth": "#3B82F6",
    "k1e9-reach-end": "#10B981",
    "k1e5-reach-tenth": "#F59E0B",
    "k1e5-reach-end": "#EF4444",
}
MARKERS = {"panmictic": "o", "large-lobules": "^", "small-lobules": "s"}
ARCH_LABELS = {
    "panmictic": "Panmictic",
    "large-lobules": "Arborescent: larger lobules",
    "small-lobules": "Arborescent: smaller lobules",
}
HISTORY_LABELS = {
    "k1e9-reach-tenth": r"$K=10^9$" + "\n" + r"$t_K=T/10$",
    "k1e9-reach-end": r"$K=10^9$" + "\n" + r"$t_K=T$",
    "k1e5-reach-tenth": r"$K=10^5$" + "\n" + r"$t_K=T/10$",
    "k1e5-reach-end": r"$K=10^5$" + "\n" + r"$t_K=T$",
}

# Values used in the supplied panmictic figure.
DMU = {
    "k1e9-reach-tenth": 2.943e-3,
    "k1e9-reach-end": 2.900e-1,
    "k1e5-reach-tenth": 1.622e-2,
    "k1e5-reach-end": 1.140,
}


@dataclass(frozen=True)
class Cell:
    history_id: str
    architecture_id: str
    total_capacity: int
    target_generation: int
    depth: int | None
    lobule_capacity: int | None

    @property
    def cell_id(self) -> str:
        return f"{self.history_id}--{self.architecture_id}"


@dataclass
class Data:
    total_novel: np.ndarray
    largest_novel: np.ndarray


def cells() -> tuple[Cell, ...]:
    items: list[Cell] = []
    for history_id, total_capacity, target_generation in (
        ("k1e9-reach-tenth", 10**9, 1_000),
        ("k1e9-reach-end", 10**9, 10_000),
        ("k1e5-reach-tenth", 10**5, 1_000),
        ("k1e5-reach-end", 10**5, 10_000),
    ):
        items.append(
            Cell(history_id, "panmictic", total_capacity, target_generation, None, None)
        )
        if total_capacity == 10**9:
            architecture_specs = (
                ("large-lobules", 13, 122_070),
                ("small-lobules", 17, 7_630),
            )
        else:
            # Preserve the four-level contrast while keeping >= 1 cell per tip.
            architecture_specs = (("large-lobules", 9, 195), ("small-lobules", 13, 12))
        for architecture_id, depth, lobule_capacity in architecture_specs:
            items.append(
                Cell(
                    history_id,
                    architecture_id,
                    total_capacity,
                    target_generation,
                    depth,
                    lobule_capacity,
                )
            )
    return tuple(items)


def _cache_path(cell: Cell) -> Path:
    return RESULTS / "cells" / f"{cell.cell_id}.npz"


def _load_cache(cell: Cell) -> Data | None:
    path = _cache_path(cell)
    if not path.exists():
        return None
    with np.load(path, allow_pickle=False) as archive:
        if (
            int(archive["repetitions"]) != REPETITIONS
            or int(archive["sample_size"]) != SAMPLE_SIZE
        ):
            return None
        return Data(archive["total_novel"].copy(), archive["largest_novel"].copy())


def _save_cache(cell: Cell, data: Data) -> None:
    path = _cache_path(cell)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        path,
        total_novel=data.total_novel,
        largest_novel=data.largest_novel,
        repetitions=np.asarray(REPETITIONS),
        sample_size=np.asarray(SAMPLE_SIZE),
        master_seed=np.asarray(MASTER_SEED),
    )


def _load_k1e9_pilot() -> dict[str, Data]:
    values: dict[str, tuple[list[int], list[int]]] = {}
    mapping = {
        "blue": "k1e9-reach-tenth",
        "yellow": "k1e9-reach-end",
        "unbranched": "panmictic",
    }
    with PILOT.open(newline="") as handle:
        for row in csv.DictReader(handle):
            history = mapping[row["history_id"]]
            architecture = mapping.get(row["architecture_id"], row["architecture_id"])
            key = f"{history}--{architecture}"
            totals, largest = values.setdefault(key, ([], []))
            totals.append(round(float(row["total_novel_percent"]) * SAMPLE_SIZE / 100))
            largest.append(
                round(float(row["largest_novel_percent"]) * SAMPLE_SIZE / 100)
            )
    return {
        key: Data(np.asarray(total, dtype=int), np.asarray(largest, dtype=int))
        for key, (total, largest) in values.items()
    }


def _simulate(cell: Cell) -> tuple[str, Data]:
    if cell.architecture_id == "panmictic":
        condition = {
            item.history_id: item for item in build_msprime_validation_conditions()
        }[cell.history_id]
        result = simulate_msprime_condition(
            condition,
            sample_size=SAMPLE_SIZE,
            repetitions=REPETITIONS,
            mode="hybrid",
            master_seed=MASTER_SEED,
            demography_mode="smooth_exponential",
        )
        return cell.cell_id, Data(result.total_novel, result.largest_novel)

    assert cell.depth is not None and cell.lobule_capacity is not None
    architecture = BranchingArchitecture(
        architecture_id=cell.architecture_id,
        label=ARCH_LABELS[cell.architecture_id],
        depth=cell.depth,
        lobule_capacity=cell.lobule_capacity,
    )
    condition = BranchingCondition(
        condition_id=cell.cell_id,
        history_id=("blue" if cell.target_generation == 1_000 else "yellow"),
        history_label=HISTORY_LABELS[cell.history_id],
        architecture=architecture,
        infection_bottleneck=10,
        total_generations=10_000,
        growth_generations=cell.target_generation,
        mutation_probability=1.0e-5,
    )
    result = simulate_branching_replicates(
        condition,
        sample_size=SAMPLE_SIZE,
        replicate_indices=tuple(range(REPETITIONS)),
        master_seed=MASTER_SEED,
    )
    return cell.cell_id, Data(
        result.endpoint.total_novel, result.endpoint.largest_novel
    )


def obtain_data() -> dict[str, Data]:
    all_cells = cells()
    pilot = _load_k1e9_pilot()
    collected: dict[str, Data] = {}
    missing: list[Cell] = []
    for cell in all_cells:
        if cell.cell_id in pilot:
            collected[cell.cell_id] = pilot[cell.cell_id]
            continue
        cached = _load_cache(cell)
        if cached is not None:
            collected[cell.cell_id] = cached
        else:
            missing.append(cell)

    if missing:
        print(f"Running {len(missing)} missing cells with up to 4 workers", flush=True)
        with ProcessPoolExecutor(max_workers=min(4, len(missing))) as executor:
            futures = {executor.submit(_simulate, cell): cell for cell in missing}
            for future in as_completed(futures):
                cell = futures[future]
                cell_id, data = future.result()
                _save_cache(cell, data)
                collected[cell_id] = data
                print(f"Completed {cell_id}", flush=True)
    return collected


def summaries(data: dict[str, Data]) -> list[dict[str, object]]:
    by_id = {cell.cell_id: cell for cell in cells()}
    rows: list[dict[str, object]] = []
    for history_id in HISTORY_ORDER:
        for architecture_id in ARCHITECTURE_ORDER:
            cell_id = f"{history_id}--{architecture_id}"
            cell = by_id[cell_id]
            values = data[cell_id]
            total_percent = values.total_novel / SAMPLE_SIZE * 100
            largest_percent = values.largest_novel / SAMPLE_SIZE * 100
            rows.append(
                {
                    "history_id": history_id,
                    "architecture_id": architecture_id,
                    "replicates": len(total_percent),
                    "sample_size": SAMPLE_SIZE,
                    "target_total_capacity": cell.total_capacity,
                    "realized_total_capacity": (
                        cell.total_capacity
                        if architecture_id == "panmictic"
                        else (2 ** int(cell.depth)) * int(cell.lobule_capacity)
                    ),
                    "terminal_lobules": "" if cell.depth is None else 2**cell.depth,
                    "lobule_capacity": ""
                    if cell.lobule_capacity is None
                    else cell.lobule_capacity,
                    "global_Dmu": DMU[history_id],
                    "mean_total_novel_percent": float(np.mean(total_percent)),
                    "variance_total_novel_pp2": float(np.var(total_percent, ddof=1)),
                    "median_total_novel_percent": float(np.median(total_percent)),
                    "mean_largest_novel_percent": float(np.mean(largest_percent)),
                    "probability_largest_novel_ge_1pct": float(
                        np.mean(largest_percent >= 1.0)
                    ),
                }
            )
    RESULTS.mkdir(parents=True, exist_ok=True)
    with SUMMARY.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def _draw_distribution(ax: plt.Axes, data: dict[str, Data], *, metric: str) -> None:
    rng = np.random.default_rng(20261124 if metric == "total" else 20261125)
    group_centres = np.arange(4) * 4.2
    offsets = {"panmictic": -0.75, "large-lobules": 0.0, "small-lobules": 0.75}
    for history_index, history_id in enumerate(HISTORY_ORDER):
        color = COLORS[history_id]
        for architecture_id in ARCHITECTURE_ORDER:
            values = data[f"{history_id}--{architecture_id}"]
            counts = values.total_novel if metric == "total" else values.largest_novel
            percent = counts / SAMPLE_SIZE * 100
            x = group_centres[history_index] + offsets[architecture_id]
            jitter = rng.normal(0, 0.075, len(percent))
            ax.scatter(
                np.full(len(percent), x) + jitter,
                percent,
                s=10,
                marker=MARKERS[architecture_id],
                color=color,
                alpha=0.35,
                edgecolors="white",
                linewidths=0.25,
                zorder=2,
            )
            low, high = np.quantile(percent, (0.025, 0.975))
            median = float(np.median(percent))
            mean = float(np.mean(percent))
            ax.vlines(x, low, high, color=color, linewidth=1.4, zorder=3)
            ax.hlines(median, x - 0.27, x + 0.27, color=color, linewidth=2.4, zorder=4)
            ax.scatter(
                [x],
                [mean],
                s=42,
                marker=MARKERS[architecture_id],
                facecolors="white",
                edgecolors=color,
                linewidths=1.5,
                zorder=5,
            )

    ax.set_xticks(group_centres, [HISTORY_LABELS[item] for item in HISTORY_ORDER])
    ax.tick_params(axis="both", labelsize=7.0, width=0.8, length=3)
    ax.grid(axis="y", color="#E2E8F0", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)


def _significance(p_value: float) -> str:
    if p_value < 1.0e-4:
        return "****"
    if p_value < 1.0e-3:
        return "***"
    if p_value < 1.0e-2:
        return "**"
    if p_value < 0.05:
        return "*"
    return "ns"


def _load_factor_tests() -> list[dict[str, str]]:
    if not FACTOR_TESTS.exists():
        return []
    with FACTOR_TESTS.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _load_decomposition(outcome: str) -> tuple[dict[str, float], dict[str, float]]:
    if outcome == "variance":
        scale = "log_variance"
        component_path = VARIANCE_COMPONENTS
        influence_path = VARIANCE_INFLUENCE
    else:
        scale = "log_odds"
        component_path = JACKPOT_COMPONENTS
        influence_path = JACKPOT_INFLUENCE

    missing = [path for path in (component_path, influence_path) if not path.is_file()]
    if missing:
        names = ", ".join(str(path) for path in missing)
        raise FileNotFoundError(
            f"decomposition tables must be recomputed before plotting: {names}"
        )
    with component_path.open(newline="") as handle:
        components = {
            row["component"]: float(row["share_percent"])
            for row in csv.DictReader(handle)
            if row["scale"] == scale
        }
    with influence_path.open(newline="") as handle:
        influences = {
            row["factor"]: float(row["influence_percent"])
            for row in csv.DictReader(handle)
            if row["scale"] == scale
        }
    expected_components = {
        "architecture",
        "K",
        "tK",
        "architecture:K",
        "architecture:tK",
        "K:tK",
        "architecture:K:tK",
    }
    if set(components) != expected_components or set(influences) != {
        "architecture",
        "K",
        "tK",
    }:
        raise RuntimeError(f"incomplete {outcome} decomposition tables")
    return components, influences


def _bracket(
    ax: plt.Axes, x0: float, x1: float, y: float, text: str, *, height: float = 0.018
) -> None:
    transform = ax.get_xaxis_transform()
    ax.plot(
        [x0, x0, x1, x1],
        [y, y + height, y + height, y],
        color="#334155",
        linewidth=0.8,
        clip_on=False,
        transform=transform,
    )
    ax.text(
        (x0 + x1) / 2,
        y + height + 0.006,
        text,
        ha="center",
        va="bottom",
        fontsize=6.0,
        color="#263445",
        clip_on=False,
        transform=transform,
    )


def _factor_row(
    tests: list[dict[str, str]], outcome: str, factor: str, stratum: str
) -> dict[str, str]:
    return next(
        row
        for row in tests
        if row["outcome"] == outcome
        and row["factor"] == factor
        and row["stratum"] == stratum
    )


def _conditional_label(rows: list[dict[str, str]], prefix: str) -> str:
    symbols = ("○", "△", "□")
    parts: list[str] = []
    for symbol, row in zip(symbols, rows, strict=True):
        effect = float(row["effect"])
        arrow = "↑" if effect > 0 else "↓"
        parts.append(f"{symbol}{arrow}{_significance(float(row['p_holm']))}")
    return f"{prefix} " + " ".join(parts)


def _add_factor_annotations(
    ax: plt.Axes, tests: list[dict[str, str]], outcome: str
) -> None:
    if not tests:
        return
    centres = np.arange(4) * 4.2

    # Architecture: an omnibus three-level comparison within each history.
    for centre, k, growth in zip(
        centres,
        ("1e9", "1e9", "1e5", "1e5"),
        ("fast", "slow", "fast", "slow"),
        strict=True,
    ):
        row = _factor_row(tests, outcome, "architecture", f"K={k};growth={growth}")
        _bracket(
            ax,
            centre - 0.9,
            centre + 0.9,
            1.015,
            f"Arch.: {_significance(float(row['p_holm']))}",
        )

    # Growth duration: T relative to T/10, within each K and architecture.
    for x0, x1, k in ((centres[0], centres[1], "1e9"), (centres[2], centres[3], "1e5")):
        rows = [
            _factor_row(
                tests, outcome, "growth_rate", f"K={k};architecture={architecture}"
            )
            for architecture in ARCHITECTURE_ORDER
        ]
        _bracket(ax, x0, x1, 1.09, _conditional_label(rows, r"$t_K\uparrow$:"))

    # Final size: K=1e5 relative to K=1e9, within growth history and architecture.
    for x0, x1, growth, y in (
        (centres[0], centres[2], "fast", 1.18),
        (centres[1], centres[3], "slow", 1.27),
    ):
        rows = [
            _factor_row(
                tests,
                outcome,
                "end_size",
                f"growth={growth};architecture={architecture}",
            )
            for architecture in ARCHITECTURE_ORDER
        ]
        _bracket(ax, x0, x1, y, _conditional_label(rows, r"$K\downarrow$:"))

    ax.set_ylim(0, 100)
    ax.set_yticks(np.arange(0, 101, 20))


def _panel_a(ax: plt.Axes) -> None:
    t = np.arange(0, 10_001)
    for history_id, capacity, target in (
        ("k1e9-reach-tenth", 10**9, 1_000),
        ("k1e9-reach-end", 10**9, 10_000),
        ("k1e5-reach-tenth", 10**5, 1_000),
        ("k1e5-reach-end", 10**5, 10_000),
    ):
        growth = math.exp(math.log(capacity / 10) / target)
        abundance = np.minimum(
            capacity, 10 * np.exp(np.minimum(t, target) * math.log(growth))
        )
        ax.plot(
            t,
            abundance,
            color=COLORS[history_id],
            linewidth=2.2,
            label=HISTORY_LABELS[history_id].replace("\n", "; "),
        )
        ax.scatter(
            [target],
            [capacity],
            s=30,
            color=COLORS[history_id],
            edgecolor="white",
            linewidth=0.7,
            zorder=3,
        )
    ax.set_yscale("log")
    # Leave a small margin beyond T so endpoint markers at t = 10,000 remain
    # fully visible.
    ax.set_xlim(0, 10_250)
    ax.set_ylim(8, 2e9)
    ax.set_xlabel("Generation since infection, $t$", fontsize=8.0)
    ax.set_ylabel("Within-host population size, $N_t$", fontsize=8.0)
    ax.tick_params(axis="both", labelsize=7.0, width=0.8, length=3)
    ax.grid(color="#E2E8F0", linewidth=0.8)
    ax.legend(frameon=False, fontsize=6.3, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(
        "A  Demographic histories", loc="left", fontweight="bold", fontsize=9.0
    )


def _draw_venn_panel(ax: plt.Axes, *, outcome: str) -> None:
    grey = "#B6B6B6"
    edge = "#777777"
    components, influences = _load_decomposition(outcome)
    strongest = max(influences, key=influences.get)

    def label(component: str, text: str) -> tuple[str, bool]:
        return f"{text}\n{components[component]:.1f}%", component == strongest

    if outcome == "variance":
        circles = (
            Circle(
                (-1.05, 0.60),
                1.45,
                facecolor=grey,
                edgecolor=edge,
                alpha=0.38,
                linewidth=1.0,
            ),
            Circle(
                (1.05, 0.60),
                1.45,
                facecolor=grey,
                edgecolor=edge,
                alpha=0.38,
                linewidth=1.0,
            ),
            Circle(
                (0.00, -0.75),
                1.85,
                facecolor=grey,
                edgecolor=edge,
                alpha=0.38,
                linewidth=1.0,
            ),
        )
        labels = (
            (-1.56, 0.78, *label("architecture", "Architecture")),
            (1.56, 0.78, *label("K", "$K$")),
            (0.00, -1.72, *label("tK", "$t_K$")),
            (0.00, 1.43, *label("architecture:K", "Architecture × $K$")),
            (-0.86, -0.27, *label("architecture:tK", "Architecture × $t_K$")),
            (0.86, -0.27, *label("K:tK", "$K$ × $t_K$")),
            (0.00, 0.28, *label("architecture:K:tK", "Three-way")),
        )
        title = "Variance decomposition"
        subtitle = "Log-transformed replicate variance"
        limits = (-2.85, 2.85, -2.72, 2.35)
    else:
        circles = (
            Circle(
                (-1.05, 0.60),
                1.35,
                facecolor=grey,
                edgecolor=edge,
                alpha=0.38,
                linewidth=1.0,
            ),
            Circle(
                (1.05, 0.60),
                1.65,
                facecolor=grey,
                edgecolor=edge,
                alpha=0.38,
                linewidth=1.0,
            ),
            Circle(
                (0.00, -0.72),
                1.55,
                facecolor=grey,
                edgecolor=edge,
                alpha=0.38,
                linewidth=1.0,
            ),
        )
        labels = (
            (-1.50, 0.83, *label("architecture", "Architecture")),
            (1.62, 0.86, *label("K", "$K$")),
            (0.00, -1.58, *label("tK", "$t_K$")),
            (0.00, 1.38, *label("architecture:K", "Architecture × $K$")),
            (-0.82, -0.28, *label("architecture:tK", "Architecture × $t_K$")),
            (0.82, -0.28, *label("K:tK", "$K$ × $t_K$")),
            (0.00, 0.25, *label("architecture:K:tK", "Three-way")),
        )
        title = "Jackpot-tail decomposition"
        subtitle = r"Jackpot log-odds; $F_{max}\geq1\%$"
        limits = (-2.85, 2.85, -2.50, 2.48)

    total = (
        f"$t_K$ {influences['tK']:.1f}%  ·  "
        f"$K$ {influences['K']:.1f}%  ·  "
        f"architecture {influences['architecture']:.1f}%"
    )

    for circle in circles:
        ax.add_patch(circle)
    for x, y, label, bold in labels:
        ax.text(
            x,
            y,
            label,
            ha="center",
            va="center",
            fontsize=5.9,
            fontweight="bold" if bold else "normal",
            color="#172033",
            linespacing=1.15,
            path_effects=[
                patheffects.withStroke(linewidth=1.8, foreground="white", alpha=0.92)
            ],
        )
    x0, x1, y0, y1 = limits
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=8.5, fontweight="bold", pad=10)
    ax.text(
        0.5,
        0.985,
        subtitle,
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=6.2,
        color="#526070",
    )
    ax.text(
        0.5,
        -0.035,
        "Total influence:\n" + total,
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=5.8,
        linespacing=1.15,
        color="#526070",
    )


def make_figure(data: dict[str, Data], rows: list[dict[str, object]]) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    factor_tests = _load_factor_tests()
    # Final full-page size for Springer/BMC: 170 × 216 mm.
    fig = plt.figure(figsize=(6.69, 8.50), constrained_layout=False)
    grid = fig.add_gridspec(
        3,
        2,
        left=0.105,
        right=0.99,
        bottom=0.055,
        top=0.97,
        width_ratios=(1.55, 1.0),
        height_ratios=(0.68, 1.0, 1.0),
        wspace=0.055,
        hspace=0.82,
    )

    ax_a = fig.add_subplot(grid[0, 0])
    _panel_a(ax_a)

    ax_key = fig.add_subplot(grid[0, 1])
    ax_key.axis("off")
    ax_key.text(
        0.5,
        1.035,
        "Endpoint trophosome structure",
        transform=ax_key.transAxes,
        ha="center",
        va="top",
        fontsize=7.5,
        fontweight="bold",
        clip_on=False,
    )
    structure_rows = [
        [r"$10^9$", "○ Panmictic", "n/a", "n/a"],
        [r"$10^9$", "△ Larger", "122,070", "8,192"],
        [r"$10^9$", "□ Smaller", "7,630", "131,072"],
        [r"$10^5$", "○ Panmictic", "n/a", "n/a"],
        [r"$10^5$", "△ Larger", "195", "512"],
        [r"$10^5$", "□ Smaller", "12", "8,192"],
    ]
    structure_table = ax_key.table(
        cellText=structure_rows,
        colLabels=["$K$", "Architecture", "Symbionts/\nlobule", "No.\nlobules"],
        cellLoc="center",
        colLoc="center",
        colWidths=[0.16, 0.30, 0.30, 0.24],
        bbox=[0.0, 0.29, 1.0, 0.62],
    )
    structure_table.auto_set_font_size(False)
    structure_table.set_fontsize(6.0)
    for (row, _column), cell in structure_table.get_celld().items():
        cell.set_edgecolor("#CBD5E1")
        cell.set_linewidth(0.5)
        cell.set_facecolor("#F8FAFC" if row == 0 else "white")
        if row == 0:
            cell.set_text_props(weight="bold")
            cell.set_height(cell.get_height() * 1.25)
    ax_key.text(
        0.5,
        0.115,
        "Panmictic populations have no lobules.\n"
        "Arborescent endpoint values are identical for\n"
        r"$t_K=T/10$ and $T$."
        "\n"
        r"$t_K\uparrow$: later capacity; $K\downarrow$: smaller end size.",
        transform=ax_key.transAxes,
        ha="center",
        va="center",
        fontsize=5.9,
        color="#526070",
        linespacing=1.2,
    )

    ax = fig.add_subplot(grid[1, 0])
    _draw_distribution(ax, data, metric="total")
    ax.axhline(9.52, color="#64748B", linestyle=(0, (3, 2)), linewidth=1.0)
    ax.text(
        0.99,
        9.52,
        " neutral expectation = 9.52%",
        transform=ax.get_yaxis_transform(),
        ha="right",
        va="bottom",
        fontsize=8,
        color="#475569",
    )
    ax.set_ylabel("Total novel fraction, $F_{new}$ (%)", fontsize=8.0)
    ax.set_title(
        "B  Demography and architecture change replicate variance",
        loc="left",
        y=1.35,
        fontweight="bold",
        fontsize=9.0,
    )
    _add_factor_annotations(ax, factor_tests, "variance")
    venn_variance = fig.add_subplot(grid[1, 1])
    _draw_venn_panel(venn_variance, outcome="variance")

    ax = fig.add_subplot(grid[2, 0])
    _draw_distribution(ax, data, metric="largest")
    ax.axhline(1.0, color="#94A3B8", linestyle=(0, (2, 2)), linewidth=1.0)
    ax.set_ylabel("Largest novel-lineage fraction, $F_{max}$ (%)", fontsize=8.0)
    ax.set_title(
        "C  Demography and architecture reshape the jackpot tail",
        loc="left",
        y=1.35,
        fontweight="bold",
        fontsize=9.0,
    )
    _add_factor_annotations(ax, factor_tests, "jackpot")
    venn_jackpot = fig.add_subplot(grid[2, 1])
    _draw_venn_panel(venn_jackpot, outcome="jackpot")

    fig.savefig(PNG, dpi=600, facecolor="white")
    fig.savefig(SVG, facecolor="white")
    fig.savefig(PDF, facecolor="white")
    plt.close(fig)


def main() -> None:
    data = obtain_data()
    rows = summaries(data)
    make_figure(data, rows)
    print(PNG)
    print(SVG)
    print(PDF)
    print(SUMMARY)


if __name__ == "__main__":
    main()
