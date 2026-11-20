#!/usr/bin/env python3
"""Draw the sampled-subtree recurrent-selection algorithm."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np

os.environ.setdefault("MPLCONFIGDIR", "/tmp/trophosome-mpl")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Rectangle

NAVY = "#172033"
MUTED = "#65738A"
GRID = "#DCE3EC"
PALE = "#EDF1F6"
BLUE = "#2F6EB5"
LIGHT_BLUE = "#88B6EE"
YELLOW = "#E59A12"
LIGHT_YELLOW = "#F6C762"
MAGENTA = "#C13D64"
FOUNDER = "#4B647F"
WHITE = "#FFFFFF"

OUTPUT = Path("docs/figures/phase0-multilobule-selection")


def _setup_axis(axis: plt.Axes, letter: str, title: str) -> None:
    axis.set_xlim(0, 1)
    axis.set_ylim(0, 1)
    axis.axis("off")
    axis.text(0.0, 1.01, letter, color=NAVY, fontsize=14, fontweight="bold")
    axis.text(0.055, 1.01, title, color=NAVY, fontsize=13, fontweight="bold")


def _arrow(
    axis: plt.Axes,
    start: tuple[float, float],
    end: tuple[float, float],
    *,
    color: str = MUTED,
    width: float = 1.5,
) -> None:
    axis.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=11,
            linewidth=width,
            color=color,
        )
    )


def _tree_panel(axis: plt.Axes) -> None:
    _setup_axis(axis, "A", "Choose endpoint lobules and retain their connecting tree")
    depth = 4
    selected = {1, 4, 6, 11, 13, 15}
    positions: dict[tuple[int, int], tuple[float, float]] = {}
    for level in range(depth + 1):
        count = 2**level
        x = 0.08 + level * 0.19
        for index in range(count):
            y = 0.10 + 0.78 * (index + 0.5) / count
            positions[(level, index)] = (x, y)

    def retained(level: int, index: int) -> bool:
        span = 2 ** (depth - level)
        return any(index * span <= leaf < (index + 1) * span for leaf in selected)

    for level in range(depth):
        for index in range(2**level):
            parent = positions[(level, index)]
            for child in (2 * index, 2 * index + 1):
                child_position = positions[(level + 1, child)]
                keep = retained(level + 1, child)
                axis.plot(
                    [parent[0], child_position[0]],
                    [parent[1], child_position[1]],
                    color=BLUE if keep else GRID,
                    linewidth=2.8 if keep else 0.8,
                    zorder=1,
                )
    for (level, index), (x, y) in positions.items():
        keep = retained(level, index)
        is_leaf = level == depth
        selected_leaf = is_leaf and index in selected
        axis.add_patch(
            Circle(
                (x, y),
                0.012 if not is_leaf else 0.016,
                facecolor=(MAGENTA if selected_leaf else WHITE),
                edgecolor=(BLUE if keep else GRID),
                linewidth=1.5 if keep else 0.8,
                zorder=2,
            )
        )
    axis.text(
        0.06,
        0.005,
        "Full trophosome shown faintly  •  sampled terminals in pink  •  "
        "retained subtree in blue",
        fontsize=9,
        color=MUTED,
    )
    axis.text(
        0.67,
        0.86,
        "Illustration: 6 terminals\nExperiment default: q = 32",
        fontsize=9,
        color=NAVY,
        ha="center",
        va="center",
        bbox={"boxstyle": "round,pad=.45", "fc": PALE, "ec": GRID},
    )


def _cell_dots(
    axis: plt.Axes,
    center: tuple[float, float],
    colors: list[str],
    radius: float,
    dot: float,
) -> None:
    axis.add_patch(Circle(center, radius, facecolor=PALE, edgecolor=NAVY, lw=1.4))
    offsets = [(-0.045, 0.045), (0.045, 0.045), (-0.045, -0.045), (0.045, -0.045)]
    for offset, color in zip(offsets, colors, strict=True):
        axis.add_patch(
            Circle(
                (center[0] + offset[0], center[1] + offset[1]),
                dot,
                facecolor=color,
                edgecolor=WHITE,
                lw=0.7,
            )
        )


def _partition_panel(axis: plt.Axes) -> None:
    _setup_axis(
        axis,
        "B",
        "At every retained branch, partition the whole parent exactly",
    )
    parent_colors = [FOUNDER, FOUNDER, MAGENTA, FOUNDER]
    _cell_dots(axis, (0.18, 0.56), parent_colors, 0.11, 0.027)
    axis.text(
        0.18,
        0.35,
        "parent at local capacity",
        ha="center",
        fontsize=9,
        color=NAVY,
    )
    _arrow(axis, (0.29, 0.59), (0.46, 0.70), color=BLUE, width=2)
    _arrow(axis, (0.29, 0.53), (0.46, 0.40), color=YELLOW, width=2)
    _cell_dots(axis, (0.59, 0.72), [FOUNDER, MAGENTA, FOUNDER, FOUNDER], 0.095, 0.023)
    _cell_dots(axis, (0.59, 0.37), [FOUNDER, FOUNDER, FOUNDER, FOUNDER], 0.095, 0.023)
    axis.text(
        0.76,
        0.72,
        "daughter 1\nKlobule / 2 cells",
        va="center",
        fontsize=9,
        color=NAVY,
    )
    axis.text(
        0.76,
        0.37,
        "daughter 2\nKlobule / 2 cells",
        va="center",
        fontsize=9,
        color=NAVY,
    )
    axis.text(
        0.50,
        0.08,
        "No cells are copied or discarded: daughter counts add back to the parent.\n"
        "If only one daughter leads to a sampled terminal, the other can be "
        "forgotten safely.",
        ha="center",
        fontsize=9,
        color=MUTED,
    )


def _evolution_panel(axis: plt.Axes) -> None:
    _setup_axis(axis, "C", "Evolve retained daughters independently")
    x_values = [0.10, 0.34, 0.58, 0.82]
    labels = ["birth", "growth", "mature", "host death"]
    sizes = [0.045, 0.060, 0.078, 0.078]
    for index in range(len(x_values) - 1):
        _arrow(axis, (x_values[index] + 0.07, 0.58), (x_values[index + 1] - 0.07, 0.58))
    for x, label, size in zip(x_values, labels, sizes, strict=True):
        axis.add_patch(Circle((x, 0.58), size, facecolor=PALE, edgecolor=NAVY, lw=1.3))
        axis.text(x, 0.42, label, ha="center", fontsize=9, color=NAVY)
    axis.scatter(
        [0.32, 0.54, 0.76],
        [0.63, 0.52, 0.62],
        s=[35, 24, 45],
        c=MAGENTA,
        zorder=4,
    )
    axis.text(0.53, 0.76, "new mutations", ha="center", color=MAGENTA, fontsize=9)
    axis.text(
        0.08,
        0.20,
        "Neutral arm",
        color=BLUE,
        fontweight="bold",
        fontsize=10,
    )
    axis.text(
        0.28,
        0.20,
        "parent sampling ∝ abundance",
        color=NAVY,
        fontsize=9,
    )
    axis.text(
        0.08,
        0.10,
        "Selection arm",
        color=YELLOW,
        fontweight="bold",
        fontsize=10,
    )
    axis.text(
        0.28,
        0.10,
        "parent sampling ∝ abundance × within-host fitness",
        color=NAVY,
        fontsize=9,
    )
    axis.text(
        0.88,
        0.26,
        "No migration\nafter a split",
        ha="center",
        va="center",
        fontsize=9,
        color=MUTED,
        bbox={"boxstyle": "round,pad=.35", "fc": PALE, "ec": GRID},
    )


def _matrix_panel(axis: plt.Axes) -> None:
    _setup_axis(
        axis,
        "D",
        "Record terminal communities and compare population structure",
    )
    matrix = np.asarray(
        [
            [8, 2, 0, 0, 0],
            [6, 0, 4, 0, 0],
            [1, 0, 0, 8, 1],
            [0, 0, 0, 3, 7],
            [7, 1, 0, 2, 0],
            [2, 0, 5, 0, 3],
        ],
        dtype=float,
    )
    colors = np.zeros((*matrix.shape, 4))
    base = matplotlib.colors.to_rgba(BLUE)
    for row in range(matrix.shape[0]):
        for column in range(matrix.shape[1]):
            alpha = 0.08 + 0.85 * matrix[row, column] / matrix.max()
            colors[row, column] = (*base[:3], alpha)
    left, bottom = 0.07, 0.22
    width, height = 0.42, 0.62
    cell_w = width / matrix.shape[1]
    cell_h = height / matrix.shape[0]
    for row in range(matrix.shape[0]):
        for column in range(matrix.shape[1]):
            axis.add_patch(
                Rectangle(
                    (
                        left + column * cell_w,
                        bottom + (matrix.shape[0] - row - 1) * cell_h,
                    ),
                    cell_w,
                    cell_h,
                    facecolor=colors[row, column],
                    edgecolor=WHITE,
                    lw=1,
                )
            )
            if matrix[row, column]:
                axis.text(
                    left + (column + 0.5) * cell_w,
                    bottom + (matrix.shape[0] - row - 0.5) * cell_h,
                    str(int(matrix[row, column])),
                    ha="center",
                    va="center",
                    fontsize=8,
                    color=NAVY,
                )
    axis.text(
        left + width / 2,
        0.13,
        "strain identity",
        ha="center",
        fontsize=9,
        color=NAVY,
    )
    axis.text(
        0.015,
        bottom + height / 2,
        "terminal lobule",
        rotation=90,
        va="center",
        fontsize=9,
        color=NAVY,
    )
    _arrow(axis, (0.52, 0.54), (0.60, 0.54), color=NAVY)
    metrics = (
        ("Within lobules", "alpha diversity"),
        ("Pooled host", "gamma diversity"),
        ("Among lobules", "beta diversity + FST"),
        ("Pairs", "TV distance vs shared depth"),
        ("Each strain", "occupancy across lobules"),
    )
    for index, (heading, detail) in enumerate(metrics):
        y = 0.83 - index * 0.145
        axis.add_patch(
            FancyBboxPatch(
                (0.62, y - 0.075),
                0.33,
                0.105,
                boxstyle="round,pad=.015",
                fc=PALE if index % 2 == 0 else "#FFF5DE",
                ec=GRID,
            )
        )
        axis.text(0.65, y, heading, fontsize=8.7, fontweight="bold", color=NAVY)
        axis.text(0.65, y - 0.038, detail, fontsize=8.2, color=MUTED)


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    figure, axes = plt.subplots(2, 2, figsize=(16, 10))
    _tree_panel(axes[0, 0])
    _partition_panel(axes[0, 1])
    _evolution_panel(axes[1, 0])
    _matrix_panel(axes[1, 1])
    figure.suptitle(
        "Exact multi-lobule simulation: sample the connecting subtree, "
        "not the entire trophosome",
        x=0.055,
        ha="left",
        y=0.985,
        fontsize=20,
        fontweight="bold",
        color=NAVY,
    )
    figure.text(
        0.055,
        0.945,
        "One host is simulated once up to each shared branch; only after a split "
        "do retained daughters evolve separately.",
        fontsize=11.5,
        color=MUTED,
    )
    figure.text(
        0.055,
        0.018,
        "Default experiment: 32 sampled terminal lobules × 64 hosts per condition. "
        "The same sampled topology is used for the neutral and selection arms.",
        fontsize=9.5,
        color=MUTED,
    )
    figure.subplots_adjust(
        left=0.055,
        right=0.98,
        top=0.89,
        bottom=0.07,
        wspace=0.12,
        hspace=0.25,
    )
    png = OUTPUT / "phase0-multilobule-sampled-subtree-algorithm.png"
    svg = OUTPUT / "phase0-multilobule-sampled-subtree-algorithm.svg"
    figure.savefig(png, dpi=240, bbox_inches="tight", facecolor=WHITE)
    figure.savefig(svg, bbox_inches="tight", facecolor=WHITE)
    plt.close(figure)
    print(png)
    print(svg)


if __name__ == "__main__":
    main()
