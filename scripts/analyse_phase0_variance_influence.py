#!/usr/bin/env python3
"""Partition Phase 0 variance among architecture, K, and growth duration."""

from __future__ import annotations

import csv
import importlib.util
import sys
from pathlib import Path

import numpy as np

REPOSITORY = Path(__file__).resolve().parents[1]
PLOT_SCRIPT = REPOSITORY / "scripts/plot_phase0_panmictic_arborescent_comparison.py"
OUTPUT = (
    REPOSITORY
    / "results/phase0-architecture-demography-comparison/variance-factor-influence.csv"
)
COMPONENTS = (
    REPOSITORY
    / "results/phase0-architecture-demography-comparison/variance-anova-components.csv"
)
BOOTSTRAPS = 30_000
SEED = 20261125


def _load_plot_module():
    spec = importlib.util.spec_from_file_location(
        "phase0_arch_plot_influence", PLOT_SCRIPT
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _decompose(values: np.ndarray) -> dict[str, np.ndarray]:
    """Orthogonal decomposition of a balanced A(3) x K(2) x T(2) array."""
    grand = values.mean(axis=(-3, -2, -1), keepdims=True)
    a = values.mean(axis=(-2, -1), keepdims=True) - grand
    k = values.mean(axis=(-3, -1), keepdims=True) - grand
    t = values.mean(axis=(-3, -2), keepdims=True) - grand
    ak = values.mean(axis=-1, keepdims=True) - grand - a - k
    at = values.mean(axis=-2, keepdims=True) - grand - a - t
    kt = values.mean(axis=-3, keepdims=True) - grand - k - t
    akt = values - grand - a - k - t - ak - at - kt
    return {
        "architecture": 4.0 * np.sum(a * a, axis=(-3, -2, -1)),
        "K": 6.0 * np.sum(k * k, axis=(-3, -2, -1)),
        "tK": 6.0 * np.sum(t * t, axis=(-3, -2, -1)),
        "architecture:K": 2.0 * np.sum(ak * ak, axis=(-3, -2, -1)),
        "architecture:tK": 2.0 * np.sum(at * at, axis=(-3, -2, -1)),
        "K:tK": 3.0 * np.sum(kt * kt, axis=(-3, -2, -1)),
        "architecture:K:tK": np.sum(akt * akt, axis=(-3, -2, -1)),
    }


def _shapley(components: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    architecture = (
        components["architecture"]
        + components["architecture:K"] / 2
        + components["architecture:tK"] / 2
        + components["architecture:K:tK"] / 3
    )
    capacity = (
        components["K"]
        + components["architecture:K"] / 2
        + components["K:tK"] / 2
        + components["architecture:K:tK"] / 3
    )
    growth = (
        components["tK"]
        + components["architecture:tK"] / 2
        + components["K:tK"] / 2
        + components["architecture:K:tK"] / 3
    )
    total = architecture + capacity + growth
    return {
        "architecture": architecture / total * 100,
        "K": capacity / total * 100,
        "tK": growth / total * 100,
    }


def _variance_cube(module, data) -> tuple[np.ndarray, list[list[list[np.ndarray]]]]:
    histories = {
        (0, 0): "k1e9-reach-tenth",
        (0, 1): "k1e9-reach-end",
        (1, 0): "k1e5-reach-tenth",
        (1, 1): "k1e5-reach-end",
    }
    arrays: list[list[list[np.ndarray]]] = [[[] for _ in range(2)] for _ in range(3)]
    variances = np.empty((3, 2, 2), dtype=float)
    for ai, architecture in enumerate(module.ARCHITECTURE_ORDER):
        for ki in range(2):
            for ti in range(2):
                counts = data[f"{histories[(ki, ti)]}--{architecture}"].total_novel
                values = counts / module.SAMPLE_SIZE * 100.0
                arrays[ai][ki].append(values)
                variances[ai, ki, ti] = np.var(values, ddof=1)
    return variances, arrays


def _bootstrap_variances(
    arrays: list[list[list[np.ndarray]]], *, bootstraps: int = BOOTSTRAPS
) -> np.ndarray:
    rng = np.random.default_rng(SEED)
    result = np.empty((bootstraps, 3, 2, 2), dtype=float)
    batch_size = 1_000
    for ai in range(3):
        for ki in range(2):
            for ti in range(2):
                values = arrays[ai][ki][ti]
                for start in range(0, bootstraps, batch_size):
                    stop = min(bootstraps, start + batch_size)
                    indices = rng.integers(
                        0, len(values), size=(stop - start, len(values))
                    )
                    result[start:stop, ai, ki, ti] = np.var(
                        values[indices], axis=1, ddof=1
                    )
    return result


def _interval(values: np.ndarray) -> tuple[float, float]:
    low, high = np.quantile(values, (0.025, 0.975))
    return float(low), float(high)


def analyse(module, data, *, bootstraps: int = BOOTSTRAPS):
    """Return influence and component rows for the supplied endpoint data."""
    observed_variances, arrays = _variance_cube(module, data)
    bootstrap_variances = _bootstrap_variances(arrays, bootstraps=bootstraps)

    analyses = {
        "log_variance": (np.log(observed_variances), np.log(bootstrap_variances)),
        "raw_variance_sensitivity": (observed_variances, bootstrap_variances),
    }

    influence_rows: list[dict[str, object]] = []
    component_rows: list[dict[str, object]] = []
    for scale, (observed, bootstrapped) in analyses.items():
        observed_components = _decompose(observed)
        bootstrap_components = _decompose(bootstrapped)
        observed_influence = _shapley(observed_components)
        bootstrap_influence = _shapley(bootstrap_components)

        for factor in ("architecture", "K", "tK"):
            low, high = _interval(bootstrap_influence[factor])
            influence_rows.append(
                {
                    "scale": scale,
                    "factor": factor,
                    "influence_percent": float(observed_influence[factor]),
                    "bootstrap_95_low": low,
                    "bootstrap_95_high": high,
                    "bootstraps": bootstraps,
                }
            )

        total_ss = sum(observed_components.values())
        for component, ss in observed_components.items():
            bootstrap_share = (
                bootstrap_components[component]
                / np.sum(np.stack(list(bootstrap_components.values()), axis=0), axis=0)
                * 100
            )
            low, high = _interval(bootstrap_share)
            component_rows.append(
                {
                    "scale": scale,
                    "component": component,
                    "sum_squares": float(ss),
                    "share_percent": float(ss / total_ss * 100),
                    "bootstrap_95_low": low,
                    "bootstrap_95_high": high,
                }
            )

    return influence_rows, component_rows


def write_analysis(
    module,
    data,
    *,
    output: Path = OUTPUT,
    components: Path = COMPONENTS,
    bootstraps: int = BOOTSTRAPS,
):
    """Recompute and save the log-variance decomposition and sensitivity check."""
    influence_rows, component_rows = analyse(module, data, bootstraps=bootstraps)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(influence_rows[0]))
        writer.writeheader()
        writer.writerows(influence_rows)
    with components.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(component_rows[0]))
        writer.writeheader()
        writer.writerows(component_rows)
    return influence_rows, component_rows


def main() -> None:
    module = _load_plot_module()
    data = module.obtain_data()
    influence_rows, _component_rows = write_analysis(module, data)

    for row in influence_rows:
        print(
            f"{row['scale']:24s} {row['factor']:12s} "
            f"{row['influence_percent']:6.2f}% "
            f"({row['bootstrap_95_low']:.2f}–{row['bootstrap_95_high']:.2f})"
        )
    print(OUTPUT)
    print(COMPONENTS)


if __name__ == "__main__":
    main()
