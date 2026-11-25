#!/usr/bin/env python3
"""Partition Phase 0 jackpot occurrence among architecture, K, and growth duration."""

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
    / "results/phase0-architecture-demography-comparison/jackpot-factor-influence.csv"
)
COMPONENTS = (
    REPOSITORY
    / "results/phase0-architecture-demography-comparison/jackpot-anova-components.csv"
)
BOOTSTRAPS = 30_000
SEED = 20261126


def _load_plot_module():
    spec = importlib.util.spec_from_file_location(
        "phase0_arch_plot_jackpot", PLOT_SCRIPT
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _decompose(values: np.ndarray) -> dict[str, np.ndarray]:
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


def _jackpot_cube(module, data) -> tuple[np.ndarray, list[list[list[np.ndarray]]]]:
    histories = {
        (0, 0): "k1e9-reach-tenth",
        (0, 1): "k1e9-reach-end",
        (1, 0): "k1e5-reach-tenth",
        (1, 1): "k1e5-reach-end",
    }
    arrays: list[list[list[np.ndarray]]] = [[[] for _ in range(2)] for _ in range(3)]
    probabilities = np.empty((3, 2, 2), dtype=float)
    for ai, architecture in enumerate(module.ARCHITECTURE_ORDER):
        for ki in range(2):
            for ti in range(2):
                counts = data[f"{histories[(ki, ti)]}--{architecture}"].largest_novel
                jackpots = (counts / module.SAMPLE_SIZE * 100.0 >= 1.0).astype(float)
                arrays[ai][ki].append(jackpots)
                probabilities[ai, ki, ti] = jackpots.mean()
    return probabilities, arrays


def _bootstrap_probabilities(
    arrays: list[list[list[np.ndarray]]], *, bootstraps: int = BOOTSTRAPS
) -> np.ndarray:
    rng = np.random.default_rng(SEED)
    result = np.empty((bootstraps, 3, 2, 2), dtype=float)
    for ai in range(3):
        for ki in range(2):
            for ti in range(2):
                values = arrays[ai][ki][ti]
                successes = rng.binomial(len(values), values.mean(), size=bootstraps)
                result[:, ai, ki, ti] = successes / len(values)
    return result


def _empirical_logit(probability: np.ndarray, n: int) -> np.ndarray:
    successes = probability * n
    corrected = (successes + 0.5) / (n + 1.0)
    return np.log(corrected / (1.0 - corrected))


def _interval(values: np.ndarray) -> tuple[float, float]:
    low, high = np.quantile(values, (0.025, 0.975))
    return float(low), float(high)


def analyse(module, data, *, bootstraps: int = BOOTSTRAPS):
    """Return influence and component rows for the supplied endpoint data."""
    observed_probability, arrays = _jackpot_cube(module, data)
    bootstrap_probability = _bootstrap_probabilities(arrays, bootstraps=bootstraps)
    n = module.REPETITIONS

    analyses = {
        "log_odds": (
            _empirical_logit(observed_probability, n),
            _empirical_logit(bootstrap_probability, n),
        ),
        "raw_probability_sensitivity": (observed_probability, bootstrap_probability),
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
                    "jackpot_definition": "Fmax >= 1%",
                }
            )

        total_ss = sum(observed_components.values())
        bootstrap_total = np.sum(
            np.stack(list(bootstrap_components.values()), axis=0), axis=0
        )
        for component, ss in observed_components.items():
            bootstrap_share = bootstrap_components[component] / bootstrap_total * 100
            low, high = _interval(bootstrap_share)
            component_rows.append(
                {
                    "scale": scale,
                    "component": component,
                    "sum_squares": float(ss),
                    "share_percent": float(ss / total_ss * 100),
                    "bootstrap_95_low": low,
                    "bootstrap_95_high": high,
                    "jackpot_definition": "Fmax >= 1%",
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
    """Recompute and save the jackpot log-odds decomposition."""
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
            f"{row['scale']:28s} {row['factor']:12s} "
            f"{row['influence_percent']:6.2f}% "
            f"({row['bootstrap_95_low']:.2f}–{row['bootstrap_95_high']:.2f})"
        )
    print(OUTPUT)
    print(COMPONENTS)


if __name__ == "__main__":
    main()
