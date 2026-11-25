#!/usr/bin/env python3
"""Conditional tests of architecture, final size, and growth rate in Phase 0."""

from __future__ import annotations

import csv
import importlib.util
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import stats

REPOSITORY = Path(__file__).resolve().parents[1]
PLOT_SCRIPT = REPOSITORY / "scripts/plot_phase0_panmictic_arborescent_comparison.py"
OUTPUT = (
    REPOSITORY / "results/phase0-architecture-demography-comparison/factor-tests.csv"
)


def _load_plot_module():
    spec = importlib.util.spec_from_file_location("phase0_arch_plot", PLOT_SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _holm(p_values: list[float]) -> list[float]:
    order = np.argsort(p_values)
    adjusted = np.empty(len(p_values), dtype=float)
    running = 0.0
    m = len(p_values)
    for rank, index in enumerate(order):
        value = min(1.0, (m - rank) * p_values[index])
        running = max(running, value)
        adjusted[index] = running
    return adjusted.tolist()


def _history(k: str, growth: str) -> str:
    return f"k{k}-reach-{'tenth' if growth == 'fast' else 'end'}"


def _percent(module, data, history: str, architecture: str, metric: str) -> np.ndarray:
    cell = data[f"{history}--{architecture}"]
    counts = cell.total_novel if metric == "variance" else cell.largest_novel
    return counts / module.SAMPLE_SIZE * 100.0


@dataclass
class Test:
    outcome: str
    factor: str
    stratum: str
    comparison: str
    test: str
    statistic: float
    p_raw: float
    estimate_a: float
    estimate_b: float
    effect: float
    p_holm: float = float("nan")


def build_tests(module, data) -> list[Test]:
    tests: list[Test] = []
    architectures = tuple(module.ARCHITECTURE_ORDER)

    for outcome in ("variance", "jackpot"):
        # Architecture: one three-level omnibus test within each demographic history.
        family: list[Test] = []
        for k in ("1e9", "1e5"):
            for growth in ("fast", "slow"):
                history = _history(k, growth)
                groups = [
                    _percent(module, data, history, a, outcome) for a in architectures
                ]
                if outcome == "variance":
                    result = stats.levene(*groups, center="median")
                    estimates = [float(np.var(g, ddof=1)) for g in groups]
                    effect = max(estimates) / min(estimates)
                    test_name = "Brown-Forsythe omnibus"
                else:
                    table = np.asarray(
                        [[np.sum(g >= 1.0), np.sum(g < 1.0)] for g in groups]
                    )
                    result = stats.chi2_contingency(table, correction=False)
                    estimates = [float(np.mean(g >= 1.0)) for g in groups]
                    effect = max(estimates) - min(estimates)
                    test_name = "Pearson chi-square omnibus"
                family.append(
                    Test(
                        outcome,
                        "architecture",
                        f"K={k};growth={growth}",
                        "panmictic vs large vs small",
                        test_name,
                        float(result.statistic),
                        float(result.pvalue),
                        min(estimates),
                        max(estimates),
                        float(effect),
                    )
                )
        adjusted = _holm([t.p_raw for t in family])
        for test, p_adj in zip(family, adjusted, strict=True):
            test.p_holm = p_adj
        tests.extend(family)

        # Final size: compare K=1e5 with K=1e9 within architecture and growth rate.
        family = []
        for growth in ("fast", "slow"):
            for architecture in architectures:
                high = _percent(
                    module, data, _history("1e9", growth), architecture, outcome
                )
                low = _percent(
                    module, data, _history("1e5", growth), architecture, outcome
                )
                if outcome == "variance":
                    result = stats.levene(high, low, center="median")
                    a, b = float(np.var(high, ddof=1)), float(np.var(low, ddof=1))
                    effect = b / a
                    test_name = "Brown-Forsythe"
                else:
                    table = [
                        [int(np.sum(high >= 1.0)), int(np.sum(high < 1.0))],
                        [int(np.sum(low >= 1.0)), int(np.sum(low < 1.0))],
                    ]
                    result = stats.fisher_exact(table, alternative="two-sided")
                    a, b = float(np.mean(high >= 1.0)), float(np.mean(low >= 1.0))
                    effect = b - a
                    test_name = "Fisher exact"
                family.append(
                    Test(
                        outcome,
                        "end_size",
                        f"growth={growth};architecture={architecture}",
                        "K=1e9 vs K=1e5",
                        test_name,
                        float(result.statistic),
                        float(result.pvalue),
                        a,
                        b,
                        float(effect),
                    )
                )
        adjusted = _holm([t.p_raw for t in family])
        for test, p_adj in zip(family, adjusted, strict=True):
            test.p_holm = p_adj
        tests.extend(family)

        # Growth: compare reaching K at T with reaching it at T/10, within each
        # K and architecture.
        family = []
        for k in ("1e9", "1e5"):
            for architecture in architectures:
                fast = _percent(
                    module, data, _history(k, "fast"), architecture, outcome
                )
                slow = _percent(
                    module, data, _history(k, "slow"), architecture, outcome
                )
                if outcome == "variance":
                    result = stats.levene(fast, slow, center="median")
                    a, b = float(np.var(fast, ddof=1)), float(np.var(slow, ddof=1))
                    effect = b / a
                    test_name = "Brown-Forsythe"
                else:
                    table = [
                        [int(np.sum(fast >= 1.0)), int(np.sum(fast < 1.0))],
                        [int(np.sum(slow >= 1.0)), int(np.sum(slow < 1.0))],
                    ]
                    result = stats.fisher_exact(table, alternative="two-sided")
                    a, b = float(np.mean(fast >= 1.0)), float(np.mean(slow >= 1.0))
                    effect = b - a
                    test_name = "Fisher exact"
                family.append(
                    Test(
                        outcome,
                        "growth_rate",
                        f"K={k};architecture={architecture}",
                        "reach T/10 vs reach T",
                        test_name,
                        float(result.statistic),
                        float(result.pvalue),
                        a,
                        b,
                        float(effect),
                    )
                )
        adjusted = _holm([t.p_raw for t in family])
        for test, p_adj in zip(family, adjusted, strict=True):
            test.p_holm = p_adj
        tests.extend(family)

    return tests


def write_tests(module, data, output: Path = OUTPUT) -> list[Test]:
    """Recompute and save all conditional tests used to annotate the figure."""
    tests = build_tests(module, data)
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = list(Test.__dataclass_fields__)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(
            [{field: getattr(test, field) for field in fields} for test in tests]
        )
    return tests


def main() -> None:
    module = _load_plot_module()
    data = module.obtain_data()
    tests = write_tests(module, data)
    for test in tests:
        print(
            f"{test.outcome:8s} {test.factor:12s} {test.stratum:46s} "
            f"effect={test.effect:9.4g} p={test.p_holm:.4g}"
        )
    print(OUTPUT)


if __name__ == "__main__":
    main()
