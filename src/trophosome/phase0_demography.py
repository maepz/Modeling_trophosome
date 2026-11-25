"""Shared demographic definitions for neutral Phase 0 ancestry simulations."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Literal

from trophosome.config import HostConfig
from trophosome.count_model import population_size_schedule

GrowthSchedule = Literal["global_exponential", "legacy_rounded"]


@dataclass(frozen=True)
class Phase0SimulationCondition:
    """One demographic history and mutation-probability combination."""

    condition_id: str
    history_id: str
    label: str
    comparison_groups: str
    infection_bottleneck: int
    growth_factor: float
    carrying_capacity: int
    growth_generations: int
    steady_generations: int
    total_generations: int
    cumulative_drift_exposure: float
    mutation_source: str
    mutation_ratio: float
    mutation_probability: float
    mutation_midpoint: float
    growth_schedule: GrowthSchedule = "legacy_rounded"


def mutation_midpoint(total_generations: int) -> float:
    """Return the per-generation mutation probability giving 50% by ``T``."""
    return -math.expm1(-math.log(2.0) / total_generations)


def globally_rounded_exponential_growth(
    infection_bottleneck: int,
    carrying_capacity: int,
    growth_generations: int,
) -> tuple[int, ...]:
    """Round one global exponential curve to integer population targets."""
    if infection_bottleneck < 1:
        raise ValueError("infection bottleneck must be positive")
    if carrying_capacity < infection_bottleneck:
        raise ValueError("carrying capacity must be at least the bottleneck")
    if growth_generations < 0:
        raise ValueError("growth_generations must be non-negative")
    if infection_bottleneck == carrying_capacity:
        if growth_generations != 0:
            raise ValueError("growth duration must be zero when B equals K")
        return ()
    if growth_generations < 1:
        raise ValueError("growth requires at least one generation when B is below K")

    log_bottleneck = math.log(infection_bottleneck)
    log_range = math.log(carrying_capacity / infection_bottleneck)
    targets: list[int] = []
    previous = infection_bottleneck
    for generation in range(1, growth_generations + 1):
        if generation == growth_generations:
            target = carrying_capacity
        else:
            expected = math.exp(
                log_bottleneck + log_range * generation / growth_generations
            )
            target = min(math.floor(expected + 0.5), carrying_capacity - 1)
        target = max(previous, target)
        targets.append(target)
        previous = target
    return tuple(targets)


def condition_schedule(condition: Phase0SimulationCondition) -> tuple[int, ...]:
    """Return the complete forward population-size schedule for a condition."""
    if condition.growth_schedule == "legacy_rounded":
        host = HostConfig(
            population_size=1,
            infection_bottleneck=condition.infection_bottleneck,
            carrying_capacity=condition.carrying_capacity,
            growth_factor=condition.growth_factor,
            steady_generations=condition.steady_generations,
            host_generations=1,
            escape_fraction=0.0,
        )
        targets = population_size_schedule(host)
    elif condition.growth_schedule == "global_exponential":
        targets = (
            globally_rounded_exponential_growth(
                condition.infection_bottleneck,
                condition.carrying_capacity,
                condition.growth_generations,
            )
            + (condition.carrying_capacity,) * condition.steady_generations
        )
    else:
        raise RuntimeError(f"unknown growth schedule: {condition.growth_schedule}")
    if len(targets) != condition.total_generations:
        raise RuntimeError(
            f"{condition.condition_id} schedule has {len(targets)} generations; "
            f"expected {condition.total_generations}"
        )
    return targets
