"""Msprime alternative and validation helpers for the neutral Phase 0 model.

The existing Phase 0 network simulator is a haploid, discrete-generation
Wright--Fisher ancestry model.  Msprime's DTWF implementation is diploid, so
we represent ``N`` bacterial gene copies as ``N / 2`` diploid individuals and
sample one haploid genome per endpoint bacterium. The primary validation uses
the same globally rounded exponential population-size schedule in both
simulators, so it isolates ancestry-model differences rather than demographic
curve differences.
"""

from __future__ import annotations

import hashlib
import math
from collections.abc import Callable
from dataclasses import asdict, dataclass
from typing import Literal

import msprime
import numpy as np
import tskit
from numpy.typing import NDArray

from trophosome.phase0_demography import (
    Phase0SimulationCondition,
    condition_schedule,
    globally_rounded_exponential_growth,
    mutation_midpoint,
)

MSPRIME_VALIDATION_SCHEMA_VERSION = "2.0.0"
MSPRIME_VALIDATION_MASTER_SEED = 20261021
DEFAULT_HYBRID_DTWF_GENERATIONS = 1
PHASE0_TREE_SCHEMA_VERSION = "1.0.0"

AncestryMode = Literal["dtwf", "hybrid"]
DemographyMode = Literal["matched_discrete", "smooth_exponential"]
IntArray = NDArray[np.int64]
FloatArray = NDArray[np.float64]
TreeSequenceCallback = Callable[[int, tskit.TreeSequence], None]


@dataclass(frozen=True)
class EndpointDistributions:
    """Endpoint strain summaries for one condition and simulation method."""

    total_novel: IntArray
    largest_novel: IntArray
    richness: IntArray
    novel_lineage_sizes: IntArray
    original_lineage_sizes: IntArray
    root_count: IntArray

    @property
    def repetitions(self) -> int:
        return len(self.total_novel)

    @property
    def sample_size(self) -> int:
        return int(self.novel_lineage_sizes.shape[1])


def build_msprime_validation_conditions() -> tuple[Phase0SimulationCondition, ...]:
    """Return the four demographic histories used in the Phase 0 figure."""

    total_generations = 10_000
    mutation_probability = 1.0e-5
    midpoint = mutation_midpoint(total_generations)
    designs = (
        ("k1e9-reach-tenth", r"K=10^9; reaches K at T/10", 10**9, 1_000),
        ("k1e9-reach-end", r"K=10^9; reaches K at T", 10**9, 10_000),
        ("k1e5-reach-tenth", r"K=10^5; reaches K at T/10", 10**5, 1_000),
        ("k1e5-reach-end", r"K=10^5; reaches K at T", 10**5, 10_000),
    )
    conditions: list[Phase0SimulationCondition] = []
    for history_id, label, capacity, growth_generations in designs:
        bottleneck = 10
        growth_factor = math.exp(math.log(capacity / bottleneck) / growth_generations)
        growth_sizes = globally_rounded_exponential_growth(
            bottleneck,
            capacity,
            growth_generations,
        )
        steady_generations = total_generations - growth_generations
        sizes = (bottleneck, *growth_sizes)
        cumulative_drift = sum(1.0 / size for size in sizes[:-1])
        cumulative_drift += steady_generations / capacity
        conditions.append(
            Phase0SimulationCondition(
                condition_id=f"{history_id}--mu1em5",
                history_id=history_id,
                label=label,
                comparison_groups="msprime_validation",
                infection_bottleneck=bottleneck,
                growth_factor=growth_factor,
                carrying_capacity=capacity,
                growth_generations=growth_generations,
                steady_generations=steady_generations,
                total_generations=total_generations,
                cumulative_drift_exposure=cumulative_drift,
                mutation_source="effective_strain_rate",
                mutation_ratio=mutation_probability / midpoint,
                mutation_probability=mutation_probability,
                mutation_midpoint=midpoint,
                growth_schedule="global_exponential",
            )
        )
    return tuple(conditions)


def _seed(*values: object) -> int:
    encoded = "|".join(str(value) for value in values).encode("utf-8")
    value = int.from_bytes(hashlib.sha256(encoded).digest()[:4], "little")
    return max(1, value)


def haploid_population_schedule(
    condition: Phase0SimulationCondition,
) -> tuple[int, ...]:
    """Population sizes from the infection founders through the endpoint."""

    return (condition.infection_bottleneck, *condition_schedule(condition))


def build_msprime_demography(
    condition: Phase0SimulationCondition,
    *,
    mode: DemographyMode = "matched_discrete",
) -> msprime.Demography:
    """Build the matched discrete or alternative smooth demography.

    Msprime runs backward in time. For the matched mode, forward population
    targets are therefore reversed and installed as generation-boundary size
    changes. Dividing by two maps haploid bacterial gene copies onto msprime's
    explicitly diploid DTWF population-size convention.
    """

    if mode == "matched_discrete":
        forward_sizes = haploid_population_schedule(condition)
        demography = msprime.Demography()
        current_size = forward_sizes[-1]
        demography.add_population(name="host", initial_size=current_size / 2)
        for backward_time in range(1, condition.total_generations + 1):
            parent_size = forward_sizes[-1 - backward_time]
            if parent_size == current_size:
                continue
            demography.add_population_parameters_change(
                time=backward_time,
                initial_size=parent_size / 2,
                growth_rate=0,
                population="host",
            )
            current_size = parent_size
        demography.sort_events()
        return demography
    if mode != "smooth_exponential":
        raise ValueError(f"unknown demography mode: {mode}")

    endpoint_diploid_size = condition.carrying_capacity / 2
    founder_diploid_size = condition.infection_bottleneck / 2
    growth_rate = (
        math.log(endpoint_diploid_size / founder_diploid_size)
        / condition.growth_generations
    )
    demography = msprime.Demography()
    if condition.steady_generations:
        demography.add_population(name="host", initial_size=endpoint_diploid_size)
        demography.add_population_parameters_change(
            time=condition.steady_generations,
            initial_size=endpoint_diploid_size,
            growth_rate=growth_rate,
            population="host",
        )
    else:
        demography.add_population(
            name="host",
            initial_size=endpoint_diploid_size,
            growth_rate=growth_rate,
        )
    demography.sort_events()
    return demography


def ancestry_models(
    mode: AncestryMode,
    *,
    total_generations: int,
    hybrid_dtwf_generations: int = DEFAULT_HYBRID_DTWF_GENERATIONS,
) -> msprime.AncestryModel | list[msprime.AncestryModel]:
    """Return full DTWF or a founder-constrained hybrid model.

    The hybrid uses the standard coalescent while the population is large and
    DTWF for the final generation(s) into the infection-founder population.
    That final step ensures no replicate can have more ancestral roots than
    founder bacterial cells.  Full msprime DTWF remains available for small
    feasibility tests, but is not scalable at ``K=10^9``.
    """

    if mode == "dtwf":
        return msprime.DiscreteTimeWrightFisher()
    if mode != "hybrid":
        raise ValueError(f"unknown ancestry mode: {mode}")
    if hybrid_dtwf_generations < 1:
        raise ValueError("hybrid_dtwf_generations must be at least one")
    duration = min(hybrid_dtwf_generations, total_generations)
    if duration == total_generations:
        return msprime.DiscreteTimeWrightFisher()
    return [
        msprime.StandardCoalescent(duration=total_generations - duration),
        msprime.DiscreteTimeWrightFisher(),
    ]


def _root_for_sample(tree: tskit.Tree, sample: int) -> int:
    node = sample
    while tree.parent(node) != tskit.NULL:
        node = tree.parent(node)
    return node


def extend_roots_to_end_time(
    tree_sequence: tskit.TreeSequence,
    *,
    end_time: float,
) -> tskit.TreeSequence:
    """Give every sampled lineage its complete exposure interval.

    An ancestry simulation stopped with ``end_time`` can leave a root node at
    the time of its last coalescence rather than at the stopping time.  That is
    harmless for ancestry, but mutation simulation would then omit the branch
    between that root and the infection founder at ``end_time``.  Adding a
    unary parent at the stopping time restores the missing branch.  Distinct
    roots remain distinct founders because the final DTWF interval has already
    resolved shared parental gene copies.
    """

    tree = tree_sequence.first()
    roots = tuple(tree.roots)
    tables = tree_sequence.dump_tables()
    added = False
    for root in roots:
        root_time = float(tables.nodes.time[root])
        if root_time > end_time:
            raise RuntimeError(
                f"root time {root_time} exceeds requested end time {end_time}"
            )
        if math.isclose(root_time, end_time, rel_tol=0.0, abs_tol=1.0e-9):
            continue
        parent = tables.nodes.add_row(
            time=end_time,
            population=int(tables.nodes.population[root]),
        )
        tables.edges.add_row(
            left=0,
            right=tree_sequence.sequence_length,
            parent=parent,
            child=root,
        )
        added = True
    if not added:
        return tree_sequence
    tables.sort()
    return tables.tree_sequence()


def _summarize_tree_sequence(
    tree_sequence: tskit.TreeSequence,
    *,
    sample_size: int,
    maximum_founders: int,
) -> tuple[int, int, int, IntArray, IntArray, int]:
    """Convert one mutation tree into the quantities used by the figure."""

    tree = tree_sequence.first()
    samples = tree_sequence.samples()
    if len(samples) != sample_size:
        raise RuntimeError(
            f"tree sequence contains {len(samples)} samples, expected {sample_size}"
        )
    roots = np.asarray(
        [_root_for_sample(tree, int(sample)) for sample in samples],
        dtype=np.int64,
    )
    variants = list(tree_sequence.variants())
    if len(variants) > 1:
        raise RuntimeError("the strain model expects one non-recombining allele site")
    genotypes = (
        np.zeros(sample_size, dtype=np.int32)
        if not variants
        else variants[0].genotypes.astype(np.int32, copy=False)
    )
    novel = genotypes != 0
    total_novel = int(np.count_nonzero(novel))
    novel_counts = np.bincount(genotypes[novel]).astype(np.int64, copy=False)
    novel_counts = np.sort(novel_counts[novel_counts > 0])[::-1]

    original_roots, original_counts = np.unique(roots[~novel], return_counts=True)
    del original_roots
    original_counts = np.sort(original_counts.astype(np.int64, copy=False))[::-1]
    richness = len(novel_counts) + len(original_counts)

    padded_novel = np.zeros(sample_size, dtype=np.int64)
    padded_novel[: len(novel_counts)] = novel_counts
    padded_original = np.zeros(maximum_founders, dtype=np.int64)
    padded_original[: len(original_counts)] = original_counts
    largest_novel = int(novel_counts[0]) if len(novel_counts) else 0
    return (
        total_novel,
        largest_novel,
        richness,
        padded_novel,
        padded_original,
        tree.num_roots,
    )


def _annotate_tree_sequence(
    tree_sequence: tskit.TreeSequence,
    *,
    condition: Phase0SimulationCondition,
    replicate: int,
    sample_size: int,
    mode: AncestryMode,
    demography_mode: DemographyMode,
    master_seed: int,
    ancestry_seed: int,
    mutation_seed: int,
    hybrid_dtwf_generations: int,
) -> tskit.TreeSequence:
    """Attach enough metadata to interpret an exported Phase 0 genealogy."""

    tables = tree_sequence.dump_tables()
    tables.time_units = "generations"
    tables.metadata_schema = tskit.MetadataSchema.permissive_json()
    tables.metadata = {
        "schema_version": PHASE0_TREE_SCHEMA_VERSION,
        "simulation": "neutral_phase0",
        "condition": asdict(condition),
        "replicate_index": replicate,
        "endpoint_sample_size": sample_size,
        "ancestry_model": mode,
        "demography_mode": demography_mode,
        "hybrid_dtwf_generations": hybrid_dtwf_generations,
        "master_seed": master_seed,
        "ancestry_stream_seed": ancestry_seed,
        "mutation_seed": mutation_seed,
        "mutation_model": "msprime.InfiniteAlleles",
        "mutation_rate": -math.log1p(-condition.mutation_probability),
        "root_interpretation": (
            "Distinct roots at the infection time are distinct founder cells; "
            "no artificial common ancestor was added."
        ),
    }
    return tables.tree_sequence()


def simulate_msprime_condition(
    condition: Phase0SimulationCondition,
    *,
    sample_size: int,
    repetitions: int,
    mode: AncestryMode,
    master_seed: int = MSPRIME_VALIDATION_MASTER_SEED,
    hybrid_dtwf_generations: int = DEFAULT_HYBRID_DTWF_GENERATIONS,
    demography_mode: DemographyMode = "matched_discrete",
    tree_sequence_callback: TreeSequenceCallback | None = None,
) -> EndpointDistributions:
    """Simulate endpoint strain distributions using msprime and tskit.

    When ``tree_sequence_callback`` is supplied, it receives every fully
    mutated and metadata-annotated replicate before summary statistics are
    calculated. This permits lossless streaming exports without retaining all
    tree sequences in memory.
    """

    if sample_size < 2:
        raise ValueError("sample_size must be at least two")
    if sample_size > condition.carrying_capacity:
        raise ValueError("sample_size cannot exceed carrying capacity")
    if repetitions < 1:
        raise ValueError("repetitions must be at least one")

    demography = build_msprime_demography(condition, mode=demography_mode)
    model = ancestry_models(
        mode,
        total_generations=condition.total_generations,
        hybrid_dtwf_generations=hybrid_dtwf_generations,
    )
    samples = [
        msprime.SampleSet(
            num_samples=sample_size,
            population="host",
            time=0,
            ploidy=1,
        )
    ]
    ancestry_seed = _seed(master_seed, condition.condition_id, sample_size, mode)
    replicates = msprime.sim_ancestry(
        samples=samples,
        demography=demography,
        sequence_length=1,
        recombination_rate=0,
        model=model,
        end_time=condition.total_generations,
        num_replicates=repetitions,
        random_seed=ancestry_seed,
        record_provenance=False,
    )

    total_novel = np.zeros(repetitions, dtype=np.int64)
    largest_novel = np.zeros(repetitions, dtype=np.int64)
    richness = np.zeros(repetitions, dtype=np.int64)
    novel_sizes = np.zeros((repetitions, sample_size), dtype=np.int64)
    original_sizes = np.zeros(
        (repetitions, condition.infection_bottleneck), dtype=np.int64
    )
    root_count = np.zeros(repetitions, dtype=np.int64)
    mutation_rate = -math.log1p(-condition.mutation_probability)
    mutation_model = msprime.InfiniteAlleles()
    for replicate, ancestry in enumerate(replicates):
        ancestry = extend_roots_to_end_time(
            ancestry,
            end_time=condition.total_generations,
        )
        mutation_seed = _seed(
            master_seed,
            condition.condition_id,
            sample_size,
            mode,
            "mutation",
            replicate,
        )
        mutated = msprime.sim_mutations(
            ancestry,
            rate=mutation_rate,
            model=mutation_model,
            random_seed=mutation_seed,
            discrete_genome=True,
            keep=False,
            record_provenance=False,
        )
        mutated = _annotate_tree_sequence(
            mutated,
            condition=condition,
            replicate=replicate,
            sample_size=sample_size,
            mode=mode,
            demography_mode=demography_mode,
            master_seed=master_seed,
            ancestry_seed=ancestry_seed,
            mutation_seed=mutation_seed,
            hybrid_dtwf_generations=hybrid_dtwf_generations,
        )
        if tree_sequence_callback is not None:
            tree_sequence_callback(replicate, mutated)
        summary = _summarize_tree_sequence(
            mutated,
            sample_size=sample_size,
            maximum_founders=condition.infection_bottleneck,
        )
        (
            total_novel[replicate],
            largest_novel[replicate],
            richness[replicate],
            novel_sizes[replicate],
            original_sizes[replicate],
            root_count[replicate],
        ) = summary

    return EndpointDistributions(
        total_novel=total_novel,
        largest_novel=largest_novel,
        richness=richness,
        novel_lineage_sizes=novel_sizes,
        original_lineage_sizes=original_sizes,
        root_count=root_count,
    )


def simulate_native_condition(
    condition: Phase0SimulationCondition,
    *,
    sample_size: int,
    repetitions: int,
    master_seed: int = MSPRIME_VALIDATION_MASTER_SEED,
) -> EndpointDistributions:
    """Run the existing Python ancestry model with validation-compatible output."""

    from trophosome.phase0_networks import simulate_long_endpoint_haplotype_network

    rng = np.random.default_rng(
        np.random.SeedSequence(
            [_seed(master_seed, condition.condition_id, sample_size, "native")]
        )
    )
    total_novel = np.zeros(repetitions, dtype=np.int64)
    largest_novel = np.zeros(repetitions, dtype=np.int64)
    richness = np.zeros(repetitions, dtype=np.int64)
    novel_sizes = np.zeros((repetitions, sample_size), dtype=np.int64)
    original_sizes = np.zeros(
        (repetitions, condition.infection_bottleneck), dtype=np.int64
    )
    root_count = np.zeros(repetitions, dtype=np.int64)
    for replicate in range(repetitions):
        network = simulate_long_endpoint_haplotype_network(
            condition,
            sample_size,
            rng,
            collapse_serial_mutations=True,
            founder_haplotype_count=condition.infection_bottleneck,
        )
        novel = (network.abundance > 0) & (network.parent >= 0)
        values = np.sort(network.abundance[novel].astype(np.int64))[::-1]
        novel_sizes[replicate, : len(values)] = values
        total_novel[replicate] = int(np.sum(values))
        largest_novel[replicate] = int(values[0]) if len(values) else 0

        original = (network.abundance > 0) & (network.parent < 0)
        founders = np.sort(network.abundance[original].astype(np.int64))[::-1]
        original_sizes[replicate, : len(founders)] = founders
        richness[replicate] = len(values) + len(founders)
        root_count[replicate] = int(np.count_nonzero(network.parent < 0))
    return EndpointDistributions(
        total_novel=total_novel,
        largest_novel=largest_novel,
        richness=richness,
        novel_lineage_sizes=novel_sizes,
        original_lineage_sizes=original_sizes,
        root_count=root_count,
    )
