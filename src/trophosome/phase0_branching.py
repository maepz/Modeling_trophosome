"""Neutral Phase 0 ancestry in a ramifying trophosome central zone.

The biological structure is a complete binary tree of proliferative patches.
When a patch reaches its local capacity, every bacterium is assigned to one
of two equally sized daughters.  The daughters subsequently grow without
migration.  Median and peripheral trophosome zones are evolutionary sinks and
are therefore absent from the ancestry model.

The physical tree may contain many thousands of endpoint patches, but an
endpoint sample only depends on the minimal occupied subtree.  Unary physical
branches are represented as population-size resets within one msprime
population.  Consequently, at most ``2 * sample_size - 1`` populations are
required and no patch address needs to be retained in the output.
"""

from __future__ import annotations

import hashlib
import math
from dataclasses import asdict, dataclass
from typing import Literal

import msprime
import numpy as np
import tskit
from numpy.typing import NDArray

from trophosome.phase0_msprime import (
    EndpointDistributions,
    _summarize_tree_sequence,
    ancestry_models,
    extend_roots_to_end_time,
)

PHASE0_BRANCHING_SCHEMA_VERSION = "1.0.0"
PHASE0_BRANCHING_MASTER_SEED = 20261022

IntArray = NDArray[np.int64]
FloatArray = NDArray[np.float64]
HistoryID = Literal["blue", "yellow"]


@dataclass(frozen=True)
class BranchingArchitecture:
    """One endpoint arrangement of isolated proliferative patches."""

    architecture_id: str
    label: str
    depth: int
    lobule_capacity: int

    @property
    def max_lobules(self) -> int:
        return 1 << self.depth

    @property
    def total_capacity(self) -> int:
        return self.max_lobules * self.lobule_capacity


@dataclass(frozen=True)
class BranchingCondition:
    """One growth history crossed with one branching architecture."""

    condition_id: str
    history_id: HistoryID
    history_label: str
    architecture: BranchingArchitecture
    infection_bottleneck: int
    total_generations: int
    growth_generations: int
    mutation_probability: float

    @property
    def steady_generations(self) -> int:
        return self.total_generations - self.growth_generations

    @property
    def net_growth_rate(self) -> float:
        return math.log(
            self.architecture.total_capacity / self.infection_bottleneck
        ) / self.growth_generations

    @property
    def growth_factor(self) -> float:
        return math.exp(self.net_growth_rate)

    @property
    def first_split_forward_time(self) -> float:
        return math.log(
            self.architecture.lobule_capacity / self.infection_bottleneck
        ) / self.net_growth_rate

    @property
    def branching_cycle_generations(self) -> float:
        return math.log(2.0) / self.net_growth_rate

    def split_forward_time(self, level: int) -> float:
        """Forward time of the split producing physical depth ``level``."""

        if not 1 <= level <= self.architecture.depth:
            raise ValueError("split level is outside the architecture")
        return self.first_split_forward_time + (
            level - 1
        ) * self.branching_cycle_generations

    def split_backward_time(self, level: int) -> float:
        return self.total_generations - self.split_forward_time(level)


@dataclass(frozen=True)
class BranchingDiagnostics:
    """Per-replicate tree and pruning diagnostics."""

    occupied_lobules: IntArray
    explicit_populations: IntArray
    total_branch_length: FloatArray
    mean_pairwise_branch_distance: FloatArray


@dataclass(frozen=True)
class BranchingSimulationResult:
    """Endpoint distributions plus diagnostics for one simulation block."""

    endpoint: EndpointDistributions
    diagnostics: BranchingDiagnostics


@dataclass
class _OccupiedNode:
    depth: int
    prefix: int
    sample_count: int
    left: _OccupiedNode | None = None
    right: _OccupiedNode | None = None

    @property
    def children(self) -> tuple[_OccupiedNode, ...]:
        return tuple(child for child in (self.left, self.right) if child is not None)


@dataclass
class _Segment:
    name: str
    start_depth: int
    end_depth: int
    sample_count: int
    leaf_id: int | None
    children: tuple[_Segment, ...]


def build_branching_pilot_conditions() -> tuple[BranchingCondition, ...]:
    """Return the four structured cells in the blue/yellow pilot."""

    architectures = (
        BranchingArchitecture(
            architecture_id="large-lobules",
            label=r"8,192 larger lobules ($K_{lobule}=122,070$)",
            depth=13,
            lobule_capacity=122_070,
        ),
        BranchingArchitecture(
            architecture_id="small-lobules",
            label=r"131,072 smaller lobules ($K_{lobule}=7,630$)",
            depth=17,
            lobule_capacity=7_630,
        ),
    )
    histories: tuple[tuple[HistoryID, str, int], ...] = (
        ("blue", "Blue: reaches total capacity at T/10", 1_000),
        ("yellow", "Yellow: reaches total capacity at T", 10_000),
    )
    return tuple(
        BranchingCondition(
            condition_id=f"{history_id}--{architecture.architecture_id}",
            history_id=history_id,
            history_label=history_label,
            architecture=architecture,
            infection_bottleneck=10,
            total_generations=10_000,
            growth_generations=growth_generations,
            mutation_probability=1.0e-5,
        )
        for history_id, history_label, growth_generations in histories
        for architecture in architectures
    )


def _seed(*values: object) -> int:
    encoded = "|".join(str(value) for value in values).encode()
    value = int.from_bytes(hashlib.sha256(encoded).digest()[:4], "little")
    return max(1, value)


def _occupied_tree(
    leaf_counts: dict[int, int],
    *,
    depth: int,
) -> _OccupiedNode:
    root = _OccupiedNode(depth=0, prefix=0, sample_count=sum(leaf_counts.values()))
    for leaf_id, count in sorted(leaf_counts.items()):
        node = root
        for child_depth in range(1, depth + 1):
            bit = (leaf_id >> (depth - child_depth)) & 1
            child = node.right if bit else node.left
            if child is None:
                child = _OccupiedNode(
                    depth=child_depth,
                    prefix=leaf_id >> (depth - child_depth),
                    sample_count=0,
                )
                if bit:
                    node.right = child
                else:
                    node.left = child
            child.sample_count += count
            node = child
    return root


def _compress_occupied_tree(root: _OccupiedNode) -> tuple[_Segment, ...]:
    counter = 0

    def visit(start: _OccupiedNode) -> _Segment:
        nonlocal counter
        current = start
        while current.depth < max_depth and len(current.children) == 1:
            current = current.children[0]
        name = f"segment_{counter:04d}"
        counter += 1
        children = tuple(visit(child) for child in current.children)
        leaf_id = current.prefix if current.depth == max_depth else None
        return _Segment(
            name=name,
            start_depth=start.depth,
            end_depth=current.depth,
            sample_count=current.sample_count,
            leaf_id=leaf_id,
            children=children,
        )

    max_depth = max(
        node.depth
        for node in _walk_occupied_nodes(root)
        if not node.children
    )
    return (visit(root),)


def _walk_occupied_nodes(root: _OccupiedNode) -> tuple[_OccupiedNode, ...]:
    nodes: list[_OccupiedNode] = []
    stack = [root]
    while stack:
        node = stack.pop()
        nodes.append(node)
        stack.extend(reversed(node.children))
    return tuple(nodes)


def _walk_segments(root: _Segment) -> tuple[_Segment, ...]:
    segments: list[_Segment] = []
    stack = [root]
    while stack:
        segment = stack.pop()
        segments.append(segment)
        stack.extend(reversed(segment.children))
    return tuple(segments)


def sample_endpoint_lobules(
    condition: BranchingCondition,
    *,
    sample_size: int,
    random_seed: int,
) -> dict[int, int]:
    """Sample endpoint cells without retaining their patch addresses."""

    if sample_size < 2:
        raise ValueError("sample_size must be at least two")
    if sample_size > condition.architecture.total_capacity:
        raise ValueError("sample_size exceeds total endpoint capacity")
    rng = np.random.default_rng(random_seed)
    cell_ids = rng.choice(
        condition.architecture.total_capacity,
        size=sample_size,
        replace=False,
    )
    leaf_ids = cell_ids // condition.architecture.lobule_capacity
    unique, counts = np.unique(leaf_ids, return_counts=True)
    return {
        int(leaf_id): int(count)
        for leaf_id, count in zip(unique, counts, strict=True)
    }


def build_pruned_branching_demography(
    condition: BranchingCondition,
    leaf_counts: dict[int, int],
) -> tuple[msprime.Demography, list[msprime.SampleSet], int]:
    """Build the minimal demography connecting occupied endpoint patches."""

    if not leaf_counts:
        raise ValueError("at least one endpoint lobule must be occupied")
    if min(leaf_counts) < 0 or max(leaf_counts) >= condition.architecture.max_lobules:
        raise ValueError("endpoint lobule lies outside the architecture")
    if any(count < 1 for count in leaf_counts.values()):
        raise ValueError("endpoint sample counts must be positive")

    occupied = _occupied_tree(leaf_counts, depth=condition.architecture.depth)
    root_segment = _compress_occupied_tree(occupied)[0]
    segments = _walk_segments(root_segment)
    diploid_capacity = condition.architecture.lobule_capacity / 2
    alpha = condition.net_growth_rate
    plateau = condition.steady_generations

    demography = msprime.Demography()
    for segment in segments:
        terminal = not segment.children
        demography.add_population(
            name=segment.name,
            initial_size=diploid_capacity,
            growth_rate=(alpha if terminal and plateau == 0 else 0),
            description=(
                f"Pruned central-zone branch spanning physical depths "
                f"{segment.start_depth}-{segment.end_depth}"
            ),
        )

    events: list[tuple[float, int, str, tuple[object, ...]]] = []
    if plateau:
        for segment in segments:
            if not segment.children:
                events.append(
                    (
                        float(plateau),
                        1,
                        "change",
                        (segment.name, diploid_capacity, alpha),
                    )
                )

    for segment in segments:
        for level in range(segment.start_depth + 1, segment.end_depth + 1):
            events.append(
                (
                    condition.split_backward_time(level),
                    1,
                    "change",
                    (segment.name, diploid_capacity, alpha),
                )
            )
        if segment.children:
            if len(segment.children) != 2:
                raise RuntimeError("compressed occupied tree is not binary")
            level = segment.end_depth + 1
            event_time = condition.split_backward_time(level)
            events.append(
                (
                    event_time,
                    0,
                    "split",
                    (
                        segment.name,
                        segment.children[0].name,
                        segment.children[1].name,
                    ),
                )
            )
            events.append(
                (
                    event_time,
                    1,
                    "change",
                    (segment.name, diploid_capacity, alpha),
                )
            )

    for event_time, _priority, kind, values in sorted(
        events,
        key=lambda event: (event[0], event[1], event[3][0]),
    ):
        if kind == "split":
            ancestral, left, right = values
            demography.add_population_split(
                time=event_time,
                derived=[str(left), str(right)],
                ancestral=str(ancestral),
            )
        else:
            population, size, growth_rate = values
            demography.add_population_parameters_change(
                time=event_time,
                initial_size=float(size),
                growth_rate=float(growth_rate),
                population=str(population),
            )
    demography.sort_events()

    leaf_to_population = {
        int(segment.leaf_id): segment.name
        for segment in segments
        if segment.leaf_id is not None
    }
    samples = [
        msprime.SampleSet(
            num_samples=count,
            population=leaf_to_population[leaf_id],
            time=0,
            ploidy=1,
        )
        for leaf_id, count in sorted(leaf_counts.items())
    ]
    return demography, samples, len(segments)


def _annotate(
    tree_sequence: tskit.TreeSequence,
    *,
    condition: BranchingCondition,
    replicate_index: int,
    sample_size: int,
    occupied_lobules: int,
    explicit_populations: int,
    master_seed: int,
) -> tskit.TreeSequence:
    tables = tree_sequence.dump_tables()
    tables.time_units = "generations"
    tables.metadata_schema = tskit.MetadataSchema.permissive_json()
    tables.metadata = {
        "schema_version": PHASE0_BRANCHING_SCHEMA_VERSION,
        "simulation": "neutral_phase0_ramifying_central_zone",
        "condition": {
            **asdict(condition),
            "max_lobules": condition.architecture.max_lobules,
            "total_capacity": condition.architecture.total_capacity,
        },
        "replicate_index": replicate_index,
        "endpoint_sample_size": sample_size,
        "occupied_lobules": occupied_lobules,
        "explicit_pruned_populations": explicit_populations,
        "ancestry_model": "hybrid",
        "demography_mode": "smooth_exponential_pruned_binary_branching",
        "master_seed": master_seed,
        "patch_addresses_retained": False,
        "migration": "none",
        "partition": "complete conservative binary partition",
    }
    return tables.tree_sequence()


def simulate_branching_replicates(
    condition: BranchingCondition,
    *,
    sample_size: int,
    replicate_indices: tuple[int, ...],
    master_seed: int = PHASE0_BRANCHING_MASTER_SEED,
) -> BranchingSimulationResult:
    """Simulate independent structured replicates for one pilot cell."""

    repetitions = len(replicate_indices)
    if repetitions < 1:
        raise ValueError("at least one replicate index is required")
    if len(set(replicate_indices)) != repetitions:
        raise ValueError("replicate indices must be unique")

    total_novel = np.zeros(repetitions, dtype=np.int64)
    largest_novel = np.zeros(repetitions, dtype=np.int64)
    richness = np.zeros(repetitions, dtype=np.int64)
    novel_sizes = np.zeros((repetitions, sample_size), dtype=np.int64)
    original_sizes = np.zeros(
        (repetitions, condition.infection_bottleneck), dtype=np.int64
    )
    root_count = np.zeros(repetitions, dtype=np.int64)
    occupied_lobules = np.zeros(repetitions, dtype=np.int64)
    explicit_populations = np.zeros(repetitions, dtype=np.int64)
    total_branch_length = np.zeros(repetitions, dtype=np.float64)
    mean_pairwise = np.zeros(repetitions, dtype=np.float64)

    mutation_rate = -math.log1p(-condition.mutation_probability)
    mutation_model = msprime.InfiniteAlleles()
    model = ancestry_models(
        "hybrid",
        total_generations=condition.total_generations,
        hybrid_dtwf_generations=1,
    )

    for output_index, replicate_index in enumerate(replicate_indices):
        leaf_seed = _seed(
            master_seed,
            condition.condition_id,
            sample_size,
            replicate_index,
            "lobules",
        )
        leaf_counts = sample_endpoint_lobules(
            condition,
            sample_size=sample_size,
            random_seed=leaf_seed,
        )
        demography, samples, population_count = build_pruned_branching_demography(
            condition,
            leaf_counts,
        )
        ancestry_seed = _seed(
            master_seed,
            condition.condition_id,
            sample_size,
            replicate_index,
            "ancestry",
        )
        ancestry = msprime.sim_ancestry(
            samples=samples,
            demography=demography,
            sequence_length=1,
            recombination_rate=0,
            model=model,
            end_time=condition.total_generations,
            random_seed=ancestry_seed,
            record_provenance=False,
        )
        ancestry = extend_roots_to_end_time(
            ancestry,
            end_time=condition.total_generations,
        )
        mutation_seed = _seed(
            master_seed,
            condition.condition_id,
            sample_size,
            replicate_index,
            "mutation",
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
        mutated = _annotate(
            mutated,
            condition=condition,
            replicate_index=replicate_index,
            sample_size=sample_size,
            occupied_lobules=len(leaf_counts),
            explicit_populations=population_count,
            master_seed=master_seed,
        )
        summary = _summarize_tree_sequence(
            mutated,
            sample_size=sample_size,
            maximum_founders=condition.infection_bottleneck,
        )
        (
            total_novel[output_index],
            largest_novel[output_index],
            richness[output_index],
            novel_sizes[output_index],
            original_sizes[output_index],
            root_count[output_index],
        ) = summary
        tree = mutated.first()
        occupied_lobules[output_index] = len(leaf_counts)
        explicit_populations[output_index] = population_count
        total_branch_length[output_index] = tree.total_branch_length
        mean_pairwise[output_index] = float(mutated.diversity(mode="branch"))

    return BranchingSimulationResult(
        endpoint=EndpointDistributions(
            total_novel=total_novel,
            largest_novel=largest_novel,
            richness=richness,
            novel_lineage_sizes=novel_sizes,
            original_lineage_sizes=original_sizes,
            root_count=root_count,
        ),
        diagnostics=BranchingDiagnostics(
            occupied_lobules=occupied_lobules,
            explicit_populations=explicit_populations,
            total_branch_length=total_branch_length,
            mean_pairwise_branch_distance=mean_pairwise,
        ),
    )
