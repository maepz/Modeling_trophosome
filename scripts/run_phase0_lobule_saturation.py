#!/usr/bin/env python3
"""Run or compile the nested Phase 0 terminal-lobule saturation experiment."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from trophosome.phase0_lobule_saturation import (
    DEFAULT_Q_VALUES,
    DEFAULT_REPETITIONS,
    compile_saturation_tables,
    initialize_saturation_output,
    run_saturation_blocks,
    validate_q_values,
)
from trophosome.phase0_multilobule_selection import design_conditions
from trophosome.phase0_recurrent_selection import DEFAULT_MASTER_SEED


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/phase0-lobule-saturation"),
    )
    parser.add_argument("--replicates", type=int, default=DEFAULT_REPETITIONS)
    parser.add_argument("--q-values", type=int, nargs="+", default=DEFAULT_Q_VALUES)
    parser.add_argument("--seed", type=int, default=DEFAULT_MASTER_SEED)
    parser.add_argument("--seed-block", type=int, default=0)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--resume", action="store_true")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--dry-run", action="store_true")
    modes.add_argument("--prepare-only", action="store_true")
    modes.add_argument("--analysis-only", action="store_true")
    return parser


def _build_report(repository: Path, output: Path) -> None:
    subprocess.run(
        [
            sys.executable,
            str(repository / "scripts/build_phase0_lobule_saturation_report.py"),
            "--output",
            str(output),
        ],
        cwd=repository,
        check=True,
    )


def main() -> int:
    args = _parser().parse_args()
    if args.replicates < 1 or args.jobs < 1 or args.seed_block < 0:
        raise SystemExit("replicates/jobs must be positive and seed block nonnegative")
    q_values = validate_q_values(args.q_values)
    conditions = design_conditions()
    repository = Path(__file__).resolve().parents[1]
    output = args.output.expanduser().resolve()
    if args.dry_run:
        print(
            f"Resolved {len(conditions)} conditions × {args.replicates} hosts × "
            f"maximum q={q_values[-1]}; nested q={q_values}; jobs={args.jobs}."
        )
        print(
            "Each host is simulated once at maximum q; smaller q values are "
            "randomly ordered, nested subsets of that host."
        )
        return 0
    initialize_saturation_output(
        output, conditions, q_values=q_values, master_seed=args.seed
    )
    if args.prepare_only:
        print(f"Prepared {output}; no simulation was run.")
        return 0
    if not args.analysis_only:
        completed, skipped = run_saturation_blocks(
            output,
            conditions,
            repetitions=args.replicates,
            q_values=q_values,
            master_seed=args.seed,
            seed_block=args.seed_block,
            jobs=args.jobs,
            resume=args.resume,
        )
        print(f"Completed {len(completed)} blocks; reused {skipped} blocks.")
    compilation = compile_saturation_tables(output, conditions, q_values=q_values)
    if compilation["host_q_rows"]:
        _build_report(repository, output)
    print(compilation)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
