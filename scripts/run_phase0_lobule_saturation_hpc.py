#!/usr/bin/env python3
"""Stage and run the Phase 0 q=128 lobule-saturation experiment on 940XA."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import run_phase0_multilobule_selection_hpc as hpc_base

from trophosome.phase0_lobule_saturation import (
    DEFAULT_Q_VALUES,
    initialize_saturation_output,
    run_saturation_blocks,
    saturation_block_path,
    validate_saturation_block,
)
from trophosome.phase0_multilobule_selection import design_conditions
from trophosome.phase0_recurrent_selection import DEFAULT_MASTER_SEED

EXPERIMENT_ID = "phase0-lobule-saturation-q128-h32"
STAGE_DIRECTORY = "s03-lobule-saturation-q128-h32"
SMOKE_DIRECTORY = "s03-lobule-saturation-smoke-q128-h1"
PORTABLE_DIRECTORY = "phase0-lobule-saturation"
SMOKE_PORTABLE_DIRECTORY = "phase0-lobule-saturation-hpc-smoke"

Q_VALUES = DEFAULT_Q_VALUES
HOSTS_PER_CONDITION = 32
REPLICATES_PER_BLOCK = 16
SEED_BLOCKS = (0, 1)
DEFAULT_JOBS = 8
MINIMUM_FREE_GIB = 5.0

SMOKE_REPETITIONS = 1
SMOKE_SEED_BLOCK = 0

MODEL_PATHS = (
    "pyproject.toml",
    "src/trophosome/phase0_recurrent_selection.py",
    "src/trophosome/phase0_multilobule_selection.py",
    "src/trophosome/phase0_lobule_saturation.py",
)
SOURCE_PATHS = (
    *MODEL_PATHS,
    "scripts/run_phase0_lobule_saturation.py",
    "scripts/build_phase0_lobule_saturation_report.py",
    "scripts/run_phase0_lobule_saturation_hpc.py",
    "scripts/hpc/launch_phase0_lobule_saturation.sh",
)


def _model_fingerprint(repository: Path) -> tuple[str, dict[str, str]]:
    files = {name: hpc_base._sha256(repository / name) for name in MODEL_PATHS}
    payload = json.dumps(files, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest(), files


def _require_clean_source(repository: Path, allow_dirty: bool) -> None:
    process = subprocess.run(
        [
            "git",
            "-C",
            str(repository),
            "status",
            "--short",
            "--untracked-files=all",
            "--",
            *SOURCE_PATHS,
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    if process.returncode != 0:
        raise RuntimeError("could not inspect lobule-saturation source status")
    status = process.stdout.strip()
    if status and not allow_dirty:
        raise RuntimeError(
            "maintained lobule-saturation sources are not clean:\n"
            f"{status}\nCommit the experiment before running it on the HPC."
        )


def _output(scratch: Path, *, smoke: bool) -> Path:
    directory = SMOKE_DIRECTORY if smoke else STAGE_DIRECTORY
    return scratch / "p00-phase0-selection" / directory


def _portable(repository: Path, *, smoke: bool) -> Path:
    directory = SMOKE_PORTABLE_DIRECTORY if smoke else PORTABLE_DIRECTORY
    return repository / "results" / directory


def _directory_bytes(path: Path) -> int:
    if not path.exists():
        return 0
    return sum(item.stat().st_size for item in path.rglob("*") if item.is_file())


def _stage_record(
    repository: Path,
    output: Path,
    *,
    repetitions_per_condition: int,
    repetitions_per_block: int,
    seed_blocks: tuple[int, ...],
    master_seed: int,
    smoke: bool,
) -> dict[str, Any]:
    fingerprint, files = _model_fingerprint(repository)
    return {
        "experiment_id": EXPERIMENT_ID + ("-smoke" if smoke else ""),
        "created_utc": hpc_base._utc_now(),
        "git_revision": hpc_base._git_revision(repository),
        "model_sha256": fingerprint,
        "model_files": files,
        "runner_sha256": hpc_base._sha256(Path(__file__).resolve()),
        "output": str(output),
        "condition_count": len(design_conditions()),
        "q_values": list(Q_VALUES),
        "maximum_q": Q_VALUES[-1],
        "hosts_per_condition": repetitions_per_condition,
        "replicates_per_block": repetitions_per_block,
        "seed_blocks": list(seed_blocks),
        "master_seed": master_seed,
        "expected_blocks": len(design_conditions()) * len(seed_blocks),
        "expected_host_condition_records": (
            len(design_conditions()) * repetitions_per_condition
        ),
        "expected_host_q_rows": (
            len(design_conditions()) * repetitions_per_condition * len(Q_VALUES)
        ),
        "neutral_selected_topology_pairing": True,
        "nested_q_subsets": True,
        "full_pairwise_export": False,
    }


def _prepare(
    repository: Path,
    output: Path,
    *,
    repetitions_per_condition: int,
    repetitions_per_block: int,
    seed_blocks: tuple[int, ...],
    master_seed: int,
    smoke: bool,
) -> dict[str, Any]:
    initialize_saturation_output(
        output,
        design_conditions(),
        q_values=Q_VALUES,
        master_seed=master_seed,
    )
    expected = _stage_record(
        repository,
        output,
        repetitions_per_condition=repetitions_per_condition,
        repetitions_per_block=repetitions_per_block,
        seed_blocks=seed_blocks,
        master_seed=master_seed,
        smoke=smoke,
    )
    path = output / "hpc-stage-manifest.json"
    if path.is_file():
        observed = json.loads(path.read_text(encoding="utf-8"))
        stable = tuple(key for key in expected if key != "created_utc")
        differences = [key for key in stable if observed.get(key) != expected[key]]
        if differences:
            raise RuntimeError(
                "existing lobule-saturation stage differs: " + ", ".join(differences)
            )
        return observed
    hpc_base._atomic_json(path, expected)
    return expected


def _audit(
    output: Path,
    *,
    repetitions: int,
    seed_blocks: tuple[int, ...],
) -> dict[str, Any]:
    completed: list[str] = []
    issues: list[str] = []
    runtimes: dict[str, float] = {}
    for seed_block in seed_blocks:
        for condition in design_conditions():
            path = saturation_block_path(output, condition.condition_id, seed_block)
            if not path.is_file():
                issues.append(
                    f"{condition.condition_id}/seed-block-{seed_block:05d}: missing"
                )
                continue
            try:
                validate_saturation_block(
                    path,
                    condition.condition_id,
                    seed_block,
                    repetitions=repetitions,
                    q_values=Q_VALUES,
                )
                with np.load(path, allow_pickle=False) as block:
                    runtime = float(np.sum(block["elapsed_seconds"]))
                runtimes[f"{condition.condition_id}/sb{seed_block:04d}"] = runtime
                completed.append(str(path))
            except Exception as error:
                issues.append(f"{path}: {error}")
    return {
        "passed": not issues,
        "completed_blocks": len(completed),
        "expected_blocks": len(design_conditions()) * len(seed_blocks),
        "issues": issues,
        "runtime_seconds_by_block": runtimes,
        "output_bytes": _directory_bytes(output),
    }


def _run_analysis(repository: Path, output: Path, *, master_seed: int) -> None:
    subprocess.run(
        [
            sys.executable,
            str(repository / "scripts/run_phase0_lobule_saturation.py"),
            "--analysis-only",
            "--output",
            str(output),
            "--q-values",
            *(str(value) for value in Q_VALUES),
            "--seed",
            str(master_seed),
        ],
        cwd=repository,
        check=True,
    )


def _portable_files(output: Path) -> list[Path]:
    exact = {
        "manifest.json",
        "hpc-stage-manifest.json",
        "completion.json",
        "smoke-assessment.json",
        "conditions.csv",
        "saturation-compilation.json",
        "saturation-host-summary.csv",
        "saturation-condition-summary.csv",
        "saturation-convergence-summary.csv",
        "saturation-pair-depth-summary.csv",
        "saturation-terminal-addresses.csv",
        "phase0-lobule-saturation-report.md",
        "phase0-lobule-saturation-report.html",
    }
    files = [path for path in output.iterdir() if path.name in exact]
    files.extend(sorted(output.glob("phase0-lobule-saturation-*.png")))
    files.extend(sorted(output.glob("phase0-lobule-saturation-*.svg")))
    return sorted(set(files))


def _sync_portable(repository: Path, output: Path, *, smoke: bool) -> Path:
    portable = _portable(repository, smoke=smoke)
    portable.mkdir(parents=True, exist_ok=True)
    copied: list[str] = []
    for source in _portable_files(output):
        shutil.copy2(source, portable / source.name)
        copied.append(source.name)
    release = {
        "created_utc": hpc_base._utc_now(),
        "raw_output": str(output),
        "portable_output": str(portable),
        "copied_files": copied,
        "scratch_only": ["blocks/"],
        "note": (
            "Exact q=128 endpoint strain states and all 2,080,768 pairwise "
            "values remain in restartable NPZ blocks. Portable tables contain "
            "nested-q host metrics, terminal ranks and shared-depth aggregates."
        ),
    }
    hpc_base._atomic_json(output / "portable-release.json", release)
    hpc_base._atomic_json(portable / "portable-release.json", release)
    return portable


def _write_completion(
    output: Path,
    audit: dict[str, Any],
    *,
    portable: Path,
) -> Path:
    record = {
        "complete": True,
        "completed_utc": hpc_base._utc_now(),
        "experiment_id": EXPERIMENT_ID,
        "q_values": list(Q_VALUES),
        "maximum_q": Q_VALUES[-1],
        "hosts_per_condition": HOSTS_PER_CONDITION,
        "condition_count": len(design_conditions()),
        "host_condition_records": len(design_conditions()) * HOSTS_PER_CONDITION,
        "terminal_lobule_endpoints": (
            len(design_conditions()) * HOSTS_PER_CONDITION * Q_VALUES[-1]
        ),
        "seed_blocks": list(SEED_BLOCKS),
        "replicates_per_block": REPLICATES_PER_BLOCK,
        "completed_blocks": audit["completed_blocks"],
        "nested_q_subsets": True,
        "portable_output": str(portable),
    }
    path = output / "completion.json"
    hpc_base._atomic_json(path, record)
    shutil.copy2(path, portable / path.name)
    return path


def _report(repository: Path, output: Path, *, master_seed: int) -> tuple[Path, Path]:
    audit = _audit(
        output,
        repetitions=REPLICATES_PER_BLOCK,
        seed_blocks=SEED_BLOCKS,
    )
    if not audit["passed"]:
        print(json.dumps(audit, indent=2, sort_keys=True))
        raise RuntimeError("lobule-saturation report gate failed")
    _run_analysis(repository, output, master_seed=master_seed)
    portable = _sync_portable(repository, output, smoke=False)
    completion = _write_completion(output, audit, portable=portable)
    _sync_portable(repository, output, smoke=False)
    return portable, completion


def _smoke_assessment(scratch: Path) -> dict[str, Any]:
    output = _output(scratch, smoke=True)
    audit = _audit(
        output,
        repetitions=SMOKE_REPETITIONS,
        seed_blocks=(SMOKE_SEED_BLOCK,),
    )
    runtimes = audit["runtime_seconds_by_block"]
    total_smoke_seconds = sum(runtimes.values())
    slowest_condition_seconds = max(runtimes.values(), default=0.0)
    projected_compute = total_smoke_seconds * HOSTS_PER_CONDITION
    projected_simulation_wall = slowest_condition_seconds * HOSTS_PER_CONDITION
    projected_blocks = max(audit["output_bytes"] * HOSTS_PER_CONDITION, 1)
    projected_final = projected_blocks * 1.5
    free_gib = hpc_base._free_gib(scratch)
    required_gib = max(MINIMUM_FREE_GIB, projected_final * 2 / 1024**3)
    issues = list(audit["issues"])
    if free_gib < required_gib:
        issues.append(
            f"scratch has {free_gib:.1f} GiB free; require at least "
            f"{required_gib:.1f} GiB"
        )
    result = {
        **audit,
        "passed": not issues,
        "issues": issues,
        "projected_compute_seconds": projected_compute,
        "projected_simulation_wall_seconds_at_8_jobs": projected_simulation_wall,
        "projected_block_gib": projected_blocks / 1024**3,
        "projected_final_gib": projected_final / 1024**3,
        "free_scratch_gib": free_gib,
        "minimum_free_scratch_gib": required_gib,
        "report_wall_time_note": (
            "Add approximately 25-45 minutes for nested-q compilation, figures "
            "and the standalone report."
        ),
    }
    hpc_base._atomic_json(output / "smoke-assessment.json", result)
    return result


def _print_design(output: Path, scratch: Path, jobs: int) -> None:
    pair_count = (
        len(design_conditions())
        * HOSTS_PER_CONDITION
        * (Q_VALUES[-1] * (Q_VALUES[-1] - 1) // 2)
    )
    print(f"Experiment: {EXPERIMENT_ID}")
    print(f"Conditions: {len(design_conditions())}")
    print(f"Independent hosts per condition: {HOSTS_PER_CONDITION}")
    print(f"Parent terminal-lobule sample per host: {Q_VALUES[-1]}")
    print(f"Nested q subsets: {Q_VALUES}")
    print(
        f"Restart units: {len(SEED_BLOCKS)} seed blocks × {REPLICATES_PER_BLOCK} hosts"
    )
    print(f"Expected restartable blocks: {len(design_conditions()) * len(SEED_BLOCKS)}")
    print(f"Exact q=128 pairs retained in blocks: {pair_count:,}")
    print(f"Concurrent condition blocks: {jobs}")
    print(f"Scratch root: {scratch}")
    print(f"Raw output: {output}")
    print("Full raw pairs are not duplicated into a multi-million-row CSV.")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--repository", type=Path, default=Path(__file__).resolve().parents[1]
    )
    parser.add_argument("--scratch-root", type=Path)
    parser.add_argument("--jobs", type=int, default=DEFAULT_JOBS)
    parser.add_argument("--seed", type=int, default=DEFAULT_MASTER_SEED)
    parser.add_argument("--allow-dirty-source", action="store_true")
    parser.add_argument("--skip-smoke-gate", action="store_true")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--prepare-only", action="store_true")
    modes.add_argument("--dry-run", action="store_true")
    modes.add_argument("--smoke-only", action="store_true")
    modes.add_argument("--check-smoke", action="store_true")
    modes.add_argument("--audit-only", action="store_true")
    modes.add_argument("--report-only", action="store_true")
    return parser


def main() -> int:
    args = _parser().parse_args()
    repository = args.repository.expanduser().resolve()
    scratch = hpc_base._scratch_root(repository, args.scratch_root)
    full_output = _output(scratch, smoke=False)
    if args.jobs < 1:
        raise SystemExit("--jobs must be positive")
    if args.dry_run:
        _print_design(full_output, scratch, args.jobs)
        return 0
    if args.check_smoke:
        assessment = _smoke_assessment(scratch)
        _sync_portable(repository, _output(scratch, smoke=True), smoke=True)
        print(json.dumps(assessment, indent=2, sort_keys=True))
        return 0 if assessment["passed"] else 2
    if args.audit_only:
        audit = _audit(
            full_output,
            repetitions=REPLICATES_PER_BLOCK,
            seed_blocks=SEED_BLOCKS,
        )
        print(json.dumps(audit, indent=2, sort_keys=True))
        return 0 if audit["passed"] else 2
    if args.report_only:
        portable, completion = _report(repository, full_output, master_seed=args.seed)
        print(f"Lobule-saturation report complete: {portable}")
        print(completion)
        return 0

    _require_clean_source(repository, args.allow_dirty_source)
    if args.smoke_only:
        smoke_output = _output(scratch, smoke=True)
        _prepare(
            repository,
            smoke_output,
            repetitions_per_condition=SMOKE_REPETITIONS,
            repetitions_per_block=SMOKE_REPETITIONS,
            seed_blocks=(SMOKE_SEED_BLOCK,),
            master_seed=args.seed,
            smoke=True,
        )
        with hpc_base._exclusive_lock(smoke_output):
            run_saturation_blocks(
                smoke_output,
                design_conditions(),
                repetitions=SMOKE_REPETITIONS,
                q_values=Q_VALUES,
                master_seed=args.seed,
                seed_block=SMOKE_SEED_BLOCK,
                jobs=min(args.jobs, len(design_conditions())),
                resume=True,
            )
            _run_analysis(repository, smoke_output, master_seed=args.seed)
            portable = _sync_portable(repository, smoke_output, smoke=True)
        print(f"HPC q=128 smoke run complete: {smoke_output}")
        print(f"Portable smoke report: {portable}")
        print("Next: repeat the launcher with --check-smoke.")
        return 0

    _prepare(
        repository,
        full_output,
        repetitions_per_condition=HOSTS_PER_CONDITION,
        repetitions_per_block=REPLICATES_PER_BLOCK,
        seed_blocks=SEED_BLOCKS,
        master_seed=args.seed,
        smoke=False,
    )
    if args.prepare_only:
        _print_design(full_output, scratch, args.jobs)
        print("Prepared manifests and directories; no simulation was run.")
        return 0
    if not args.skip_smoke_gate:
        assessment_path = _output(scratch, smoke=True) / "smoke-assessment.json"
        if not assessment_path.is_file():
            raise SystemExit(
                "q=128 HPC smoke gate is missing; run --smoke-only and "
                "--check-smoke first"
            )
        assessment = json.loads(assessment_path.read_text(encoding="utf-8"))
        if assessment.get("passed") is not True:
            raise SystemExit("q=128 HPC smoke assessment did not pass")
    free_gib = hpc_base._free_gib(scratch)
    if free_gib < MINIMUM_FREE_GIB:
        raise SystemExit(
            f"scratch has only {free_gib:.1f} GiB free; require at least "
            f"{MINIMUM_FREE_GIB:.1f} GiB"
        )

    with hpc_base._exclusive_lock(full_output):
        for ordinal, seed_block in enumerate(SEED_BLOCKS, start=1):
            print(
                f"Starting saturation block {ordinal}/{len(SEED_BLOCKS)} "
                f"(sb{seed_block:04d}; {REPLICATES_PER_BLOCK} hosts/condition).",
                flush=True,
            )
            run_saturation_blocks(
                full_output,
                design_conditions(),
                repetitions=REPLICATES_PER_BLOCK,
                q_values=Q_VALUES,
                master_seed=args.seed,
                seed_block=seed_block,
                jobs=min(args.jobs, len(design_conditions())),
                resume=True,
            )
        audit = _audit(
            full_output,
            repetitions=REPLICATES_PER_BLOCK,
            seed_blocks=SEED_BLOCKS,
        )
        if not audit["passed"]:
            print(json.dumps(audit, indent=2, sort_keys=True))
            raise RuntimeError("lobule-saturation completion audit failed")
        portable, completion = _report(repository, full_output, master_seed=args.seed)
    print(f"Complete lobule-saturation experiment: {full_output}")
    print(f"Portable report and tables: {portable}")
    print(completion)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
