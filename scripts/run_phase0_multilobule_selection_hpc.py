#!/usr/bin/env python3
"""Stage and run the complete Phase 0 multi-lobule experiment on the 940XA."""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from contextlib import contextmanager
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from trophosome.phase0_multilobule_selection import (
    _validate_block,
    design_conditions,
    initialize_multilobule_output,
    multilobule_block_path,
    run_multilobule_blocks,
)
from trophosome.phase0_recurrent_selection import DEFAULT_MASTER_SEED

EXPERIMENT_ID = "phase0-multilobule-selection-q32-h64"
STAGE_DIRECTORY = "s02-multilobule-selection-q32-h64"
SMOKE_DIRECTORY = "s02-multilobule-selection-smoke-q4-h2"
PORTABLE_DIRECTORY = "phase0-multilobule-selection-complete"
SMOKE_PORTABLE_DIRECTORY = "phase0-multilobule-selection-hpc-smoke"

TERMINAL_LOBULES = 32
HOSTS_PER_CONDITION = 64
REPLICATES_PER_BLOCK = 16
SEED_BLOCKS = (0, 1, 2, 3)
DEFAULT_JOBS = 8
MINIMUM_FREE_GIB = 10.0

SMOKE_TERMINAL_LOBULES = 4
SMOKE_REPLICATES = 2
SMOKE_SEED_BLOCK = 0

MODEL_PATHS = (
    "pyproject.toml",
    "src/trophosome/phase0_multilobule_selection.py",
    "src/trophosome/phase0_recurrent_selection.py",
)
STAGE_PATHS = (
    *MODEL_PATHS,
    "scripts/run_phase0_multilobule_selection.py",
    "scripts/build_phase0_multilobule_selection_report.py",
    "scripts/run_phase0_multilobule_selection_hpc.py",
)


def _utc_now() -> str:
    return datetime.now(UTC).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def _atomic_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", dir=path.parent, delete=False, encoding="utf-8"
    ) as handle:
        json.dump(value, handle, indent=2, sort_keys=True)
        handle.write("\n")
        temporary = Path(handle.name)
    os.replace(temporary, path)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _model_fingerprint(repository: Path) -> tuple[str, dict[str, str]]:
    files = {name: _sha256(repository / name) for name in MODEL_PATHS}
    payload = json.dumps(files, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest(), files


def _git_revision(repository: Path) -> str:
    process = subprocess.run(
        ["git", "-C", str(repository), "rev-parse", "HEAD"],
        check=False,
        capture_output=True,
        text=True,
    )
    return process.stdout.strip() if process.returncode == 0 else "unknown"


def _source_status(repository: Path) -> str:
    process = subprocess.run(
        [
            "git",
            "-C",
            str(repository),
            "status",
            "--short",
            "--untracked-files=all",
            "--",
            *STAGE_PATHS,
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    if process.returncode != 0:
        raise RuntimeError("could not inspect the model-source Git status")
    return process.stdout.strip()


def _require_clean_source(repository: Path, allow_dirty: bool) -> None:
    status = _source_status(repository)
    if status and not allow_dirty:
        raise RuntimeError(
            "maintained Phase 0 model sources are not clean:\n"
            f"{status}\nCommit the staged experiment before running on the HPC."
        )


def _scratch_root(repository: Path, explicit: Path | None) -> Path:
    if explicit is not None:
        root = explicit.expanduser().resolve()
    else:
        layout = repository / "experiments/work/trophosome/layout.local.json"
        if not layout.is_file():
            raise RuntimeError(
                "machine-local layout is missing; create layout.local.json using "
                "scripts/hpc/README.md or pass --scratch-root"
            )
        payload = json.loads(layout.read_text(encoding="utf-8"))
        root = Path(payload["scratch"]).expanduser()
        if not root.is_absolute():
            raise RuntimeError("the configured scratch path must be absolute")
        root = root.resolve()
    return root


def _full_output(scratch: Path) -> Path:
    return scratch / "p00-phase0-selection" / STAGE_DIRECTORY


def _smoke_output(scratch: Path) -> Path:
    return scratch / "p00-phase0-selection" / SMOKE_DIRECTORY


def _portable_output(repository: Path, *, smoke: bool) -> Path:
    directory = SMOKE_PORTABLE_DIRECTORY if smoke else PORTABLE_DIRECTORY
    return repository / "results" / directory


def _stage_record(
    repository: Path,
    output: Path,
    *,
    terminal_lobules: int,
    hosts_per_condition: int,
    replicates_per_block: int,
    seed_blocks: tuple[int, ...],
    master_seed: int,
) -> dict[str, Any]:
    fingerprint, files = _model_fingerprint(repository)
    return {
        "experiment_id": EXPERIMENT_ID,
        "created_utc": _utc_now(),
        "git_revision": _git_revision(repository),
        "model_sha256": fingerprint,
        "model_files": files,
        "launcher_sha256": _sha256(
            repository / "scripts/run_phase0_multilobule_selection_hpc.py"
        ),
        "python_version": sys.version,
        "numpy_version": np.__version__,
        "output": str(output),
        "condition_count": len(design_conditions()),
        "terminal_lobules": terminal_lobules,
        "hosts_per_condition": hosts_per_condition,
        "replicates_per_block": replicates_per_block,
        "seed_blocks": list(seed_blocks),
        "master_seed": master_seed,
        "expected_blocks": len(design_conditions()) * len(seed_blocks),
        "expected_host_condition_records": (
            len(design_conditions()) * hosts_per_condition
        ),
        "neutral_selected_topology_pairing": True,
    }


def _prepare_stage(
    repository: Path,
    output: Path,
    *,
    terminal_lobules: int,
    hosts_per_condition: int,
    replicates_per_block: int,
    seed_blocks: tuple[int, ...],
    master_seed: int,
) -> dict[str, Any]:
    conditions = design_conditions()
    initialize_multilobule_output(output, conditions, master_seed=master_seed)
    expected = _stage_record(
        repository,
        output,
        terminal_lobules=terminal_lobules,
        hosts_per_condition=hosts_per_condition,
        replicates_per_block=replicates_per_block,
        seed_blocks=seed_blocks,
        master_seed=master_seed,
    )
    path = output / "hpc-stage-manifest.json"
    if path.is_file():
        observed = json.loads(path.read_text(encoding="utf-8"))
        stable_keys = (
            "experiment_id",
            "model_sha256",
            "model_files",
            "launcher_sha256",
            "python_version",
            "numpy_version",
            "output",
            "condition_count",
            "terminal_lobules",
            "hosts_per_condition",
            "replicates_per_block",
            "seed_blocks",
            "master_seed",
            "expected_blocks",
            "expected_host_condition_records",
            "neutral_selected_topology_pairing",
        )
        differences = [key for key in stable_keys if observed.get(key) != expected[key]]
        if differences:
            raise RuntimeError(
                "existing HPC stage manifest differs: " + ", ".join(differences)
            )
        return observed
    _atomic_json(path, expected)
    return expected


def _free_gib(path: Path) -> float:
    path.mkdir(parents=True, exist_ok=True)
    return shutil.disk_usage(path).free / 1024**3


def _directory_bytes(path: Path) -> int:
    if not path.exists():
        return 0
    return sum(item.stat().st_size for item in path.rglob("*") if item.is_file())


def _audit_blocks(
    output: Path,
    *,
    repetitions: int,
    terminal_lobules: int,
    seed_blocks: tuple[int, ...],
) -> dict[str, Any]:
    conditions = design_conditions()
    completed: list[str] = []
    issues: list[str] = []
    runtimes: dict[str, float] = {}
    for seed_block in seed_blocks:
        for condition in conditions:
            path = multilobule_block_path(output, condition.condition_id, seed_block)
            if not path.is_file():
                issues.append(
                    f"{condition.condition_id}/seed-block-{seed_block:05d}: missing"
                )
                continue
            try:
                _validate_block(
                    path,
                    condition.condition_id,
                    seed_block,
                    repetitions,
                    terminal_lobules,
                )
                with np.load(path, allow_pickle=False) as block:
                    runtime = float(np.sum(block["elapsed_seconds"]))
                runtimes[f"{condition.condition_id}/sb{seed_block:04d}"] = runtime
                completed.append(str(path))
            except Exception as error:  # validation detail belongs in the audit
                issues.append(f"{path}: {error}")
    return {
        "passed": not issues,
        "completed_blocks": len(completed),
        "expected_blocks": len(conditions) * len(seed_blocks),
        "issues": issues,
        "runtime_seconds_by_block": runtimes,
        "output_bytes": _directory_bytes(output),
    }


@contextmanager
def _exclusive_lock(output: Path) -> Iterator[None]:
    output.mkdir(parents=True, exist_ok=True)
    path = output / ".launch.lock"
    handle = path.open("w", encoding="utf-8")
    try:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError(f"another launcher holds {path}") from error
        handle.write(f"pid={os.getpid()} started={_utc_now()}\n")
        handle.flush()
        yield
    finally:
        fcntl.flock(handle, fcntl.LOCK_UN)
        handle.close()


def _run_analysis(
    repository: Path,
    output: Path,
    *,
    master_seed: int,
) -> None:
    subprocess.run(
        [
            sys.executable,
            str(repository / "scripts/run_phase0_multilobule_selection.py"),
            "--analysis-only",
            "--seed",
            str(master_seed),
            "--output",
            str(output),
        ],
        cwd=repository,
        check=True,
    )
    subprocess.run(
        [
            sys.executable,
            str(repository / "scripts/build_phase0_multilobule_selection_report.py"),
            "--output",
            str(output),
        ],
        cwd=repository,
        check=True,
    )


def _portable_files(output: Path) -> list[Path]:
    exact_names = {
        "manifest.json",
        "hpc-stage-manifest.json",
        "completion.json",
        "smoke-assessment.json",
        "conditions.csv",
        "condition-summary.csv",
        "host-summary.csv",
        "terminal-summary.csv",
        "terminal-pairwise.csv",
        "phase0-multilobule-selection-report.md",
        "phase0-multilobule-selection-report.html",
        "phase0-multilobule-selection-biologist-report.md",
        "phase0-multilobule-selection-biologist-report.html",
    }
    result = [path for path in output.iterdir() if path.name in exact_names]
    result.extend(sorted(output.glob("phase0-multilobule-selection-*.png")))
    result.extend(sorted(output.glob("phase0-multilobule-selection-*.svg")))
    return sorted(set(result))


def _sync_portable(
    repository: Path,
    output: Path,
    *,
    smoke: bool,
) -> Path:
    portable = _portable_output(repository, smoke=smoke)
    portable.mkdir(parents=True, exist_ok=True)
    copied: list[str] = []
    for source in _portable_files(output):
        shutil.copy2(source, portable / source.name)
        copied.append(source.name)
    release = {
        "created_utc": _utc_now(),
        "raw_output": str(output),
        "portable_output": str(portable),
        "copied_files": copied,
        "scratch_only": [
            "blocks/",
            "terminal-strain-counts.csv",
            "strain-occupancy.csv",
        ],
        "note": (
            "Exact per-strain counts, occupancy and restartable blocks remain in "
            "HPC scratch to avoid duplicating the largest files."
        ),
    }
    _atomic_json(portable / "portable-release.json", release)
    _atomic_json(output / "portable-release.json", release)
    return portable


def _write_completion(
    output: Path,
    audit: dict[str, Any],
    *,
    portable: Path,
) -> Path:
    record = {
        "complete": True,
        "completed_utc": _utc_now(),
        "experiment_id": EXPERIMENT_ID,
        "terminal_lobules": TERMINAL_LOBULES,
        "hosts_per_condition": HOSTS_PER_CONDITION,
        "condition_count": len(design_conditions()),
        "host_condition_records": len(design_conditions()) * HOSTS_PER_CONDITION,
        "seed_blocks": list(SEED_BLOCKS),
        "replicates_per_block": REPLICATES_PER_BLOCK,
        "completed_blocks": audit["completed_blocks"],
        "output_bytes_before_reports": audit["output_bytes"],
        "portable_output": str(portable),
    }
    path = output / "completion.json"
    _atomic_json(path, record)
    shutil.copy2(path, portable / path.name)
    return path


def _smoke_assessment(scratch: Path) -> dict[str, Any]:
    output = _smoke_output(scratch)
    audit = _audit_blocks(
        output,
        repetitions=SMOKE_REPLICATES,
        terminal_lobules=SMOKE_TERMINAL_LOBULES,
        seed_blocks=(SMOKE_SEED_BLOCK,),
    )
    scaling = (HOSTS_PER_CONDITION / SMOKE_REPLICATES) * (
        TERMINAL_LOBULES / SMOKE_TERMINAL_LOBULES
    )
    total_smoke_seconds = sum(audit["runtime_seconds_by_block"].values())
    projected_compute_seconds = total_smoke_seconds * scaling
    projected_wall_seconds_at_eight = projected_compute_seconds / DEFAULT_JOBS
    projected_bytes = max(audit["output_bytes"] * scaling, 1)
    free_gib = _free_gib(scratch)
    storage_required_gib = max(MINIMUM_FREE_GIB, projected_bytes * 2 / 1024**3)
    issues = list(audit["issues"])
    if free_gib < storage_required_gib:
        issues.append(
            f"scratch has {free_gib:.1f} GiB free; require at least "
            f"{storage_required_gib:.1f} GiB"
        )
    result = {
        **audit,
        "passed": not issues,
        "issues": issues,
        "scaling_factor_smoke_to_full": scaling,
        "projected_compute_seconds": projected_compute_seconds,
        "projected_wall_seconds_at_8_jobs": projected_wall_seconds_at_eight,
        "projected_output_gib": projected_bytes / 1024**3,
        "free_scratch_gib": free_gib,
        "minimum_free_scratch_gib": storage_required_gib,
        "memory_note": (
            "The 940XA has 1.5 TiB RAM. The full launch uses four 16-host waves "
            "rather than holding all 64 hosts per condition in one process."
        ),
    }
    _atomic_json(output / "smoke-assessment.json", result)
    return result


def _print_design(output: Path, scratch: Path, jobs: int) -> None:
    print(f"Experiment: {EXPERIMENT_ID}")
    print(f"Conditions: {len(design_conditions())}")
    print(f"Sampled terminal lobules per host: {TERMINAL_LOBULES}")
    print(f"Hosts per condition: {HOSTS_PER_CONDITION}")
    print(
        f"Restart units: {len(SEED_BLOCKS)} seed blocks × "
        f"{REPLICATES_PER_BLOCK} hosts = {HOSTS_PER_CONDITION} hosts/condition"
    )
    print(f"Expected restartable blocks: {len(design_conditions()) * len(SEED_BLOCKS)}")
    print(f"Concurrent condition blocks: {jobs}")
    print(f"Scratch root: {scratch}")
    print(f"Raw output: {output}")
    print("Neutral/selected pairs use identical sampled lobule topologies.")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Prepare, smoke-test, run, audit and report the complete 32-lobule "
            "by 64-host Phase 0 experiment on the 940XA server."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--repository",
        type=Path,
        default=Path(__file__).resolve().parents[1],
    )
    parser.add_argument(
        "--scratch-root",
        type=Path,
        help="Override the scratch path in layout.local.json.",
    )
    parser.add_argument("--jobs", type=int, default=DEFAULT_JOBS)
    parser.add_argument("--seed", type=int, default=DEFAULT_MASTER_SEED)
    parser.add_argument(
        "--allow-dirty-source",
        action="store_true",
        help="Development escape hatch; never use for a frozen scientific run.",
    )
    parser.add_argument(
        "--skip-smoke-gate",
        action="store_true",
        help="Bypass the required HPC smoke assessment after manual review.",
    )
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
    scratch = _scratch_root(repository, args.scratch_root)
    output = _full_output(scratch)
    if args.jobs < 1:
        raise SystemExit("--jobs must be positive")
    if args.dry_run:
        _print_design(output, scratch, args.jobs)
        return 0

    if args.check_smoke:
        assessment = _smoke_assessment(scratch)
        _sync_portable(repository, _smoke_output(scratch), smoke=True)
        print(json.dumps(assessment, indent=2, sort_keys=True))
        return 0 if assessment["passed"] else 2

    if args.audit_only:
        audit = _audit_blocks(
            output,
            repetitions=REPLICATES_PER_BLOCK,
            terminal_lobules=TERMINAL_LOBULES,
            seed_blocks=SEED_BLOCKS,
        )
        print(json.dumps(audit, indent=2, sort_keys=True))
        return 0 if audit["passed"] else 2

    if args.report_only:
        audit = _audit_blocks(
            output,
            repetitions=REPLICATES_PER_BLOCK,
            terminal_lobules=TERMINAL_LOBULES,
            seed_blocks=SEED_BLOCKS,
        )
        if not audit["passed"]:
            print(json.dumps(audit, indent=2, sort_keys=True))
            raise SystemExit("report gate failed: full blocks are incomplete")
        _run_analysis(repository, output, master_seed=args.seed)
        portable = _sync_portable(repository, output, smoke=False)
        completion = _write_completion(output, audit, portable=portable)
        _sync_portable(repository, output, smoke=False)
        print(f"Report complete: {portable}")
        print(completion)
        return 0

    _require_clean_source(repository, args.allow_dirty_source)

    if args.smoke_only:
        smoke_output = _smoke_output(scratch)
        _prepare_stage(
            repository,
            smoke_output,
            terminal_lobules=SMOKE_TERMINAL_LOBULES,
            hosts_per_condition=SMOKE_REPLICATES,
            replicates_per_block=SMOKE_REPLICATES,
            seed_blocks=(SMOKE_SEED_BLOCK,),
            master_seed=args.seed,
        )
        with _exclusive_lock(smoke_output):
            run_multilobule_blocks(
                smoke_output,
                design_conditions(),
                repetitions=SMOKE_REPLICATES,
                terminal_lobules=SMOKE_TERMINAL_LOBULES,
                master_seed=args.seed,
                seed_block=SMOKE_SEED_BLOCK,
                jobs=min(args.jobs, len(design_conditions())),
                resume=True,
            )
            _run_analysis(repository, smoke_output, master_seed=args.seed)
            portable = _sync_portable(repository, smoke_output, smoke=True)
        print(f"HPC smoke run complete: {smoke_output}")
        print(f"Portable smoke report: {portable}")
        print("Next: repeat the launcher with --check-smoke.")
        return 0

    _prepare_stage(
        repository,
        output,
        terminal_lobules=TERMINAL_LOBULES,
        hosts_per_condition=HOSTS_PER_CONDITION,
        replicates_per_block=REPLICATES_PER_BLOCK,
        seed_blocks=SEED_BLOCKS,
        master_seed=args.seed,
    )
    if args.prepare_only:
        _print_design(output, scratch, args.jobs)
        print("Prepared manifests and output directories; no simulation was run.")
        return 0

    if not args.skip_smoke_gate:
        assessment_path = _smoke_output(scratch) / "smoke-assessment.json"
        if not assessment_path.is_file():
            raise SystemExit(
                "HPC smoke gate is missing. Run --smoke-only and --check-smoke first."
            )
        assessment = json.loads(assessment_path.read_text(encoding="utf-8"))
        if assessment.get("passed") is not True:
            raise SystemExit("HPC smoke assessment did not pass")
    free_gib = _free_gib(scratch)
    if free_gib < MINIMUM_FREE_GIB:
        raise SystemExit(
            f"scratch has only {free_gib:.1f} GiB free; require "
            f"{MINIMUM_FREE_GIB:.1f} GiB"
        )

    with _exclusive_lock(output):
        for seed_block in SEED_BLOCKS:
            print(
                f"Starting seed block {seed_block + 1}/{len(SEED_BLOCKS)} "
                f"({REPLICATES_PER_BLOCK} hosts per condition).",
                flush=True,
            )
            run_multilobule_blocks(
                output,
                design_conditions(),
                repetitions=REPLICATES_PER_BLOCK,
                terminal_lobules=TERMINAL_LOBULES,
                master_seed=args.seed,
                seed_block=seed_block,
                jobs=min(args.jobs, len(design_conditions())),
                resume=True,
            )
        audit = _audit_blocks(
            output,
            repetitions=REPLICATES_PER_BLOCK,
            terminal_lobules=TERMINAL_LOBULES,
            seed_blocks=SEED_BLOCKS,
        )
        if not audit["passed"]:
            print(json.dumps(audit, indent=2, sort_keys=True))
            raise SystemExit("completion audit failed")
        _run_analysis(repository, output, master_seed=args.seed)
        portable = _sync_portable(repository, output, smoke=False)
        completion = _write_completion(output, audit, portable=portable)
        _sync_portable(repository, output, smoke=False)
    print(f"Complete experiment: {output}")
    print(f"Portable report and derived tables: {portable}")
    print(completion)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
