#!/usr/bin/env python3
"""Add 64 independent hosts to the complete multi-lobule HPC experiment."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from typing import Any

import run_phase0_multilobule_selection_hpc as base

from trophosome.phase0_multilobule_selection import (
    design_conditions,
    run_multilobule_blocks,
)
from trophosome.phase0_recurrent_selection import DEFAULT_MASTER_SEED

EXPERIMENT_ID = "phase0-multilobule-selection-q32-h128-extension"
EXTENSION_SEED_BLOCKS = (4, 5, 6, 7)
COMBINED_SEED_BLOCKS = base.SEED_BLOCKS + EXTENSION_SEED_BLOCKS
EXTENSION_HOSTS_PER_CONDITION = (
    len(EXTENSION_SEED_BLOCKS) * base.REPLICATES_PER_BLOCK
)
COMBINED_HOSTS_PER_CONDITION = (
    len(COMBINED_SEED_BLOCKS) * base.REPLICATES_PER_BLOCK
)
EXTENSION_MANIFEST = "hpc-extension-manifest.json"

SOURCE_PATHS = (
    *base.STAGE_PATHS,
    "scripts/run_phase0_multilobule_selection_extension_hpc.py",
    "scripts/hpc/launch_phase0_multilobule_selection_extension.sh",
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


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
        raise RuntimeError("could not inspect the extension-source Git status")
    status = process.stdout.strip()
    if status and not allow_dirty:
        raise RuntimeError(
            "maintained extension sources are not clean:\n"
            f"{status}\nCommit the extension before running it on the HPC."
        )


def _base_stage_issues(
    repository: Path, output: Path, *, master_seed: int
) -> list[str]:
    issues: list[str] = []
    stage_manifest = output / "hpc-stage-manifest.json"
    if not stage_manifest.is_file():
        return [
            "the original 64-host stage manifest is missing; complete the first "
            "experiment before preparing its extension"
        ]
    observed = json.loads(stage_manifest.read_text(encoding="utf-8"))
    expected = {
        "experiment_id": base.EXPERIMENT_ID,
        "terminal_lobules": base.TERMINAL_LOBULES,
        "hosts_per_condition": base.HOSTS_PER_CONDITION,
        "replicates_per_block": base.REPLICATES_PER_BLOCK,
        "seed_blocks": list(base.SEED_BLOCKS),
        "master_seed": master_seed,
    }
    for key, value in expected.items():
        if observed.get(key) != value:
            issues.append(
                f"original stage manifest {key} differs: "
                f"observed={observed.get(key)!r}, expected={value!r}"
            )
    current_fingerprint, _files = base._model_fingerprint(repository)
    if observed.get("model_sha256") != current_fingerprint:
        issues.append(
            "the committed model fingerprint differs from the original stage; "
            "use the original frozen revision or explicitly migrate the stage"
        )
    audit = base._audit_blocks(
        output,
        repetitions=base.REPLICATES_PER_BLOCK,
        terminal_lobules=base.TERMINAL_LOBULES,
        seed_blocks=base.SEED_BLOCKS,
    )
    issues.extend(audit["issues"])
    return issues


def _extension_record(
    repository: Path, output: Path, *, master_seed: int
) -> dict[str, Any]:
    model_fingerprint, model_files = base._model_fingerprint(repository)
    original_manifest = output / "hpc-stage-manifest.json"
    return {
        "experiment_id": EXPERIMENT_ID,
        "created_utc": base._utc_now(),
        "git_revision": base._git_revision(repository),
        "model_sha256": model_fingerprint,
        "model_files": model_files,
        "extension_launcher_sha256": _sha256(Path(__file__).resolve()),
        "original_stage_manifest_sha256": _sha256(original_manifest),
        "raw_output": str(output),
        "condition_count": len(design_conditions()),
        "terminal_lobules": base.TERMINAL_LOBULES,
        "replicates_per_block": base.REPLICATES_PER_BLOCK,
        "extension_seed_blocks": list(EXTENSION_SEED_BLOCKS),
        "combined_seed_blocks": list(COMBINED_SEED_BLOCKS),
        "extension_hosts_per_condition": EXTENSION_HOSTS_PER_CONDITION,
        "combined_hosts_per_condition": COMBINED_HOSTS_PER_CONDITION,
        "master_seed": master_seed,
        "expected_extension_blocks": (
            len(design_conditions()) * len(EXTENSION_SEED_BLOCKS)
        ),
        "expected_combined_blocks": (
            len(design_conditions()) * len(COMBINED_SEED_BLOCKS)
        ),
        "neutral_selected_topology_pairing": True,
    }


def _prepare_extension(
    repository: Path, output: Path, *, master_seed: int
) -> dict[str, Any]:
    issues = _base_stage_issues(repository, output, master_seed=master_seed)
    if issues:
        raise RuntimeError("original stage gate failed:\n  " + "\n  ".join(issues))
    expected = _extension_record(repository, output, master_seed=master_seed)
    path = output / EXTENSION_MANIFEST
    if path.is_file():
        observed = json.loads(path.read_text(encoding="utf-8"))
        stable_keys = tuple(key for key in expected if key != "created_utc")
        differences = [
            key for key in stable_keys if observed.get(key) != expected.get(key)
        ]
        if differences:
            raise RuntimeError(
                "existing extension manifest differs: " + ", ".join(differences)
            )
        return observed
    base._atomic_json(path, expected)
    return expected


def _audit(output: Path) -> dict[str, Any]:
    extension = base._audit_blocks(
        output,
        repetitions=base.REPLICATES_PER_BLOCK,
        terminal_lobules=base.TERMINAL_LOBULES,
        seed_blocks=EXTENSION_SEED_BLOCKS,
    )
    combined = base._audit_blocks(
        output,
        repetitions=base.REPLICATES_PER_BLOCK,
        terminal_lobules=base.TERMINAL_LOBULES,
        seed_blocks=COMBINED_SEED_BLOCKS,
    )
    return {
        "passed": extension["passed"] and combined["passed"],
        "extension": extension,
        "combined": combined,
    }


def _write_completion(
    output: Path, audit: dict[str, Any], *, portable: Path
) -> Path:
    record = {
        "complete": True,
        "completed_utc": base._utc_now(),
        "experiment_id": EXPERIMENT_ID,
        "extends_experiment_id": base.EXPERIMENT_ID,
        "terminal_lobules": base.TERMINAL_LOBULES,
        "hosts_per_condition": COMBINED_HOSTS_PER_CONDITION,
        "new_hosts_per_condition": EXTENSION_HOSTS_PER_CONDITION,
        "condition_count": len(design_conditions()),
        "host_condition_records": (
            len(design_conditions()) * COMBINED_HOSTS_PER_CONDITION
        ),
        "extension_seed_blocks": list(EXTENSION_SEED_BLOCKS),
        "combined_seed_blocks": list(COMBINED_SEED_BLOCKS),
        "replicates_per_block": base.REPLICATES_PER_BLOCK,
        "completed_blocks": audit["combined"]["completed_blocks"],
        "portable_output": str(portable),
    }
    path = output / "completion.json"
    base._atomic_json(path, record)
    shutil.copy2(path, portable / path.name)
    extension_manifest = output / EXTENSION_MANIFEST
    shutil.copy2(extension_manifest, portable / extension_manifest.name)
    return path


def _report(repository: Path, output: Path, *, master_seed: int) -> tuple[Path, Path]:
    audit = _audit(output)
    if not audit["passed"]:
        print(json.dumps(audit, indent=2, sort_keys=True))
        raise RuntimeError("combined 128-host report gate failed")
    base._run_analysis(repository, output, master_seed=master_seed)
    portable = base._sync_portable(repository, output, smoke=False)
    completion = _write_completion(output, audit, portable=portable)
    base._sync_portable(repository, output, smoke=False)
    shutil.copy2(output / EXTENSION_MANIFEST, portable / EXTENSION_MANIFEST)
    return portable, completion


def _print_design(output: Path, scratch: Path, jobs: int) -> None:
    print(f"Experiment: {EXPERIMENT_ID}")
    print(f"Lobulated conditions: {len(design_conditions())}")
    print(f"Sampled terminal lobules per host: {base.TERMINAL_LOBULES}")
    print(
        f"New independent hosts per condition: {EXTENSION_HOSTS_PER_CONDITION} "
        f"in seed blocks {EXTENSION_SEED_BLOCKS}"
    )
    print(f"Combined hosts per condition: {COMBINED_HOSTS_PER_CONDITION}")
    print(
        "Expected new/combined restartable blocks: "
        f"{len(design_conditions()) * len(EXTENSION_SEED_BLOCKS)}/"
        f"{len(design_conditions()) * len(COMBINED_SEED_BLOCKS)}"
    )
    print(f"Concurrent condition blocks: {jobs}")
    print(f"Scratch root: {scratch}")
    print(f"Shared raw output: {output}")
    print("The original 64 hosts are retained; no existing block is overwritten.")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Add four independent 16-host seed blocks to the complete Phase 0 "
            "multi-lobule experiment, increasing every condition from 64 to 128 "
            "hosts."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--repository", type=Path, default=Path(__file__).resolve().parents[1]
    )
    parser.add_argument("--scratch-root", type=Path)
    parser.add_argument("--jobs", type=int, default=base.DEFAULT_JOBS)
    parser.add_argument("--seed", type=int, default=DEFAULT_MASTER_SEED)
    parser.add_argument("--allow-dirty-source", action="store_true")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--prepare-only", action="store_true")
    modes.add_argument("--dry-run", action="store_true")
    modes.add_argument("--audit-only", action="store_true")
    modes.add_argument("--report-only", action="store_true")
    return parser


def main() -> int:
    args = _parser().parse_args()
    repository = args.repository.expanduser().resolve()
    scratch = base._scratch_root(repository, args.scratch_root)
    output = base._full_output(scratch)
    if args.jobs < 1:
        raise SystemExit("--jobs must be positive")
    if args.dry_run:
        _print_design(output, scratch, args.jobs)
        return 0
    if args.audit_only:
        audit = _audit(output)
        print(json.dumps(audit, indent=2, sort_keys=True))
        return 0 if audit["passed"] else 2
    if args.report_only:
        portable, completion = _report(
            repository, output, master_seed=args.seed
        )
        print(f"Combined report complete: {portable}")
        print(completion)
        return 0

    _require_clean_source(repository, args.allow_dirty_source)
    _prepare_extension(repository, output, master_seed=args.seed)
    if args.prepare_only:
        _print_design(output, scratch, args.jobs)
        print("Prepared the extension manifest; no simulation was run.")
        return 0
    free_gib = base._free_gib(scratch)
    if free_gib < base.MINIMUM_FREE_GIB:
        raise SystemExit(
            f"scratch has only {free_gib:.1f} GiB free; require at least "
            f"{base.MINIMUM_FREE_GIB:.1f} GiB"
        )

    with base._exclusive_lock(output):
        for ordinal, seed_block in enumerate(EXTENSION_SEED_BLOCKS, start=1):
            print(
                f"Starting extension seed block {ordinal}/"
                f"{len(EXTENSION_SEED_BLOCKS)} (sb{seed_block:04d}; "
                f"{base.REPLICATES_PER_BLOCK} new hosts per condition).",
                flush=True,
            )
            run_multilobule_blocks(
                output,
                design_conditions(),
                repetitions=base.REPLICATES_PER_BLOCK,
                terminal_lobules=base.TERMINAL_LOBULES,
                master_seed=args.seed,
                seed_block=seed_block,
                jobs=min(args.jobs, len(design_conditions())),
                resume=True,
            )
        audit = _audit(output)
        if not audit["passed"]:
            print(json.dumps(audit, indent=2, sort_keys=True))
            raise RuntimeError("extension completion audit failed")
        portable, completion = _report(
            repository, output, master_seed=args.seed
        )
    print(f"Combined 128-host experiment: {output}")
    print(f"Updated portable report: {portable}")
    print(completion)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
