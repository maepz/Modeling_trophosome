#!/usr/bin/env python3
"""Extend the q=32 multi-lobule experiment from 128 to 256 hosts."""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from pathlib import Path
from typing import Any

import run_phase0_multilobule_selection_extension_hpc as prior
import run_phase0_multilobule_selection_hpc as base

from trophosome.phase0_multilobule_selection import (
    design_conditions,
    run_multilobule_blocks,
)
from trophosome.phase0_recurrent_selection import DEFAULT_MASTER_SEED

EXPERIMENT_ID = "phase0-multilobule-selection-q32-h256-extension"
EXTENDS_EXPERIMENT_ID = prior.EXPERIMENT_ID
HOST_EXTENSION_SEED_BLOCKS = tuple(range(8, 16))
COMBINED_SEED_BLOCKS = prior.COMBINED_SEED_BLOCKS + HOST_EXTENSION_SEED_BLOCKS
HOST_EXTENSION_HOSTS_PER_CONDITION = (
    len(HOST_EXTENSION_SEED_BLOCKS) * base.REPLICATES_PER_BLOCK
)
COMBINED_HOSTS_PER_CONDITION = len(COMBINED_SEED_BLOCKS) * base.REPLICATES_PER_BLOCK
HOST_EXTENSION_MANIFEST = "hpc-host-extension-manifest.json"
PRIOR_COMPLETION_ARCHIVE = "hpc-h128-completion.json"

SOURCE_PATHS = (
    *prior.SOURCE_PATHS,
    "scripts/run_phase0_multilobule_selection_host_extension_hpc.py",
    "scripts/hpc/launch_phase0_multilobule_selection_host_extension.sh",
)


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
        raise RuntimeError("could not inspect the host-extension source status")
    status = process.stdout.strip()
    if status and not allow_dirty:
        raise RuntimeError(
            "maintained host-extension sources are not clean:\n"
            f"{status}\nCommit the host extension before running it on the HPC."
        )


def _prior_completion(output: Path) -> Path:
    archived = output / PRIOR_COMPLETION_ARCHIVE
    if archived.is_file():
        return archived
    return output / "completion.json"


def _prior_stage_issues(
    repository: Path, output: Path, *, master_seed: int
) -> list[str]:
    issues = prior._base_stage_issues(repository, output, master_seed=master_seed)
    manifest_path = output / prior.EXTENSION_MANIFEST
    if not manifest_path.is_file():
        issues.append(
            "the 128-host extension manifest is missing; finish and audit the "
            "128-host experiment before preparing this extension"
        )
    else:
        observed = json.loads(manifest_path.read_text(encoding="utf-8"))
        expected = {
            "experiment_id": prior.EXPERIMENT_ID,
            "terminal_lobules": base.TERMINAL_LOBULES,
            "replicates_per_block": base.REPLICATES_PER_BLOCK,
            "extension_seed_blocks": list(prior.EXTENSION_SEED_BLOCKS),
            "combined_seed_blocks": list(prior.COMBINED_SEED_BLOCKS),
            "extension_hosts_per_condition": prior.EXTENSION_HOSTS_PER_CONDITION,
            "combined_hosts_per_condition": prior.COMBINED_HOSTS_PER_CONDITION,
            "master_seed": master_seed,
            "neutral_selected_topology_pairing": True,
        }
        for key, value in expected.items():
            if observed.get(key) != value:
                issues.append(
                    f"128-host manifest {key} differs: "
                    f"observed={observed.get(key)!r}, expected={value!r}"
                )
        fingerprint, _files = base._model_fingerprint(repository)
        if observed.get("model_sha256") != fingerprint:
            issues.append(
                "the committed model fingerprint differs from the 128-host extension"
            )

    completion_path = _prior_completion(output)
    if not completion_path.is_file():
        issues.append(
            "the audited 128-host completion record is missing; run the "
            "128-host extension with --audit-only and --report-only first"
        )
    else:
        completion = json.loads(completion_path.read_text(encoding="utf-8"))
        expected_completion = {
            "complete": True,
            "experiment_id": prior.EXPERIMENT_ID,
            "terminal_lobules": base.TERMINAL_LOBULES,
            "hosts_per_condition": prior.COMBINED_HOSTS_PER_CONDITION,
            "combined_seed_blocks": list(prior.COMBINED_SEED_BLOCKS),
            "replicates_per_block": base.REPLICATES_PER_BLOCK,
            "completed_blocks": (
                len(design_conditions()) * len(prior.COMBINED_SEED_BLOCKS)
            ),
        }
        for key, value in expected_completion.items():
            if completion.get(key) != value:
                issues.append(
                    f"128-host completion {key} differs: "
                    f"observed={completion.get(key)!r}, expected={value!r}"
                )

    audit = base._audit_blocks(
        output,
        repetitions=base.REPLICATES_PER_BLOCK,
        terminal_lobules=base.TERMINAL_LOBULES,
        seed_blocks=prior.COMBINED_SEED_BLOCKS,
    )
    issues.extend(audit["issues"])
    return issues


def _archive_prior_completion(output: Path) -> Path:
    archive = output / PRIOR_COMPLETION_ARCHIVE
    if archive.is_file():
        return archive
    source = output / "completion.json"
    record = json.loads(source.read_text(encoding="utf-8"))
    base._atomic_json(archive, record)
    return archive


def _host_extension_record(
    repository: Path, output: Path, *, master_seed: int
) -> dict[str, Any]:
    model_fingerprint, model_files = base._model_fingerprint(repository)
    prior_manifest = output / prior.EXTENSION_MANIFEST
    prior_completion = output / PRIOR_COMPLETION_ARCHIVE
    return {
        "experiment_id": EXPERIMENT_ID,
        "extends_experiment_id": EXTENDS_EXPERIMENT_ID,
        "created_utc": base._utc_now(),
        "git_revision": base._git_revision(repository),
        "model_sha256": model_fingerprint,
        "model_files": model_files,
        "runner_sha256": base._sha256(Path(__file__).resolve()),
        "launcher_sha256": base._sha256(
            repository
            / "scripts/hpc/launch_phase0_multilobule_selection_host_extension.sh"
        ),
        "prior_extension_manifest_sha256": base._sha256(prior_manifest),
        "prior_completion_sha256": base._sha256(prior_completion),
        "raw_output": str(output),
        "condition_count": len(design_conditions()),
        "terminal_lobules": base.TERMINAL_LOBULES,
        "replicates_per_block": base.REPLICATES_PER_BLOCK,
        "host_extension_seed_blocks": list(HOST_EXTENSION_SEED_BLOCKS),
        "combined_seed_blocks": list(COMBINED_SEED_BLOCKS),
        "host_extension_hosts_per_condition": (HOST_EXTENSION_HOSTS_PER_CONDITION),
        "combined_hosts_per_condition": COMBINED_HOSTS_PER_CONDITION,
        "master_seed": master_seed,
        "expected_host_extension_blocks": (
            len(design_conditions()) * len(HOST_EXTENSION_SEED_BLOCKS)
        ),
        "expected_combined_blocks": (
            len(design_conditions()) * len(COMBINED_SEED_BLOCKS)
        ),
        "neutral_selected_topology_pairing": True,
    }


def _prepare_host_extension(
    repository: Path, output: Path, *, master_seed: int
) -> dict[str, Any]:
    issues = _prior_stage_issues(repository, output, master_seed=master_seed)
    if issues:
        raise RuntimeError(
            "128-host prerequisite gate failed:\n  " + "\n  ".join(issues)
        )
    _archive_prior_completion(output)
    expected = _host_extension_record(repository, output, master_seed=master_seed)
    path = output / HOST_EXTENSION_MANIFEST
    if path.is_file():
        observed = json.loads(path.read_text(encoding="utf-8"))
        stable_keys = tuple(key for key in expected if key != "created_utc")
        differences = [
            key for key in stable_keys if observed.get(key) != expected.get(key)
        ]
        if differences:
            raise RuntimeError(
                "existing host-extension manifest differs: " + ", ".join(differences)
            )
        return observed
    base._atomic_json(path, expected)
    return expected


def _audit(output: Path) -> dict[str, Any]:
    host_extension = base._audit_blocks(
        output,
        repetitions=base.REPLICATES_PER_BLOCK,
        terminal_lobules=base.TERMINAL_LOBULES,
        seed_blocks=HOST_EXTENSION_SEED_BLOCKS,
    )
    combined = base._audit_blocks(
        output,
        repetitions=base.REPLICATES_PER_BLOCK,
        terminal_lobules=base.TERMINAL_LOBULES,
        seed_blocks=COMBINED_SEED_BLOCKS,
    )
    return {
        "passed": host_extension["passed"] and combined["passed"],
        "host_extension": host_extension,
        "combined": combined,
    }


def _sync_provenance(output: Path, portable: Path) -> None:
    names = (
        prior.EXTENSION_MANIFEST,
        PRIOR_COMPLETION_ARCHIVE,
        HOST_EXTENSION_MANIFEST,
    )
    for name in names:
        shutil.copy2(output / name, portable / name)
    release_path = output / "portable-release.json"
    release = json.loads(release_path.read_text(encoding="utf-8"))
    release["copied_files"] = sorted(set(release["copied_files"]) | set(names))
    base._atomic_json(release_path, release)
    base._atomic_json(portable / release_path.name, release)


def _write_completion(output: Path, audit: dict[str, Any], *, portable: Path) -> Path:
    record = {
        "complete": True,
        "completed_utc": base._utc_now(),
        "experiment_id": EXPERIMENT_ID,
        "extends_experiment_id": EXTENDS_EXPERIMENT_ID,
        "terminal_lobules": base.TERMINAL_LOBULES,
        "hosts_per_condition": COMBINED_HOSTS_PER_CONDITION,
        "new_hosts_per_condition": HOST_EXTENSION_HOSTS_PER_CONDITION,
        "condition_count": len(design_conditions()),
        "host_condition_records": (
            len(design_conditions()) * COMBINED_HOSTS_PER_CONDITION
        ),
        "host_extension_seed_blocks": list(HOST_EXTENSION_SEED_BLOCKS),
        "combined_seed_blocks": list(COMBINED_SEED_BLOCKS),
        "replicates_per_block": base.REPLICATES_PER_BLOCK,
        "completed_blocks": audit["combined"]["completed_blocks"],
        "portable_output": str(portable),
    }
    path = output / "completion.json"
    base._atomic_json(path, record)
    shutil.copy2(path, portable / path.name)
    return path


def _report(repository: Path, output: Path, *, master_seed: int) -> tuple[Path, Path]:
    manifest = output / HOST_EXTENSION_MANIFEST
    if not manifest.is_file():
        raise RuntimeError(
            "host-extension manifest is missing; run --prepare-only first"
        )
    audit = _audit(output)
    if not audit["passed"]:
        print(json.dumps(audit, indent=2, sort_keys=True))
        raise RuntimeError("combined 256-host report gate failed")
    base._run_analysis(repository, output, master_seed=master_seed)
    portable = base._sync_portable(repository, output, smoke=False)
    completion = _write_completion(output, audit, portable=portable)
    base._sync_portable(repository, output, smoke=False)
    _sync_provenance(output, portable)
    return portable, completion


def _print_design(output: Path, scratch: Path, jobs: int) -> None:
    print(f"Experiment: {EXPERIMENT_ID}")
    print(f"Lobulated conditions: {len(design_conditions())}")
    print(f"Sampled terminal lobules per host: {base.TERMINAL_LOBULES}")
    print(
        "New independent hosts per condition: "
        f"{HOST_EXTENSION_HOSTS_PER_CONDITION} in seed blocks "
        f"{HOST_EXTENSION_SEED_BLOCKS}"
    )
    print(f"Combined hosts per condition: {COMBINED_HOSTS_PER_CONDITION}")
    print(
        "Expected new/combined restartable blocks: "
        f"{len(design_conditions()) * len(HOST_EXTENSION_SEED_BLOCKS)}/"
        f"{len(design_conditions()) * len(COMBINED_SEED_BLOCKS)}"
    )
    print(f"Concurrent condition blocks: {jobs}")
    print(f"Scratch root: {scratch}")
    print(f"Shared raw output: {output}")
    print("The existing 128 hosts are retained; no completed block is overwritten.")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Add eight independent 16-host seed blocks to the q=32 Phase 0 "
            "multi-lobule experiment, increasing every condition from 128 to "
            "256 hosts."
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
        portable, completion = _report(repository, output, master_seed=args.seed)
        print(f"Combined report complete: {portable}")
        print(completion)
        return 0

    _require_clean_source(repository, args.allow_dirty_source)
    _prepare_host_extension(repository, output, master_seed=args.seed)
    if args.prepare_only:
        _print_design(output, scratch, args.jobs)
        print("Prepared the host-extension manifest; no simulation was run.")
        return 0
    free_gib = base._free_gib(scratch)
    if free_gib < base.MINIMUM_FREE_GIB:
        raise SystemExit(
            f"scratch has only {free_gib:.1f} GiB free; require at least "
            f"{base.MINIMUM_FREE_GIB:.1f} GiB"
        )

    with base._exclusive_lock(output):
        for ordinal, seed_block in enumerate(HOST_EXTENSION_SEED_BLOCKS, start=1):
            print(
                f"Starting host-extension seed block {ordinal}/"
                f"{len(HOST_EXTENSION_SEED_BLOCKS)} "
                f"(sb{seed_block:04d}; {base.REPLICATES_PER_BLOCK} new hosts "
                "per condition).",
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
            raise RuntimeError("host-extension completion audit failed")
        portable, completion = _report(repository, output, master_seed=args.seed)
    print(f"Combined 256-host experiment: {output}")
    print(f"Updated portable report: {portable}")
    print(completion)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
