#!/usr/bin/env python3
"""Inventory and conservatively remove reproducible trophosome scratch data."""

from __future__ import annotations

import argparse
import csv
import fcntl
import json
import os
import shutil
import subprocess
import sys
import tempfile
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path, PurePosixPath
from typing import Any

CONFIRMATION = "DELETE-TROPHOSOME-SCRATCH"
CURRENT_STAGE = "p00-phase0-selection/s02-multilobule-selection-q32-h64"


@dataclass(frozen=True)
class StageSpec:
    relative_path: str
    manifest: str
    evidence: tuple[str, ...]
    description: str


STAGES = (
    StageSpec(
        "p01-neutral-feedback/s01-pilot",
        "experiments/work/trophosome/p01-neutral-feedback/manifests/"
        "phase1-first-pilot-runs.tsv",
        (
            "experiments/work/trophosome/p01-neutral-feedback/analysis/"
            "s01-pilot-derived/analysis-summary.json",
        ),
        "legacy no-migration first pilot",
    ),
    StageSpec(
        "p01-neutral-feedback/s01-pilot-v210-m010",
        "experiments/work/trophosome/p01-neutral-feedback/manifests/"
        "phase1-first-pilot-v210-m010-runs.tsv",
        (
            "experiments/work/trophosome/p01-neutral-feedback/analysis/"
            "s01-pilot-v210-m010-derived/analysis-audit.json",
            "experiments/work/trophosome/p01-neutral-feedback/analysis/"
            "s01-pilot-v210-m010-derived/report-completion.json",
        ),
        "model-2.1 first pilot",
    ),
    StageSpec(
        "p01-neutral-feedback/s02-equilibrium-precision-v210-m010-g250",
        "experiments/work/trophosome/p01-neutral-feedback/manifests/"
        "phase1-second-pilot-v210-m010-g250-runs.tsv",
        (
            "experiments/work/trophosome/p01-neutral-feedback/analysis/"
            "s02-equilibrium-precision-v210-m010-g250-derived/analysis-audit.json",
            "experiments/work/trophosome/p01-neutral-feedback/analysis/"
            "s02-equilibrium-precision-v210-m010-g250-derived/"
            "report-completion.json",
        ),
        "Phase 1 equilibrium/precision pilot",
    ),
    StageSpec(
        "p01-neutral-feedback/s03-parameter-map-wave1-v210-m010-g100",
        "experiments/work/trophosome/p01-neutral-feedback/manifests/"
        "phase1-stage3-wave1-v210-m010-g100-runs.tsv",
        (
            "experiments/work/trophosome/p01-neutral-feedback/analysis/"
            "s03-parameter-map-wave1-v210-m010-g100-derived/analysis-audit.json",
            "experiments/work/trophosome/p01-neutral-feedback/analysis/"
            "s03-parameter-map-wave1-v210-m010-g100-derived/"
            "report-completion.json",
        ),
        "Phase 1 parameter-map Wave 1",
    ),
    StageSpec(
        "p01-neutral-feedback/s03-parameter-map-wave2-v210-adaptive-g1000",
        "experiments/work/trophosome/p01-neutral-feedback/manifests/"
        "phase1-stage3-wave2-v210-adaptive-g1000-runs.tsv",
        (
            "experiments/work/trophosome/p01-neutral-feedback/analysis/"
            "s03-parameter-map-wave2-v210-adaptive-g1000-derived/"
            "analysis-audit-g100.json",
            "experiments/work/trophosome/p01-neutral-feedback/analysis/"
            "s03-parameter-map-wave2-v210-adaptive-g1000-derived/"
            "passage100-report-completion.json",
        ),
        "Phase 1 parameter-map Wave 2",
    ),
    StageSpec(
        "p01-neutral-feedback/s03-parameter-map-wave3-v210-bridge-g100",
        "experiments/work/trophosome/p01-neutral-feedback/manifests/"
        "phase1-stage3-wave3-v210-bridge-g100-runs.tsv",
        (
            "experiments/work/trophosome/p01-neutral-feedback/analysis/"
            "s03-parameter-map-community-wave3-g100-derived/"
            "community-input-audit-g100.json",
        ),
        "Phase 1 bridge Wave 3",
    ),
)

STAGE_BY_PATH = {stage.relative_path: stage for stage in STAGES}
DISPOSABLE_PATHS = (
    "p00-phase0-selection/s02-multilobule-selection-smoke-q4-h2",
    "p00-phase0-selection/s03-lobule-saturation-smoke-q128-h1",
    "_failed-attempts",
    "staging",
)
KNOWN_PHASES = ("p00-phase0-selection", "p01-neutral-feedback")


def _utc_now() -> str:
    return datetime.now(UTC).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def _stamp() -> str:
    return datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")


def _repository_default() -> Path:
    return Path(__file__).resolve().parents[2]


def _scratch_root(repository: Path, explicit: Path | None) -> Path:
    if explicit is None:
        layout = repository / "experiments/work/trophosome/layout.local.json"
        if not layout.is_file():
            raise RuntimeError(
                "machine-local layout.local.json is missing; pass --scratch-root "
                "or initialize the HPC layout first"
            )
        explicit = Path(json.loads(layout.read_text(encoding="utf-8"))["scratch"])
    root = explicit.expanduser()
    if not root.is_absolute():
        raise RuntimeError("scratch root must be an absolute path")
    if not root.is_dir():
        raise RuntimeError(f"scratch root does not exist: {root}")
    if root.is_symlink():
        raise RuntimeError("scratch root must not itself be a symbolic link")
    resolved = root.resolve()
    if resolved == Path(resolved.anchor) or len(resolved.parts) < 4:
        raise RuntimeError(f"refusing unsafe broad scratch root: {resolved}")
    return resolved


def _safe_relative(value: str) -> str:
    path = PurePosixPath(value)
    if path.is_absolute() or not path.parts or ".." in path.parts:
        raise ValueError(f"unsafe relative scratch path: {value!r}")
    return path.as_posix()


def _candidate(root: Path, relative: str) -> Path:
    relative = _safe_relative(relative)
    path = root.joinpath(*PurePosixPath(relative).parts)
    if not path.resolve(strict=False).is_relative_to(root):
        raise RuntimeError(f"candidate escapes scratch root: {relative}")
    if path.is_symlink():
        raise RuntimeError(f"refusing symbolic-link cleanup candidate: {path}")
    return path


def _size_kib(path: Path) -> int:
    process = subprocess.run(
        ["du", "-sk", str(path)], check=False, capture_output=True, text=True
    )
    if process.returncode == 0 and process.stdout.split():
        return int(process.stdout.split()[0])
    total = 0
    for directory, _names, files in os.walk(path, followlinks=False):
        for name in files:
            candidate = Path(directory) / name
            try:
                total += candidate.lstat().st_size
            except FileNotFoundError:
                continue
    return (total + 1023) // 1024


def _human_kib(kib: int | None) -> str:
    if kib is None:
        return "not measured"
    value = float(kib)
    units = ("KiB", "MiB", "GiB", "TiB")
    for unit in units:
        if value < 1024 or unit == units[-1]:
            return f"{value:.1f} {unit}"
        value /= 1024
    raise AssertionError("unreachable")


def _manifest_status(
    repository: Path, scratch: Path, spec: StageSpec
) -> dict[str, Any]:
    manifest = repository / spec.manifest
    if not manifest.is_file():
        return {
            "expected_runs": None,
            "completed_runs": None,
            "manifest_present": False,
            "evidence_present": False,
            "ready_for_removal": False,
        }
    with manifest.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    selected = [
        row
        for row in rows
        if row.get("scratch_relative_path", "").startswith(spec.relative_path + "/")
    ]
    completed = sum(
        (scratch / row["scratch_relative_path"] / "completion.json").is_file()
        for row in selected
    )
    evidence = all((repository / path).is_file() for path in spec.evidence)
    expected = len(selected)
    return {
        "expected_runs": expected,
        "completed_runs": completed,
        "manifest_present": True,
        "evidence_present": evidence,
        "ready_for_removal": bool(expected and completed == expected and evidence),
    }


def _inventory(
    repository: Path, scratch: Path, *, measure_size: bool
) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    recognized: set[str] = set()
    for relative in DISPOSABLE_PATHS:
        path = _candidate(scratch, relative)
        recognized.add(relative)
        if path.exists():
            records.append(
                {
                    "category": "disposable",
                    "relative_path": relative,
                    "size_kib": _size_kib(path) if measure_size else None,
                    "status": "safe cleanup candidate",
                }
            )
    for spec in STAGES:
        relative = spec.relative_path
        path = _candidate(scratch, relative)
        recognized.add(relative)
        if path.exists():
            status = _manifest_status(repository, scratch, spec)
            completed = status["completed_runs"]
            expected = status["expected_runs"]
            state = (
                f"{completed}/{expected} completion markers; "
                f"portable evidence={'yes' if status['evidence_present'] else 'no'}"
            )
            records.append(
                {
                    "category": (
                        "completed stage"
                        if status["ready_for_removal"]
                        else "stage"
                    ),
                    "relative_path": relative,
                    "size_kib": _size_kib(path) if measure_size else None,
                    "status": state,
                    **status,
                }
            )
    protected = _candidate(scratch, CURRENT_STAGE)
    recognized.add(CURRENT_STAGE)
    if protected.exists():
        records.append(
            {
                "category": "protected current stage",
                "relative_path": CURRENT_STAGE,
                "size_kib": _size_kib(protected) if measure_size else None,
                "status": "never selected by this cleanup tool",
            }
        )
    metadata_names = {
        ".cleanup.lock",
        ".cleanup-quarantine",
        "cleanup-history",
        "_launch-locks",
    }
    for parent_name in KNOWN_PHASES:
        parent = scratch / parent_name
        if not parent.is_dir():
            continue
        for child in sorted(parent.iterdir()):
            relative = f"{parent_name}/{child.name}"
            if relative in recognized:
                continue
            records.append(
                {
                    "category": "unclassified; retained",
                    "relative_path": relative,
                    "size_kib": _size_kib(child) if measure_size else None,
                    "status": "not removable without updating the cleanup allow-list",
                }
            )
    for child in sorted(scratch.iterdir()):
        if child.name in metadata_names or child.name in KNOWN_PHASES:
            continue
        if child.name in recognized:
            continue
        records.append(
            {
                "category": "unclassified; retained",
                "relative_path": child.name,
                "size_kib": _size_kib(child) if measure_size else None,
                "status": "not removable without updating the cleanup allow-list",
            }
        )
    records.sort(key=lambda item: (item["category"], item["relative_path"]))
    return records


def _print_records(records: list[dict[str, Any]]) -> None:
    if not records:
        print("No generated scratch directories were found.")
        return
    print(f"{'CATEGORY':<24} {'SIZE':>12}  PATH")
    print(f"{'-' * 24} {'-' * 12}  {'-' * 48}")
    for record in records:
        print(
            f"{record['category']:<24} "
            f"{_human_kib(record.get('size_kib')):>12}  "
            f"{record['relative_path']}"
        )
        print(f"{'':<39}  {record['status']}")


def _selected_paths(
    scratch: Path, *, disposable: bool, stages: list[str]
) -> list[tuple[str, Path, str]]:
    selected: list[tuple[str, Path, str]] = []
    if disposable:
        for relative in DISPOSABLE_PATHS:
            path = _candidate(scratch, relative)
            if path.exists():
                selected.append((relative, path, "disposable"))
    for relative in stages:
        relative = _safe_relative(relative)
        if relative == CURRENT_STAGE:
            raise RuntimeError(
                "the new 32-lobule x 64-host stage is protected from cleanup"
            )
        if relative not in STAGE_BY_PATH:
            allowed = "\n  ".join(sorted(STAGE_BY_PATH))
            raise RuntimeError(
                f"stage is not in the reviewed allow-list: {relative}\n"
                f"Allowed previous stages:\n  {allowed}"
            )
        path = _candidate(scratch, relative)
        if path.exists():
            selected.append((relative, path, "whole scientific stage"))
    deduplicated: dict[str, tuple[str, Path, str]] = {}
    for item in selected:
        deduplicated[item[0]] = item
    return [deduplicated[key] for key in sorted(deduplicated)]


def _running_jobs() -> list[str]:
    try:
        process = subprocess.run(
            ["ps", "-u", str(os.getuid()), "-o", "pid=,args="],
            check=False,
            capture_output=True,
            text=True,
        )
    except OSError as error:
        print(
            f"Warning: could not inspect running processes ({error}); "
            "relying on launch-lock checks.",
            file=sys.stderr,
        )
        return []
    if process.returncode != 0:
        return ["could not verify the current user's process list"]
    needles = (
        "launch_phase0_",
        "launch_phase1_",
        "run_phase0_",
        "run_phase1_",
        "trophosome run",
    )
    return [
        line.strip()
        for line in process.stdout.splitlines()
        if any(needle in line for needle in needles)
        and "cleanup_trophosome_scratch.py" not in line
    ]


@contextmanager
def _exclusive_cleanup_guard(scratch: Path):
    cleanup_path = scratch / ".cleanup.lock"
    cleanup_handle = cleanup_path.open("a+", encoding="utf-8")
    held: list[Any] = []
    try:
        try:
            fcntl.flock(cleanup_handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError("another scratch cleanup is active") from error
        lock_paths = list(scratch.glob("**/.launch.lock"))
        launch_root = scratch / "_launch-locks"
        if launch_root.is_dir():
            lock_paths.extend(launch_root.glob("**/*.lock"))
        active: list[Path] = []
        for path in sorted(set(lock_paths)):
            handle = path.open("a+", encoding="utf-8")
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                active.append(path)
                handle.close()
            else:
                held.append(handle)
        if active:
            names = "\n  ".join(str(path) for path in active)
            raise RuntimeError(f"active simulation locks detected:\n  {names}")
        yield
    finally:
        for handle in held:
            fcntl.flock(handle, fcntl.LOCK_UN)
            handle.close()
        try:
            fcntl.flock(cleanup_handle, fcntl.LOCK_UN)
        finally:
            cleanup_handle.close()


def _atomic_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf-8", dir=path.parent, delete=False
    ) as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
        temporary = Path(handle.name)
    os.replace(temporary, path)


def _validate_stage_removal(
    repository: Path,
    scratch: Path,
    selected: list[tuple[str, Path, str]],
    *,
    allow_incomplete: bool,
) -> dict[str, dict[str, Any]]:
    statuses: dict[str, dict[str, Any]] = {}
    for relative, _path, category in selected:
        if category != "whole scientific stage":
            continue
        status = _manifest_status(repository, scratch, STAGE_BY_PATH[relative])
        statuses[relative] = status
        if not status["ready_for_removal"] and not allow_incomplete:
            raise RuntimeError(
                f"stage is incomplete or lacks portable analysis evidence: {relative}; "
                "use --allow-incomplete-stage only after manually confirming that its "
                "unfinished raw data are no longer needed"
            )
    return statuses


def _remove(
    repository: Path,
    scratch: Path,
    selected: list[tuple[str, Path, str]],
    *,
    allow_incomplete: bool,
    measure_size: bool,
) -> Path:
    stage_statuses = _validate_stage_removal(
        repository,
        scratch,
        selected,
        allow_incomplete=allow_incomplete,
    )
    running = _running_jobs()
    if running:
        details = "\n  ".join(running)
        raise RuntimeError(
            "possible trophosome simulations are still running; stop or finish them "
            f"before cleanup:\n  {details}"
        )
    started = _utc_now()
    stamp = _stamp()
    history = scratch / "cleanup-history" / f"cleanup-{stamp}.json"
    quarantine = scratch / ".cleanup-quarantine" / stamp
    entries: list[dict[str, Any]] = []
    for relative, path, category in selected:
        entries.append(
            {
                "relative_path": relative,
                "category": category,
                "size_kib": _size_kib(path) if measure_size else None,
                "stage_status": stage_statuses.get(relative),
                "state": "planned",
            }
        )
    payload: dict[str, Any] = {
        "schema_version": "1.0.0",
        "started_at": started,
        "finished_at": None,
        "scratch_root": str(scratch),
        "repository": str(repository),
        "allow_incomplete_stage": allow_incomplete,
        "entries": entries,
        "status": "preparing",
    }
    _atomic_json(history, payload)
    moved: list[tuple[Path, Path, dict[str, Any]]] = []
    try:
        for (relative, source, _category), entry in zip(
            selected, entries, strict=True
        ):
            destination = quarantine.joinpath(*PurePosixPath(relative).parts)
            destination.parent.mkdir(parents=True, exist_ok=True)
            source.rename(destination)
            entry["state"] = "quarantined"
            moved.append((source, destination, entry))
            _atomic_json(history, payload)
        payload["status"] = "deleting"
        _atomic_json(history, payload)
        for _source, destination, entry in moved:
            if destination.is_dir() and not destination.is_symlink():
                shutil.rmtree(destination)
            else:
                destination.unlink()
            entry["state"] = "deleted"
            _atomic_json(history, payload)
    except Exception:
        payload["status"] = "failed; inspect quarantine before retrying"
        payload["finished_at"] = _utc_now()
        _atomic_json(history, payload)
        raise
    payload["status"] = "complete"
    payload["finished_at"] = _utc_now()
    payload["approximate_freed_kib"] = sum(
        entry["size_kib"] or 0 for entry in entries
    )
    _atomic_json(history, payload)
    return history


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Inventory trophosome HPC scratch data and remove only explicitly "
            "reviewed intermediate directories. The default is read-only."
        )
    )
    parser.add_argument("--repository", type=Path, default=_repository_default())
    parser.add_argument(
        "--scratch-root",
        type=Path,
        help="override the scratch path recorded in layout.local.json",
    )
    parser.add_argument(
        "--inventory",
        action="store_true",
        help="list classified scratch directories; this is the default action",
    )
    parser.add_argument(
        "--disposable",
        action="store_true",
        help="select smoke outputs, failed attempts and staging files",
    )
    parser.add_argument(
        "--stage",
        action="append",
        default=[],
        metavar="RELATIVE_PATH",
        help="select one reviewed previous scientific stage; repeat as needed",
    )
    parser.add_argument(
        "--execute",
        action="store_true",
        help="perform the selected removal after all safety checks",
    )
    parser.add_argument(
        "--confirm",
        help=f"required with --execute; exact value: {CONFIRMATION}",
    )
    parser.add_argument(
        "--allow-incomplete-stage",
        action="store_true",
        help="permit deletion of a selected stage lacking all completion evidence",
    )
    parser.add_argument(
        "--no-size",
        action="store_true",
        help="skip potentially slow disk-use measurement",
    )
    parser.add_argument(
        "--json-output",
        type=Path,
        help="also write the inventory or deletion plan as JSON",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        repository = args.repository.expanduser().resolve()
        scratch = _scratch_root(repository, args.scratch_root)
        measure_size = not args.no_size
        if args.inventory or (not args.disposable and not args.stage):
            records = _inventory(repository, scratch, measure_size=measure_size)
            print(f"Scratch root: {scratch}")
            _print_records(records)
            if args.json_output:
                _atomic_json(args.json_output, records)
            return 0

        selected = _selected_paths(
            scratch, disposable=args.disposable, stages=args.stage
        )
        if not selected:
            print("No selected cleanup candidates exist; nothing to do.")
            return 0
        stage_statuses = _validate_stage_removal(
            repository,
            scratch,
            selected,
            allow_incomplete=args.allow_incomplete_stage,
        )
        plan: list[dict[str, Any]] = []
        for relative, path, category in selected:
            plan.append(
                {
                    "relative_path": relative,
                    "category": category,
                    "size_kib": _size_kib(path) if measure_size else None,
                    "stage_status": stage_statuses.get(relative),
                }
            )
        print(f"Scratch root: {scratch}")
        print("Selected cleanup plan:")
        for item in plan:
            print(
                f"  {_human_kib(item['size_kib']):>12}  "
                f"{item['relative_path']} ({item['category']})"
            )
        if any(item["category"] == "whole scientific stage" for item in plan):
            print(
                "WARNING: deleting a scientific stage prevents rebuilding analyses "
                "that depend on its raw scratch outputs."
            )
        if args.json_output:
            _atomic_json(args.json_output, plan)
        if not args.execute:
            print("DRY RUN: nothing was deleted.")
            print(
                "After reviewing the paths, repeat with --execute --confirm "
                f"{CONFIRMATION}"
            )
            return 0
        if args.confirm != CONFIRMATION:
            parser.error(f"--execute requires --confirm {CONFIRMATION}")
        with _exclusive_cleanup_guard(scratch):
            history = _remove(
                repository,
                scratch,
                selected,
                allow_incomplete=args.allow_incomplete_stage,
                measure_size=measure_size,
            )
        print("Cleanup complete.")
        print(f"Permanent cleanup record: {history}")
        return 0
    except (OSError, RuntimeError, ValueError, json.JSONDecodeError) as error:
        print(f"Cleanup refused: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
