from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "scripts/hpc/cleanup_trophosome_scratch.py"
)
CONFIRMATION = "DELETE-TROPHOSOME-SCRATCH"


def _run(
    repository: Path, scratch: Path, *arguments: str
) -> subprocess.CompletedProcess:
    return subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--repository",
            str(repository),
            "--scratch-root",
            str(scratch),
            *arguments,
        ],
        check=False,
        capture_output=True,
        text=True,
    )


def test_disposable_cleanup_is_dry_run_by_default_and_preserves_current_stage(
    tmp_path: Path,
) -> None:
    repository = tmp_path / "repository"
    scratch = tmp_path / "scratch" / "trophosome"
    smoke = (
        scratch
        / "p00-phase0-selection"
        / "s02-multilobule-selection-smoke-q4-h2"
    )
    saturation_smoke = (
        scratch
        / "p00-phase0-selection"
        / "s03-lobule-saturation-smoke-q128-h1"
    )
    current = (
        scratch
        / "p00-phase0-selection"
        / "s02-multilobule-selection-q32-h64"
    )
    repository.mkdir()
    smoke.mkdir(parents=True)
    saturation_smoke.mkdir(parents=True)
    current.mkdir(parents=True)
    (smoke / "temporary.bin").write_bytes(b"smoke")
    (saturation_smoke / "temporary.bin").write_bytes(b"smoke")
    (current / "important.bin").write_bytes(b"current")

    preview = _run(repository, scratch, "--disposable", "--no-size")
    assert preview.returncode == 0, preview.stderr
    assert "DRY RUN" in preview.stdout
    assert smoke.exists()
    assert saturation_smoke.exists()
    assert current.exists()

    cleanup = _run(
        repository,
        scratch,
        "--disposable",
        "--no-size",
        "--execute",
        "--confirm",
        CONFIRMATION,
    )
    assert cleanup.returncode == 0, cleanup.stderr
    assert not smoke.exists()
    assert not saturation_smoke.exists()
    assert current.exists()
    histories = list((scratch / "cleanup-history").glob("cleanup-*.json"))
    assert len(histories) == 1
    payload = json.loads(histories[0].read_text(encoding="utf-8"))
    assert payload["status"] == "complete"
    assert {entry["state"] for entry in payload["entries"]} == {"deleted"}


def test_complete_stage_requires_explicit_selection_and_portable_evidence(
    tmp_path: Path,
) -> None:
    repository = tmp_path / "repository"
    scratch = tmp_path / "scratch" / "trophosome"
    stage_relative = "p01-neutral-feedback/s01-pilot"
    run_relative = f"{stage_relative}/p01-s01-c0001/sb0001"
    run = scratch / run_relative
    run.mkdir(parents=True)
    (run / "completion.json").write_text("{}\n", encoding="utf-8")

    manifest = (
        repository
        / "experiments/work/trophosome/p01-neutral-feedback/manifests/"
        "phase1-first-pilot-runs.tsv"
    )
    manifest.parent.mkdir(parents=True)
    with manifest.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["run_id", "scratch_relative_path"], delimiter="\t"
        )
        writer.writeheader()
        writer.writerow(
            {"run_id": "test-run", "scratch_relative_path": run_relative}
        )
    evidence = (
        repository
        / "experiments/work/trophosome/p01-neutral-feedback/analysis/"
        "s01-pilot-derived/analysis-summary.json"
    )
    evidence.parent.mkdir(parents=True)
    evidence.write_text("{}\n", encoding="utf-8")

    preview = _run(
        repository, scratch, "--stage", stage_relative, "--no-size"
    )
    assert preview.returncode == 0, preview.stderr
    assert "whole scientific stage" in preview.stdout
    assert (scratch / stage_relative).exists()

    cleanup = _run(
        repository,
        scratch,
        "--stage",
        stage_relative,
        "--no-size",
        "--execute",
        "--confirm",
        CONFIRMATION,
    )
    assert cleanup.returncode == 0, cleanup.stderr
    assert not (scratch / stage_relative).exists()


def test_incomplete_and_current_stages_are_refused(tmp_path: Path) -> None:
    repository = tmp_path / "repository"
    scratch = tmp_path / "scratch" / "trophosome"
    repository.mkdir()
    (scratch / "p01-neutral-feedback/s01-pilot").mkdir(parents=True)
    current = "p00-phase0-selection/s02-multilobule-selection-q32-h64"
    (scratch / current).mkdir(parents=True)

    incomplete = _run(
        repository,
        scratch,
        "--stage",
        "p01-neutral-feedback/s01-pilot",
        "--no-size",
    )
    assert incomplete.returncode == 2
    assert "incomplete or lacks portable analysis evidence" in incomplete.stderr

    protected = _run(
        repository, scratch, "--stage", current, "--no-size"
    )
    assert protected.returncode == 2
    assert "protected from cleanup" in protected.stderr
