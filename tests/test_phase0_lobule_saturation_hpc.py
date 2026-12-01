from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

from trophosome.phase0_multilobule_selection import design_conditions

REPOSITORY = Path(__file__).resolve().parents[1]
SCRIPT = REPOSITORY / "scripts/run_phase0_lobule_saturation_hpc.py"


def test_lobule_saturation_hpc_design_is_frozen() -> None:
    sys.path.insert(0, str(REPOSITORY / "scripts"))
    try:
        import run_phase0_lobule_saturation_hpc as runner
    finally:
        sys.path.pop(0)

    assert runner.Q_VALUES == (16, 32, 64, 128)
    assert runner.HOSTS_PER_CONDITION == 32
    assert runner.REPLICATES_PER_BLOCK == 16
    assert runner.SEED_BLOCKS == (0, 1)
    assert runner.DEFAULT_JOBS == 8
    assert runner.MINIMUM_FREE_GIB == 5.0


def test_lobule_saturation_hpc_dry_run(tmp_path: Path) -> None:
    scratch = tmp_path / "scratch" / "trophosome"
    scratch.mkdir(parents=True)
    process = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--repository",
            str(REPOSITORY),
            "--scratch-root",
            str(scratch),
            "--dry-run",
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert process.returncode == 0, process.stderr
    assert "Conditions: 8" in process.stdout
    assert "Independent hosts per condition: 32" in process.stdout
    assert "Parent terminal-lobule sample per host: 128" in process.stdout
    assert "Nested q subsets: (16, 32, 64, 128)" in process.stdout
    assert "Expected restartable blocks: 16" in process.stdout
    assert "2,080,768" in process.stdout


def test_lobule_saturation_launcher_uses_completion_notification() -> None:
    launcher = (
        REPOSITORY / "scripts/hpc/launch_phase0_lobule_saturation.sh"
    ).read_text(encoding="utf-8")
    assert "trophosome_run_with_completion_notification" in launcher
    assert "Phase 0 q=128 lobule saturation" in launcher


def _write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def test_lobule_saturation_report_is_standalone(tmp_path: Path) -> None:
    q_values = (16, 32, 64, 128)
    condition_rows: list[dict[str, object]] = []
    host_rows: list[dict[str, object]] = []
    convergence_rows: list[dict[str, object]] = []
    for condition_index, condition in enumerate(design_conditions()):
        for q in q_values:
            scale = 1 - 1 / q
            condition_rows.append(
                {
                    "condition_id": condition.condition_id,
                    "history_id": condition.history_id,
                    "architecture_id": condition.architecture_id,
                    "within_host_selection": condition.within_host_selection,
                    "q": q,
                    "hosts": 2,
                    "mean_fst": 0.01 * (condition_index + 1) * scale,
                    "se_fst": 0.001,
                    "mean_mean_pairwise_total_variation": 0.1 * scale,
                    "se_mean_pairwise_total_variation": 0.002,
                    "mean_gamma_hill_q1": 2 + condition_index * 0.1 * scale,
                    "se_gamma_hill_q1": 0.01,
                    "mean_beta_hill_q1": 1 + condition_index * 0.01 * scale,
                    "se_beta_hill_q1": 0.005,
                }
            )
            for replicate_index in range(2):
                host_rows.append(
                    {
                        "condition_id": condition.condition_id,
                        "seed_block": 0,
                        "replicate_index": replicate_index,
                        "q": q,
                    }
                )
            for metric in ("fst", "mean_pairwise_total_variation"):
                convergence_rows.append(
                    {
                        "condition_id": condition.condition_id,
                        "q": q,
                        "metric": metric,
                        "hosts": 2,
                        "mean_absolute_difference_from_qmax": (128 - q) / 1000,
                        "median_absolute_difference_from_qmax": (128 - q) / 1000,
                        "mean_signed_difference_from_qmax": 0,
                    }
                )
    _write_rows(tmp_path / "saturation-condition-summary.csv", condition_rows)
    _write_rows(tmp_path / "saturation-host-summary.csv", host_rows)
    _write_rows(tmp_path / "saturation-convergence-summary.csv", convergence_rows)
    process = subprocess.run(
        [
            sys.executable,
            str(REPOSITORY / "scripts/build_phase0_lobule_saturation_report.py"),
            "--output",
            str(tmp_path),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert process.returncode == 0, process.stderr
    report = (tmp_path / "phase0-lobule-saturation-report.html").read_text()
    assert report.count("data:image/png;base64,") == 2
    assert "Each host was generated once with 128 sampled terminal lobules" in report
