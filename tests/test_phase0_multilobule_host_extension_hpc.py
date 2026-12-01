from __future__ import annotations

import subprocess
import sys
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[1]
SCRIPT = REPOSITORY / "scripts/run_phase0_multilobule_selection_host_extension_hpc.py"


def test_host_extension_adds_independent_blocks_and_doubles_hosts() -> None:
    sys.path.insert(0, str(REPOSITORY / "scripts"))
    try:
        import run_phase0_multilobule_selection_extension_hpc as prior
        import run_phase0_multilobule_selection_host_extension_hpc as extension
    finally:
        sys.path.pop(0)

    assert set(extension.HOST_EXTENSION_SEED_BLOCKS).isdisjoint(
        prior.COMBINED_SEED_BLOCKS
    )
    assert extension.HOST_EXTENSION_SEED_BLOCKS == tuple(range(8, 16))
    assert extension.COMBINED_SEED_BLOCKS == tuple(range(16))
    assert extension.HOST_EXTENSION_HOSTS_PER_CONDITION == 128
    assert extension.COMBINED_HOSTS_PER_CONDITION == 256
    assert extension.EXTENDS_EXPERIMENT_ID == prior.EXPERIMENT_ID


def test_host_extension_dry_run_describes_frozen_design(tmp_path: Path) -> None:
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
    assert "Sampled terminal lobules per host: 32" in process.stdout
    assert "New independent hosts per condition: 128" in process.stdout
    assert "Combined hosts per condition: 256" in process.stdout
    assert "64/128" in process.stdout


def test_host_extension_launcher_uses_completion_notification() -> None:
    launcher = (
        REPOSITORY / "scripts/hpc/launch_phase0_multilobule_selection_host_extension.sh"
    ).read_text(encoding="utf-8")
    assert "trophosome_run_with_completion_notification" in launcher
    assert "Phase 0 multi-lobule 256-host extension" in launcher
