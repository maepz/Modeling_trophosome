from __future__ import annotations

import subprocess
import sys
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[1]
SCRIPT = REPOSITORY / "scripts/run_phase0_multilobule_selection_extension_hpc.py"


def test_extension_seed_blocks_are_independent_and_double_replication() -> None:
    sys.path.insert(0, str(REPOSITORY / "scripts"))
    try:
        import run_phase0_multilobule_selection_extension_hpc as extension
        import run_phase0_multilobule_selection_hpc as base
    finally:
        sys.path.pop(0)

    assert set(extension.EXTENSION_SEED_BLOCKS).isdisjoint(base.SEED_BLOCKS)
    assert extension.COMBINED_SEED_BLOCKS == tuple(range(8))
    assert extension.EXTENSION_HOSTS_PER_CONDITION == 64
    assert extension.COMBINED_HOSTS_PER_CONDITION == 128


def test_extension_dry_run_describes_the_frozen_design(tmp_path: Path) -> None:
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
    assert "New independent hosts per condition: 64" in process.stdout
    assert "Combined hosts per condition: 128" in process.stdout
    assert "32/64" in process.stdout
