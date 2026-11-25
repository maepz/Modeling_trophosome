from __future__ import annotations

import base64
import json
import os
import subprocess
import sys
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[1]
SCRIPT = REPOSITORY / "scripts/run_phase0_architecture_demography_server.py"


def test_full_architecture_demography_design_is_frozen() -> None:
    sys.path.insert(0, str(REPOSITORY / "scripts"))
    try:
        import run_phase0_architecture_demography_server as runner
    finally:
        sys.path.pop(0)

    cells = runner.plotter.cells()
    assert len(cells) == 12
    assert runner.DEFAULT_REPETITIONS == 2_048
    assert runner.DEFAULT_SAMPLE_SIZE == 1_000
    assert runner.DEFAULT_BLOCK_SIZE == 16
    assert runner.DEFAULT_JOBS == 8
    assert runner.DEFAULT_ANALYSIS_BOOTSTRAPS == 30_000

    realized = {
        cell.cell_id: (
            cell.total_capacity
            if cell.depth is None
            else (1 << cell.depth) * int(cell.lobule_capacity)
        )
        for cell in cells
    }
    assert realized["k1e9-reach-tenth--panmictic"] == 1_000_000_000
    assert realized["k1e9-reach-tenth--large-lobules"] == 999_997_440
    assert realized["k1e9-reach-tenth--small-lobules"] == 1_000_079_360
    assert realized["k1e5-reach-tenth--panmictic"] == 100_000
    assert realized["k1e5-reach-tenth--large-lobules"] == 99_840
    assert realized["k1e5-reach-tenth--small-lobules"] == 98_304


def test_full_architecture_demography_dry_run(tmp_path: Path) -> None:
    output = tmp_path / "full"
    process = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--output",
            str(output),
            "--dry-run",
        ],
        check=False,
        capture_output=True,
        text=True,
        env={
            **os.environ,
            "MPLCONFIGDIR": str(tmp_path / "mpl"),
            "XDG_CACHE_HOME": str(tmp_path / "cache"),
        },
    )
    assert process.returncode == 0, process.stderr
    manifest = json.loads(process.stdout)
    assert manifest["repetitions_per_cell"] == 2_048
    assert manifest["sample_size"] == 1_000
    assert manifest["block_size"] == 16
    assert manifest["analysis_bootstraps"] == 30_000
    assert manifest["expected_blocks"] == 1_536
    assert len(manifest["cells"]) == 12


def test_report_recomputes_statistics_and_embeds_figure(
    tmp_path: Path, monkeypatch
) -> None:
    sys.path.insert(0, str(REPOSITORY / "scripts"))
    try:
        import run_phase0_architecture_demography_server as runner
    finally:
        sys.path.pop(0)

    repetitions = 40
    sample_size = 1_000
    data = {}
    for index, cell in enumerate(runner.plotter.cells()):
        coordinate = runner.np.arange(repetitions)
        total = 40 + ((coordinate * (index + 3) + index * 7) % 120)
        largest = (coordinate * (index + 1) + index) % 24
        data[cell.cell_id] = runner.plotter.Data(total, largest)

    one_pixel_png = base64.b64decode(
        "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAQAAAC1HAwCAAAAC0lEQVR42mNk+A8AAQUBAScY42YAAAAASUVORK5CYII="
    )

    def fake_figure(_data, _rows) -> None:
        runner.plotter.PNG.write_bytes(one_pixel_png)
        runner.plotter.SVG.write_text("<svg/>", encoding="utf-8")
        runner.plotter.PDF.write_bytes(b"%PDF-1.4\n%%EOF\n")

    monkeypatch.setattr(runner.plotter, "make_figure", fake_figure)
    output = tmp_path / "report"
    output.mkdir()
    runner._write_outputs(
        output,
        data,
        repetitions=repetitions,
        sample_size=sample_size,
        analysis_bootstraps=50,
    )

    expected = {
        "architecture-demography-summary.csv",
        "factor-tests.csv",
        "variance-factor-influence.csv",
        "variance-anova-components.csv",
        "jackpot-factor-influence.csv",
        "jackpot-anova-components.csv",
        "compiled-endpoint-distributions.npz",
        "phase0-architecture-demography-report.html",
    }
    assert expected <= {path.name for path in output.iterdir()}
    report = (output / "phase0-architecture-demography-report.html").read_text()
    assert "40 independent hosts per experimental cell" in report
    assert "no pilot values are reused" in " ".join(report.split())
    assert "data:image/png;base64," in report
