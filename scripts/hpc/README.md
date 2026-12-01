# Trophosome HPC workflow

This guide follows the order in which the maintained experiments are run:

1. one-time HPC and notification setup;
2. the complete Phase 0 multi-lobule selection experiment;
3. the model-2.1 first pilot;
4. the Phase 1 second pilot;
5. Stage 3 Wave 1;
6. Stage 3 Wave 2 and its adaptive continuation; and
7. Stage 3 Wave 3 bridge experiment.

Complete each experiment's checks, simulations, audit, and report before moving
to the next section.

## Phase 0 panmictic/arborescent demographic comparison

This restartable run crosses the four Phase 0 demographic histories with the
panmictic, larger-lobule arborescent and smaller-lobule arborescent
architectures. The manuscript-scale defaults are 2,048 genealogies per cell,
an endpoint sample of 1,000 bacteria, 16 genealogies per restartable block and
eight concurrent workers.

After activating the `trophosome` environment, install the ancestry,
statistical and plotting dependencies once:

```bash
python -m pip install -e '.[coalescent,plot]'
```

Inspect the frozen design without running simulations:

```bash
bash scripts/hpc/launch_phase0_architecture_demography.sh --dry-run
```

Run the experiment in a persistent session:

```bash
tmux new -s trophosome-phase0-architecture
bash scripts/hpc/launch_phase0_architecture_demography.sh
```

Repeating the same command skips valid completed blocks. After all blocks are
present, regenerate the complete analysis without rerunning simulations with:

```bash
bash scripts/hpc/launch_phase0_architecture_demography.sh --report-only
```

The report stage compiles all 2,048 hosts per cell, recomputes the
Brown–Forsythe and jackpot-frequency tests, applies the planned Holm
corrections, recomputes the variance and jackpot decompositions with 30,000
bootstrap samples, and then rebuilds the figure. It does not reuse statistics
or percentages from the 256-host pilot. The main output is the standalone
report:

```text
results/phase0-architecture-demography-full/
  phase0-architecture-demography-report.html
```

The same directory contains the publication figure in PNG, SVG and PDF
formats, the compiled endpoint distributions, the endpoint summary, all test
results and all decomposition tables. The HTML report embeds the figure, so it
can be copied from the HPC and opened without its companion files.

To reduce or increase concurrency, set
`TROPHOSOME_PHASE0_ARCHITECTURE_JOBS`. Numerical libraries remain restricted
to one thread per worker.

## Before starting

### HPC environment probe

`probe_hpc_environment.sh` creates a read-only report describing the machine,
mamba environments, Python runtime, filesystem, background-process tools and
available memory-accounting interfaces. It does not contact the network,
install software or launch a simulation.

Run it from the shell environment normally used for jobs:

```bash
bash scripts/hpc/probe_hpc_environment.sh \
  --project-root "$HOME/data/CRF_project"
```

The default report name is
`hpc_environment_probe_YYYYMMDDTHHMMSSZ.txt`. The repository ignores these
reports because they contain machine-specific hostnames and paths. Inspect the
report, transfer it to the Mac, and provide it in the task used to prepare the
HPC mamba and machine profiles.

Use `--output PATH` to select another report location and `--quiet` to suppress
the console copy.

### How the launchers select Python

Every maintained experiment launcher can be called either before or after the
`trophosome` environment is activated. If that environment is already active,
the launcher uses its Python directly and does not require the `mamba` command
to remain in `PATH`. If it is not active, the launcher initializes mamba,
activates `trophosome`, and then uses that environment's Python. It therefore
is not necessary to deactivate the environment for `--prepare-only` or
`--dry-run`, nor to reactivate it before the full launch.

Before a simulation starts, the launcher checks for uncommitted changes under
`src/trophosome` and in `pyproject.toml`. Frozen experiment files are checked
separately by their recorded checksums. Unrelated historical results, reports,
notebooks and legacy directories may appear in `git status`, but they no longer
trigger the model-source safety error. A genuine source-code change still does.

### Completion notifications through GitHub

The HPC does not need a mail service. After a long simulation finishes, its
launcher can ask GitHub to create an issue that mentions `@maepz`. GitHub then
provides the normal web and email notification. Successful and test notices are
closed automatically; failed jobs remain open. The issue records the outcome,
HPC host, elapsed time, Git revision and exact command.

This requires a fine-grained GitHub personal access token. On GitHub, create a
token with these narrow settings:

- resource owner: `maepz`;
- repository access: only `Modeling_trophosome`;
- repository permission: **Actions — Read and write**; and
- an expiry date suitable for the planned HPC runs.

Do not paste the token into this repository, a TOML, a job command or a tmux
log. After the notification workflow has been committed and pushed to `main`,
pull that revision on the HPC and run this interactive setup once:

```bash
cd /home/qiulab/data/CRF_project/work/Modeling_trophosome
bash scripts/hpc/configure_github_notifications.sh
```

The script requests the token without displaying it, stores it in
`~/.config/trophosome/github-token` with owner-only permissions, and dispatches
a test notification. Within a minute or two, GitHub should show a closed issue
whose title contains `HPC TEST: HPC notification test`.

For email delivery, open GitHub **Settings > Notifications** and enable email
for **Participating and @mentions**. This does not require enabling success
emails for every GitHub Actions test workflow.

Notifications are sent for real simulations, including `--smoke-only`, but not
for `--prepare-only`, `--dry-run`, `--check-smoke`, `--assess-only`,
`--audit-only`, `--summarize-only`, `--community-only`, `--endpoint-only`,
`--prc-only` or `--report-only`. A GitHub or network failure never changes the
completed simulation's exit status. Set `TROPHOSOME_GITHUB_NOTIFY=off` to
disable GitHub notices. The former `mailx`/`mail`/`sendmail` method remains as
an automatic fallback when no GitHub token is configured.

Every maintained experiment launcher, including Wave 3 and future launchers, must
use this shared notification wrapper. An automated test checks that a new
`launch_phase*.sh` script either uses the wrapper directly or delegates to a
launcher that does.

## Phase 0 complete multi-lobule selection experiment

This stage compares neutral and within-host selection across both growth
histories and both trophosome architectures. The frozen complete design is:

- 8 conditions: 2 growth histories × 2 architectures × selection off/on;
- 64 independent simulated hosts per condition;
- 32 sampled terminal lobules per host;
- 512 host-condition records and 16,384 terminal-lobule endpoint communities;
- identical sampled lobule topology for each matched neutral/selected replicate;
- four restartable seed blocks of 16 hosts per condition; and
- eight condition blocks run concurrently by default.

The four seed blocks are a computational partition only. Together they give
the requested 64 hosts per condition. This partition lowers peak memory and
limits an interrupted run to at most one 16-host block. The 940XA has no batch
scheduler, so use `tmux`.

After pulling the frozen revision, activate the maintained environment and
install the report dependencies:

```bash
cd /home/qiulab/data/CRF_project/work/Modeling_trophosome
git pull --ff-only
eval "$(mamba shell hook -s bash)"
mamba activate trophosome
python -m pip install -e '.[report]'
git status --short
```

The Git status must be clean. The launcher fingerprints the maintained Phase 0
model files and refuses to continue a stage created by different source code.
It reads the existing machine-local `layout.local.json` described below.

### 1. Verify and prepare

```bash
bash scripts/hpc/launch_phase0_multilobule_selection.sh --dry-run
bash scripts/hpc/launch_phase0_multilobule_selection.sh --prepare-only
```

The dry run must report 8 conditions, 32 lobules per host, 64 hosts per
condition, four 16-host seed blocks and 32 restartable blocks. Raw blocks and
large exact-count tables go below:

```text
<configured scratch>/p00-phase0-selection/
s02-multilobule-selection-q32-h64/
```

### 2. Run the HPC safety experiment

The Mac smoke run verifies model logic. This short HPC smoke additionally checks
the server environment, parallel launch, storage and timing:

```bash
tmux new -s trophosome-phase0-multilobule-smoke
bash scripts/hpc/launch_phase0_multilobule_selection.sh --smoke-only
```

Detach with `Ctrl-b`, then `d`. Reconnect with:

```bash
tmux attach -t trophosome-phase0-multilobule-smoke
```

After it finishes, calculate the full-run projection:

```bash
bash scripts/hpc/launch_phase0_multilobule_selection.sh --check-smoke
```

Proceed only when the JSON output contains `"passed": true`. The assessment
audits all eight smoke blocks, projects compute time and output size, and checks
free scratch space. The complete launch requires this gate unless
`--skip-smoke-gate` is supplied after explicit manual review.

### 3. Run the complete experiment

```bash
tmux new -s trophosome-phase0-multilobule
bash scripts/hpc/launch_phase0_multilobule_selection.sh
```

The launcher runs four waves. Each wave contains all eight conditions and 16
hosts per condition. Eight condition blocks are concurrent; every numerical
library is restricted to one thread. To reduce the server load:

```bash
TROPHOSOME_PHASE0_MULTILOBULE_JOBS=4 \
  bash scripts/hpc/launch_phase0_multilobule_selection.sh
```

If the session is interrupted, repeat the identical command. Valid completed
blocks are audited and skipped. An atomic lock prevents two full launchers from
writing to the same stage. Do not run two launchers for the same output at once.

The simulation requests the standard GitHub completion notification. The
prepare, dry-run, smoke assessment, audit and report-only commands do not send
notifications; the actual smoke and complete simulations do.

### 4. Audit and rebuild the report

The full launcher automatically audits all 32 blocks, streams the large long
tables to disk, and creates the standard and biologist-friendly reports. Audit
without changing anything using:

```bash
bash scripts/hpc/launch_phase0_multilobule_selection.sh --audit-only
```

Rebuild tables and reports from completed blocks without rerunning simulation:

```bash
bash scripts/hpc/launch_phase0_multilobule_selection.sh --report-only
```

The compact portable release is written to:

```text
results/phase0-multilobule-selection-complete/
```

It contains the stand-alone HTML report, figures, host summaries, terminal
summaries and pairwise-lobule table. The much larger restartable blocks,
`terminal-strain-counts.csv` and `strain-occupancy.csv` remain in HPC scratch;
`portable-release.json` records their absolute location. Copy the portable
release to the Mac after completion, and preserve the scratch directory until
all downstream analyses have been checked.

### Extend host replication to 256 hosts per condition

The host-replication extension keeps the endpoint sampling fixed at 32 terminal
lobules per host. It adds independent hosts, rather than resampling additional
lobules from the existing hosts. The final design contains:

- the same 8 neutral/selected demographic and architectural conditions;
- 256 independent hosts per condition;
- 32 sampled terminal lobules per host;
- 2,048 host-condition records and 65,536 terminal-lobule communities; and
- 16 seed blocks of 16 hosts per condition.

This job extends the completed 128-host dataset. That dataset comprises the
original seed blocks 0--3 plus the first extension blocks 4--7. Confirm that
all 64 existing condition blocks are valid before preparing the new job:

```bash
bash scripts/hpc/launch_phase0_multilobule_selection_extension.sh --audit-only
```

If the 128-host extension has not yet been run on this server, first use
`launch_phase0_multilobule_selection_extension.sh` to prepare and complete it.
Its `--report-only` mode creates the required audited 128-host completion
record.

Inspect and freeze the H128-to-H256 extension without simulating:

```bash
bash scripts/hpc/launch_phase0_multilobule_selection_host_extension.sh --dry-run
bash scripts/hpc/launch_phase0_multilobule_selection_host_extension.sh --prepare-only
```

The dry run must report 128 new hosts per condition, 256 combined hosts per
condition, 32 lobules per host and 64 new / 128 combined restartable condition
blocks. Run the extension in a persistent session:

```bash
tmux new -s trophosome-phase0-multilobule-h256
bash scripts/hpc/launch_phase0_multilobule_selection_host_extension.sh
```

The runner adds seed blocks 8--15 to the same scratch stage. It audits and
retains blocks 0--7, and never overwrites a valid completed block. Repeating
the identical command resumes an interrupted job. Eight condition blocks run
concurrently by default; use `TROPHOSOME_PHASE0_MULTILOBULE_JOBS=4` before the
launcher to reduce that number.

The full launch rebuilds all derived tables and reports from the combined 256
hosts, updates `results/phase0-multilobule-selection-complete/`, and sends the
standard GitHub completion notification. The previous 128-host completion
record is preserved as `hpc-h128-completion.json`. Audit or rebuild without
simulating using:

```bash
bash scripts/hpc/launch_phase0_multilobule_selection_host_extension.sh --audit-only
bash scripts/hpc/launch_phase0_multilobule_selection_host_extension.sh --report-only
```

### Terminal-lobule saturation experiment

This separate experiment asks whether estimates of within-host heterogeneity
stabilize as more terminal lobules are sampled from the same host. Its frozen
design is:

- 8 conditions: 2 growth histories × 2 architectures × selection off/on;
- 32 independent hosts per condition;
- one parent sample of 128 terminal lobules per host;
- nested `q = 16, 32, 64, 128` subsets defined by a random inclusion rank;
- two restartable blocks of 16 hosts per condition; and
- 256 host-condition simulations, 32,768 terminal endpoints and 2,080,768
  exact q=128 terminal pairs.

Each host is simulated only once at q=128. The q=16 sample is contained in
q=32, which is contained in q=64, which is contained in q=128. Consequently,
movement along a saturation curve reflects sampling more lobules from the same
host pedigree rather than comparing different simulated hosts. This experiment
uses its own scratch and portable-output directories and does not alter the
q=32 host-replication experiment.

After pulling the frozen commit, inspect and prepare the experiment:

```bash
bash scripts/hpc/launch_phase0_lobule_saturation.sh --dry-run
bash scripts/hpc/launch_phase0_lobule_saturation.sh --prepare-only
```

The dry run must report 8 conditions, 32 hosts per condition, parent q=128,
the four nested q values and 16 restartable blocks. Keep at least 5 GiB free in
the configured scratch filesystem.

Run one q=128 host in every condition to measure the server-specific runtime
and storage projection:

```bash
tmux new -s trophosome-phase0-saturation-smoke
bash scripts/hpc/launch_phase0_lobule_saturation.sh --smoke-only
```

After the smoke run finishes, inspect its projection:

```bash
bash scripts/hpc/launch_phase0_lobule_saturation.sh --check-smoke
```

Proceed only when the assessment reports `"passed": true`. Start the complete
experiment in a persistent session:

```bash
tmux new -s trophosome-phase0-saturation
bash scripts/hpc/launch_phase0_lobule_saturation.sh
```

Eight condition blocks run concurrently by default. Reduce this with
`TROPHOSOME_PHASE0_SATURATION_JOBS=4` if another server workload is active.
Repeating the same launch audits and skips valid completed blocks. The actual
smoke and complete simulations send the standard GitHub completion notice.

The full q=128 pairwise arrays and endpoint strain states remain in restartable
NPZ blocks. The compiler does not create a multi-million-row pairwise CSV.
Instead, the portable release contains nested-q host summaries, the reproducible
terminal inclusion ranks, shared-depth aggregates, convergence summaries,
figures and a standalone HTML report under:

```text
results/phase0-lobule-saturation/
```

Audit or rebuild that release without rerunning simulations using:

```bash
bash scripts/hpc/launch_phase0_lobule_saturation.sh --audit-only
bash scripts/hpc/launch_phase0_lobule_saturation.sh --report-only
```

## Safely reclaim HPC scratch space

The cleanup utility inventories the machine-local scratch tree and removes only
reviewed, reproducible intermediates. It never selects the new complete
32-lobule x 64-host stage. Listing and planning are read-only; deletion requires
both `--execute` and a literal confirmation phrase.

First stop or finish every trophosome `tmux` job. Then inventory the scratch
tree. Exact size measurement can take several minutes when a stage contains
many files; add `--no-size` for a quick classification pass.

```bash
cd /home/qiulab/data/CRF_project/work/Modeling_trophosome
bash scripts/hpc/cleanup_trophosome_scratch.sh --inventory
```

Automatically disposable material is limited to the Phase 0 HPC smoke output,
archived failed attempts and the layout's staging directory. Preview it first:

```bash
bash scripts/hpc/cleanup_trophosome_scratch.sh --disposable
```

After checking every printed path, perform that cleanup with:

```bash
bash scripts/hpc/cleanup_trophosome_scratch.sh \
  --disposable \
  --execute \
  --confirm DELETE-TROPHOSOME-SCRATCH
```

Whole Phase 1 stages are never included automatically. Select one by its exact
relative scratch path. For example, this previews removal of the legacy
no-migration pilot:

```bash
bash scripts/hpc/cleanup_trophosome_scratch.sh \
  --stage p01-neutral-feedback/s01-pilot
```

The utility checks every manifest-listed `completion.json` and requires the
corresponding portable analysis/report evidence in the repository. Repeat the
reviewed command with `--execute --confirm DELETE-TROPHOSOME-SCRATCH` to remove
it. Several `--stage` arguments may be supplied in one transaction.

Deleting a whole stage makes later re-compilation from raw counts impossible.
In particular, retain the Stage 3 waves until the db-RDA, Hellinger RDA and PRC
inputs and their provenance have been checked and copied off the server. An
incomplete stage is refused unless `--allow-incomplete-stage` is also supplied;
that override is intended only for abandoned test runs.

Before deletion, selected directories are renamed into a private quarantine
inside the same scratch filesystem. They are then removed and a permanent JSON
record is retained under `<scratch>/cleanup-history/`. Cleanup is refused when
a trophosome process or an active launch lock is detected. Unclassified paths
are reported but never deleted.

## Phase 1 Stage 1: model-2.1 first pilot

The fixed-regional-pool pilot uses:

- scientific model specification 2.1.0;
- trophosome software 0.7.0;
- output schema 2.3.0;
- all 20 first-pilot cells and three matched seed blocks (60 populations);
- migration fraction `m = 0.1` with the fixed `ip001-fisher100` regional pool;
- neutral within-host and free-living fitness; and
- eight simultaneous populations, with two host workers each, initially.

The generated variant is named `v210-m010`. It uses separate paths from the
completed no-migration pilot.

After transferring one clean, frozen repository revision to
`/data/qiulab/CRF_project/work/Modeling_trophosome`, enter that directory and
confirm that the `trophosome` environment contains the expected software:

```bash
eval "$(mamba shell hook -s bash)"
mamba activate trophosome
trophosome --version
git status --short
```

The version should be `0.7.0`, and the Git status should be empty. Then perform
the one-time machine-local storage setup below.

### Create the machine-local storage layout

The repository stores portable experiment definitions, but raw simulation
outputs and checkpoints belong in the server's external scratch directory. A
machine-local `layout.local.json` records this mapping and is intentionally
ignored by Git. Create it once after cloning the repository or moving it to a
new machine:

```bash
TROPHOSOME_HPC_ROOT=/home/qiulab/data/CRF_project
TROPHOSOME_REPOSITORY="$(pwd -P)"

python scripts/manage_project_layout.py init \
  --root "$TROPHOSOME_HPC_ROOT" \
  --project trophosome \
  --work-root "$TROPHOSOME_REPOSITORY/experiments/work" \
  --scratch-root "$TROPHOSOME_HPC_ROOT/scratch" \
  --data-root "$TROPHOSOME_REPOSITORY/experiments/data" \
  --phase p01
```

The command is additive and safe to repeat. It should report these locations:

```text
Work:    .../Modeling_trophosome/experiments/work/trophosome
Scratch: /home/qiulab/data/CRF_project/scratch/trophosome
Data:    .../Modeling_trophosome/experiments/data/trophosome
```

Review the generated mapping with:

```bash
python -m json.tool experiments/work/trophosome/layout.local.json
```

Do not commit `layout.local.json`: its absolute paths are specific to this
server. Initialization creates the required empty directories but does not run
the model or modify the frozen pilot configurations and manifests.

Then perform the non-simulating preflight:

```bash
bash scripts/hpc/launch_phase1_first_pilot_v2_1.sh --prepare-only
bash scripts/hpc/launch_phase1_first_pilot_v2_1.sh --dry-run
```

The preflight reads the machine-local `layout.local.json`, checks all 60 frozen
configuration checksums, confirms `m = 0.1`, confirms that the focal and
regional starting compositions are identical, and creates the isolated scratch
folders. It consumes no simulation time.

Because the probed machine did not expose a batch scheduler, run the launcher
inside `tmux` so it survives a disconnected terminal:

```bash
tmux new -s trophosome-pilot-v210
bash scripts/hpc/launch_phase1_first_pilot_v2_1.sh
```

Detach with `Ctrl-b`, then `d`. Reconnect later with:

```bash
tmux attach -t trophosome-pilot-v210
```

To use another concurrency after checking the first run's CPU, memory and
filesystem behaviour:

```bash
TROPHOSOME_PILOT_JOBS=4 bash scripts/hpc/launch_phase1_first_pilot_v2_1.sh
```

The full run can be stopped with `Ctrl-c`. Run the same command again to skip
completed populations and resume valid checkpoints. Per-population `run.out`,
`run.err`, `execution-summary.json` and model outputs are stored below the
scratch path in `p01-neutral-feedback/s01-pilot-v210-m010/`.

### Automatic analysis and report

The `trophosome` environment must contain the reporting dependencies before the
simulations finish. Verify them without writing files:

```bash
python -c 'import matplotlib, reportlab; print("reporting dependencies available")'
```

Once all 60 completion markers are present, the launcher automatically:

1. verifies the software, model and output-schema versions;
2. verifies final-state checksums and committed output sizes;
3. verifies five exchanges of exactly 100 million emigrants and immigrants in
   every population;
4. creates the migration-aware endpoint, trajectory and cell-summary tables;
5. creates biological and computational figures; and
6. knits the self-contained PDF and editable Markdown report.

The resulting files are:

```text
output/pdf/phase1-first-pilot-v210-m010-report.pdf
docs/phase1-first-pilot-v210-m010-report.md
docs/figures/phase1-pilot-v210-m010-report/
```

If even one population is missing or invalid, the report is not created and the
audit lists the affected run IDs. A report failure never deletes or changes raw
simulation outputs. Retry the report without rerunning populations using:

```bash
bash scripts/hpc/launch_phase1_first_pilot_v2_1.sh --report-only
```

The report completion record fingerprints all 60 model completion files, the
design, manifest and reporting code. An unchanged report is therefore skipped
safely if the launcher is run again.

The server filesystem was 95% occupied when it was probed. Check the pilot's
total scratch use periodically:

```bash
du -sh /home/qiulab/data/CRF_project/scratch/trophosome/p01-neutral-feedback/s01-pilot-v210-m010
```

## Phase 1 Stage 2: second pilot

The second pilot is the long-run stationarity-and-precision screen selected from
the completed model-2.1 first pilot. It is exploratory rather than
confirmatory. Its parameter matrix remains frozen at six sentinel conditions
and 250 host-population passages. The original batch used 12 matched seed blocks
per condition (72 populations). The Stage 2 closure batch adds eight matched
seed blocks (`sb0013`--`sb0020`) to every condition (48 new populations), giving
20 seed blocks and 120 populations in the combined Stage 2 analysis.

| Cell | Biological comparison | Hosts | Escape fraction | Total return | Mutation rate |
|---|---|---:|---:|---:|---:|
| `c0021` | Migration-only, no host return | 100 | 0 | 0 | 0 |
| `c0022` | Mutation-free baseline host feedback | 100 | `1e-2` | `1e9` | 0 |
| `c0023` | Mutation enabled at baseline feedback | 100 | `1e-2` | `1e9` | `1e-10` |
| `c0024` | Many hosts at the same total return as `c0022` | 10,000 | `1e-4` | `1e9` | 0 |
| `c0025` | Weak feedback | 100 | `1e-3` | `1e8` | 0 |
| `c0026` | Strong feedback | 100 | `1e-1` | `1e10` | 0 |

All conditions use fixed-regional-pool migration with `m = 0.1`, neutral
within-host and free-living fitness, complete environmental trajectories, and
one-hour checkpoint targets. Adult strain counts are complete for the
100-host cells and use the deterministic 100-host panel for `H = 10,000`.

The first-pilot measurements project about 23.8 additional summed runtime hours
and 4.9 GiB for the 48-population closure batch, or about 59.5 hours and 12.2
GiB for all 120 Stage 2 populations. These are linear planning estimates. The
longest cell is projected at about 2.7 hours per population; actual HPC
performance should still be checked after the first completed closure seed
block. The 72 completed populations must remain in scratch because the combined
report audits and analyses all 120 populations together.

### Before launching

Pull the clean repository revision, activate the same `trophosome` mamba
environment, and enter the repository:

```bash
git pull --ff-only
eval "$(mamba shell hook -s bash)"
mamba activate trophosome
cd /home/qiulab/data/CRF_project/work/Modeling_trophosome
git status --short
trophosome --version
```

The source tree must be clean and the software version must be `0.7.0`. Reuse
the machine-local `experiments/work/trophosome/layout.local.json` created for
the first pilot. If it is absent, follow **Create the machine-local storage
layout** above before continuing.

Verify the frozen configurations and review all output destinations without
running the model:

```bash
python scripts/prepare_phase1_second_pilot.py --verify
bash scripts/hpc/launch_phase1_second_pilot_closure.sh --prepare-only
bash scripts/hpc/launch_phase1_second_pilot_closure.sh --dry-run
```

The closure preflight must report 48 populations, six sentinel cells, 250
passages, eight selected seed blocks out of 20 frozen seed blocks, and migration
fraction `m = 0.1`. It also checks every configuration checksum, selection
state, starting focal/regional composition, and output-retention mode.

Before the full launch, a non-reporting single-population check may be run and
resumed safely:

```bash
bash scripts/hpc/launch_phase1_second_pilot_closure.sh \
  --cell c0021 --seed-block sb0013 --no-report
```

This population is part of the frozen closure batch; it is not a disposable
extra replicate. The later closure launcher will detect and skip it.

### Full launch, interruption, and resume

Run inside `tmux` because the probed server does not expose a batch scheduler:

```bash
tmux new -s trophosome-second-pilot-closure
bash scripts/hpc/launch_phase1_second_pilot_closure.sh
```

Eight populations run concurrently by default, with two host workers per
population. Change this only after inspecting machine load:

```bash
TROPHOSOME_SECOND_PILOT_JOBS=4 \
  bash scripts/hpc/launch_phase1_second_pilot_closure.sh
```

Detach from `tmux` with `Ctrl-b`, then `d`, and reconnect with:

```bash
tmux attach -t trophosome-second-pilot-closure
```

`Ctrl-c` requests an orderly stop. Run the same closure launcher again to skip
complete populations and resume interrupted ones from their newest valid
checkpoints. The closure wrapper fixes the selection to `sb0013`--`sb0020`; any
additional options such as `--jobs`, `--cell`, or `--no-report` are forwarded to
the shared Stage 2 runner. Seed blocks for later confirmatory experiments must
use a separately frozen series rather than reusing these exploratory seeds.
Raw results are stored below:

```text
/home/qiulab/data/CRF_project/scratch/trophosome/p01-neutral-feedback/
  s02-equilibrium-precision-v210-m010-g250/
```

### Automatic and stand-alone report

Verify the report libraries before starting the full run:

```bash
python -c 'import matplotlib, numpy, reportlab; print("reporting dependencies available")'
```

After all 120 populations complete, the launcher automatically audits the raw
outputs, creates the analysis tables and six biological figures, and writes:

```text
output/pdf/phase1-second-pilot-v210-m010-g250-report.pdf
docs/phase1-second-pilot-v210-m010-g250-report.md
docs/figures/phase1-second-pilot-v210-m010-g250-report/
```

The PDF is self-contained. The Markdown copy and PNG figures are editable. The
report explains environmental D0, D1, D2, evenness and compositional change;
late-run stationarity diagnostics; the post-hoc diagnostic separating temporal
stability from persistent seed-block heterogeneity; the earliest assessment from
which the registered screen remains satisfied; continuing fluctuations; and
recommended replicate numbers for the confirmatory experiment.

No report is created unless all 120 committed outputs pass their version,
configuration, size, final-checksum, reservoir-capacity, trajectory-completeness
and migration audits. A report error never alters the raw simulations. Build or
rebuild the report later, without launching simulations, using either:

```bash
bash scripts/hpc/launch_phase1_second_pilot.sh --report-only
```

or the direct stand-alone command:

```bash
python scripts/build_phase1_second_pilot_report.py \
  --repository "$(pwd -P)" --force
```

Without `--force`, an unchanged report is skipped using a fingerprint of the
120 completion records, design, manifest, analysis code, and report code. To run
simulations without trying the automatic report, add `--no-report`.

## Phase 1 Stage 3 Wave 1: first mapping wave

This is the first **main parameter-mapping batch**, not a rerun of either pilot.
The [frozen part-one design](../../docs/phase1-stage3-wave1.md) contains 24 new cells
(`c0027`-`c0050`) x twelve matched seed blocks (`sb0001`-`sb0012`) = 288 new populations,
all at 100 passages, `m=0.1`, and at most 10,000 hosts. The shared no-return
control reuses twelve Stage 2 c0021 passage-100 outcomes, giving 25 primary
conditions and 300 primary populations. Five other Stage 2 conditions are
supplementary only. No reused pilot is rerun. Selection remains off
in both habitats. Model/software/output versions remain 2.1.0/0.7.0/2.3.0.

### 1. Update and verify the environment

The current part-one design is frozen in commit `d0fc904`; use that revision
or a later revision containing it. Connect to the server, enter the existing
repository and update it:

Finish any active Stage 2 jobs before updating this checkout. Checkpoints are
tied to their original source fingerprint; if an older run still needs to be
resumed, keep its original revision in a separate checkout until it finishes.

```bash
cd /home/qiulab/data/CRF_project/work/Modeling_trophosome
git pull --ff-only
eval "$(mamba shell hook -s bash)"
mamba activate trophosome
python -m pip install -e '.[report]'
trophosome --version
git status --short
```

The version should be `0.7.0` and Git status should be empty before launching.
If Git reports local changes or a pull conflict, stop and inspect them rather
than overwriting them. Reuse the existing `layout.local.json`; if missing,
follow [the one-time storage setup](#create-the-machine-local-storage-layout).
There is no need to regenerate the frozen TOMLs on the HPC.

### 2. Prepare the 288 isolated run directories (no simulation)

```bash
python scripts/prepare_phase1_stage3_wave1.py --verify
bash scripts/hpc/launch_phase1_stage3_wave1.sh --prepare-only
bash scripts/hpc/launch_phase1_stage3_wave1.sh --dry-run
```

Expected: 317 frozen files verified and a preflight listing 288 new populations.
All new raw outputs go under the configured scratch root, in
`p01-neutral-feedback/s03-parameter-map-wave1-v210-m010-g100/`.
Existing Stage 1 and Stage 2 outputs are untouched.
The old unlaunched g250 matrix has been replaced. Do not reuse its TOMLs or
scratch paths; verify that the launcher prints **100 passages** before launch.

### 3. Run three safety populations first

Use the site's permitted compute session/allocation. On the previously probed
server, which did not expose a scheduler, use `tmux`:

```bash
tmux new -s trophosome-stage3-wave1
bash scripts/hpc/launch_phase1_stage3_wave1.sh --smoke-only --jobs 3
```

This runs c0034 (H=100, mutation on, 99% release), c0049 (H=10,000, mutation
off), and c0050 (H=10,000, mutation on), all at alpha=0.99, with `sb0001`.
They are three of the 288 planned new populations. Detach with
`Ctrl-b`, then `d`; reconnect with:

```bash
tmux attach -t trophosome-stage3-wave1
```

### 4. Review the measured resource check

After the three safety populations finish:

```bash
bash scripts/hpc/launch_phase1_stage3_wave1.sh --check-smoke
```

Look for `"passed": true`. The check audits all three completions and estimates
full-wave runtime/storage from their measurements with a 2x safety margin.
Mutation-enabled costs interpolate between H=100 and H=10,000; mutation-free
costs scale from H=10,000. No-return and supplementary references add no new runs.
It requires at most 48 projected hours per population, less than 350 GiB
projected output and sufficient free scratch space. Confirm your user quota
and compute allocation separately. These are projections, not hard runtime
limits or a guarantee of a 48-hour entire batch. If the screen fails, review
its complete output before proceeding; do not bypass the check.
A resumed safety population also needs review because the existing timing
record covers only the most recent attempt.

### 5. Finish the first wave

In the same persistent compute session:

```bash
bash scripts/hpc/launch_phase1_stage3_wave1.sh
```

The launcher verifies the safety gate again, audits and skips the three
completed safety runs, then runs the remaining 285 populations. By default,
eight populations run simultaneously, with two host workers each. To lower
the load, use `--jobs 4` (or set `TROPHOSOME_STAGE3_JOBS=4`). Never exceed your
CPU allocation; population-manager processes also use some CPU.

`Ctrl-c` requests a graceful stop. Repeating the same command resumes from
the latest valid checkpoints and skips audited completed populations. Two
recovery checkpoints are retained while a run is active, targeting one per
hour at completed host-passage boundaries. Per-run `run.out`, `run.err`, and
`execution-summary.json` files are in scratch, not the repository.

### 6. Automatic and stand-alone reports

When all 288 new populations and the frozen references pass the audit, the
launcher automatically creates:

```text
output/pdf/phase1-stage3-wave1-v210-m010-g100-report.pdf
docs/phase1-stage3-wave1-v210-m010-g100-report.md
docs/figures/phase1-stage3-wave1-v210-m010-g100-report/
```

The self-contained PDF and editable companion include diversity at passage
100, Shannon/Simpson and Hill indices, individual TV trajectories, paired
H-by-feedback interactions and precision/late-drift checks. The report avoids
assuming equilibrium. All comparisons reuse the matching Stage 2 passage-100
endpoints, never passage 250. Off-grid references are displayed at their actual
alpha values, not relabelled as 0.1 or 0.99.

Rebuild it at any time after completion, without launching simulations:

```bash
bash scripts/hpc/launch_phase1_stage3_wave1.sh --report-only
```

Or, from the activated environment:

```bash
python scripts/build_phase1_stage3_wave1_report.py --repository "$(pwd -P)"
```

Both paths re-audit the data on every build. Do not pipe them through `head`.
`--no-report` defers automatic reporting if necessary; a report failure never
requires rerunning valid simulations. Derived analysis tables and the report
completion record live in
`experiments/work/trophosome/p01-neutral-feedback/analysis/s03-parameter-map-wave1-v210-m010-g100-derived/`.
No raw files are automatically deleted. Review the report before archiving
results or selecting the next adaptive batch.

## Phase 1 Stage 3 Wave 2: adaptive mapping wave

Wave 2 tests host number by infection bottleneck and host feedback by regional
exchange. Its complete passage-100 analysis has 40 conditions and 12 matched
seed blocks: 408 new populations plus 72 exact reused populations. The adaptive
continuation is bounded at passages 500 and 1,000 and is described biologically
in [`docs/phase1-stage3-wave2.md`](../../docs/phase1-stage3-wave2.md).

After pulling the frozen revision, activate the `trophosome` environment and
confirm that the maintained model source is clean. Reuse the machine-local
`layout.local.json` described below.

```bash
eval "$(mamba shell hook -s bash)"
mamba activate trophosome
cd /home/qiulab/data/CRF_project/work/Modeling_trophosome
git status --short
trophosome --version
python scripts/prepare_phase1_stage3_wave2.py --verify
```

Review and prepare the initial batch without simulating:

```bash
bash scripts/hpc/launch_phase1_stage3_wave2.sh --prepare-only
bash scripts/hpc/launch_phase1_stage3_wave2.sh --dry-run
```

The dry run must report 408 new populations toward passage 100. Run the three
included safety populations and assess their observed time and storage:

```bash
bash scripts/hpc/launch_phase1_stage3_wave2.sh --smoke-only
bash scripts/hpc/launch_phase1_stage3_wave2.sh --check-smoke
```

If the safety gate passes, start the full initial batch inside `tmux`:

```bash
tmux new -s trophosome-stage3-wave2-g100
bash scripts/hpc/launch_phase1_stage3_wave2.sh
```

At the end of the complete passage-100 batch, the launcher freezes the adaptive
decision, compiles the complete passage-100 primary analysis tables, and builds
the self-contained adaptive-horizon report. If an earlier run completed before
the table compiler was available, compile the tables without simulating:

```bash
bash scripts/hpc/launch_phase1_stage3_wave2.sh --summarize-only
```

This reads the 408 new scratch outputs and combines them with the 72 frozen
reused trajectories. It writes portable TSV tables and an audit below
`experiments/work/trophosome/p01-neutral-feedback/analysis/`
`s03-parameter-map-wave2-v210-adaptive-g1000-derived/`. The operation is safe
to repeat and does not alter checkpoints or raw outputs.

The compiled files are:

- `analysis-inputs-g100.tsv`: provenance and passage-100 prefix checksums;
- `environment-trajectories-g100.tsv`: 48,480 environmental states;
- `run-endpoints-g100.tsv` and `run-tail-summaries-g100.tsv`: one row per
  population at the endpoint and over passages 51-100;
- `cell-summaries-g100.tsv`: means and 90% intervals for all 40 conditions;
- `h-by-b-paired-contrasts.tsv` and `h-by-b-model-comparison.tsv`;
- `alpha-by-m-contrasts.tsv` and `alpha-by-m-interactions.tsv`; and
- `analysis-audit-g100.json` and `analysis-summary-g100.json`.

Only these portable derived files need to be committed or copied back from the
HPC. Do not add the raw scratch directories to Git.

Compile the master X explanatory matrix, Y passage-100 ancestral-lineage
frequency matrix, Y′ pairwise-TV matrix, and passage 0--100 ancestral-lineage
trajectory table for PRC with:

```bash
bash scripts/hpc/launch_phase1_stage3_wave2.sh --community-only
```

This command reads the completed Stage 2, Wave 1 and Wave 2 scratch outputs. It
traces retained Wave 1 mutants to their original ancestral lineages at every
required passage, validates the common sample order and complete trajectories,
and writes the portable table set under
`s03-parameter-map-community-g100-derived/`. The master X table identifies the
Wave 1, Wave 2A and Wave 2B subsets; do not analyse the unfiltered master
distance matrix or combine all cells in one PRC. See the
[community-analysis input guide](../../docs/phase1-stage3-dbrda-inputs.md) for
definitions and the
[annotated R Markdown workflow](../../docs/phase1-stage3-community-analysis.Rmd)
for db-RDA, Hellinger RDA, and PRC code.

The compiler processes four source populations concurrently by default and
prints completed-source counts, processing rate, cache hits, and ETA. It writes
an exact per-source cache below the machine-local scratch tree. Repeating an
interrupted command reuses every source whose configuration and committed raw
outputs still match. Start conservatively on shared storage:

```bash
TROPHOSOME_COMMUNITY_WORKERS=4 \
  bash scripts/hpc/launch_phase1_stage3_wave2.sh --community-only
```

Use `--endpoint-only` when only X, Y, and Y′ are needed, or `--prc-only` when
only the passage 0--100 trajectory is needed. Both modes use the same cache.
Use `TROPHOSOME_COMMUNITY_GZIP_LEVEL=1` for the default fast PRC compression.
The old `--dbrda-only` spelling remains a deprecated compatibility alias but is
no longer shown in command help.

Rebuild the current adaptive-horizon report at any time without accessing
scratch or launching simulations:

```bash
bash scripts/hpc/launch_phase1_stage3_wave2.sh --report-only
```

The PDF is written to `output/pdf/` and its editable Markdown companion to
`docs/`. This report covers the adaptive time-horizon decision. A full H-by-B,
alpha-by-m and diversity report still requires portable derived endpoint tables
from the HPC scratch results.

The initial launcher stops every new trajectory cleanly at passage 100. When
all 408 states pass their checksum audit, it freezes the outcome-dependent
passage-100 decision. It does not start the next boundary. Review it with:

```bash
python -m json.tool \
  experiments/work/trophosome/p01-neutral-feedback/analysis/\
s03-parameter-map-wave2-v210-adaptive-g1000-derived/\
adaptive-horizon-decision-g100.json
```

Then review the authorized continuation without running it:

```bash
bash scripts/hpc/launch_phase1_stage3_wave2.sh --horizon 500 --dry-run
```

Start only those selected populations, preferably in a new `tmux` session:

```bash
tmux new -s trophosome-stage3-wave2-g500
bash scripts/hpc/launch_phase1_stage3_wave2.sh --horizon 500
```

After the passage-500 states are audited, the launcher freezes the second
decision. Inspect it and then explicitly launch the final authorized subset:

```bash
python -m json.tool \
  experiments/work/trophosome/p01-neutral-feedback/analysis/\
s03-parameter-map-wave2-v210-adaptive-g1000-derived/\
adaptive-horizon-decision-g500.json

bash scripts/hpc/launch_phase1_stage3_wave2.sh --horizon 1000 --dry-run
tmux new -s trophosome-stage3-wave2-g1000
bash scripts/hpc/launch_phase1_stage3_wave2.sh --horizon 1000
```

To rebuild a missing decision without simulating, use `--assess-only` with
`--horizon 100` or `500`. If the decision already exists, the assessor refuses
to replace a different result. Repeating a launcher safely skips a trajectory
that already reached the requested boundary and resumes a valid checkpoint for
an interrupted one.

`Ctrl-c` requests a clean stop; repeat the same command to resume. Do not edit
the model package (`src/trophosome/` or `pyproject.toml`) between boundaries,
because every continuation verifies the source checksum stored in its
checkpoint. Set `TROPHOSOME_STAGE3_WAVE2_JOBS` to change the default eight
simultaneous populations after reviewing the safety measurements.

## Phase 1 Stage 3 Wave 3: bridge experiment

Wave 3 adds the
[14 core bridge cells and both extension cells](../../docs/phase1-stage3-wave3.md).
The 16 conditions use six matched seed blocks, giving 96 new populations at
passage 100. They fill the alpha × B, H × m and B × m gaps in the earlier
design. Mutation and selection remain off, the reservoir capacity is
(10^9), and the fixed regional source starts with the same 100-lineage
composition as the focal reservoir.

After this implementation has been committed and pushed, finish or preserve
any active job tied to an older source revision. Then update the HPC checkout:

```bash
cd /home/qiulab/data/CRF_project/work/Modeling_trophosome
git pull --ff-only
eval "$(mamba shell hook -s bash)"
mamba activate trophosome
python -m pip install -e '.[report]'
git status --short
trophosome --version
```

The version should be 0.7.0 and the maintained source should be clean. Reuse
the existing machine-local `layout.local.json`. Configure and test the GitHub
completion notice once if this has not already been done:

```bash
bash scripts/hpc/configure_github_notifications.sh
```

### 1. Verify and prepare without simulating

```bash
python scripts/prepare_phase1_stage3_wave3.py --verify
bash scripts/hpc/launch_phase1_stage3_wave3.sh --prepare-only
bash scripts/hpc/launch_phase1_stage3_wave3.sh --dry-run
```

Expected: 116 frozen files and both registries verify; the dry run lists 96
populations, 100 passages, and 16 bridge cells. Raw outputs are isolated below
`p01-neutral-feedback/s03-parameter-map-wave3-v210-bridge-g100/` in the
configured scratch tree.

### 2. Run and assess the three included safety populations

```bash
tmux new -s trophosome-stage3-wave3-smoke
bash scripts/hpc/launch_phase1_stage3_wave3.sh --smoke-only --jobs 3
```

The safety subset is c0098 (H=100), c0096 (H=1,000), and c0100 (H=10,000), all
with `sb0001`. These populations are part of the final 96. After they finish,
inspect the conservative 2× resource projection:

```bash
bash scripts/hpc/launch_phase1_stage3_wave3.sh --check-smoke
```

Proceed only when it reports `"passed": true` and the projected storage and
runtime fit the server allocation. A resumed smoke run is deliberately sent
for manual review because its latest timing record may not cover the entire
trajectory.

### 3. Finish Wave 3

Start the full launcher in a persistent compute session:

```bash
tmux new -s trophosome-stage3-wave3
bash scripts/hpc/launch_phase1_stage3_wave3.sh
```

It audits and skips the three completed safety populations, then runs the
remaining 93. The default is eight simultaneous populations with two host
workers each. To reduce that load:

```bash
TROPHOSOME_STAGE3_WAVE3_JOBS=4 \
  bash scripts/hpc/launch_phase1_stage3_wave3.sh
```

`Ctrl-c` requests a graceful stop. Repeating the same command resumes valid
checkpoints and skips audited completions. A real launch, including
`--smoke-only`, requests the standard GitHub success/failure notice when the
job exits. Preflight and analysis-only commands do not create notices.

### 4. Compile the updated community-analysis tables

After all 96 populations finish, generate the updated master X, Y, Y-prime and
PRC tables directly from HPC scratch:

```bash
bash scripts/hpc/launch_phase1_stage3_wave3.sh --community-only
```

This read-only operation includes Waves 1, 2 and 3. It writes a separate
portable release under:

```text
experiments/work/trophosome/p01-neutral-feedback/analysis/
s03-parameter-map-community-wave3-g100-derived/
```

The endpoint master has 876 analysis rows backed by 828 unique simulated
populations. The additional `wave3_bridge` analysis set has 96 rows. Use
`source_run_id` to remove cross-panel aliases when building the combined
bridge-augmented model; do not analyse the unfiltered master distance matrix.

Compilation uses the existing resumable per-source cache. Four concurrent
source readers are the default; reduce this on a busy shared filesystem if
needed:

```bash
TROPHOSOME_COMMUNITY_WORKERS=2 \
  bash scripts/hpc/launch_phase1_stage3_wave3.sh --community-only
```

To rebuild only the passage-100 X/Y/Y-prime triplet or only the passage 0--100
PRC table, use:

```bash
bash scripts/hpc/launch_phase1_stage3_wave3.sh --endpoint-only
bash scripts/hpc/launch_phase1_stage3_wave3.sh --prc-only
```

These compilation commands never launch or modify a population. Copy or
commit the portable derived directory after reviewing
`community-input-audit-g100.json`; leave raw scratch outputs outside Git.
