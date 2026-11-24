# Phase 0: second 64-host multi-lobule block

## Purpose

This extension adds 64 independent hosts to each of the eight lobulated
conditions in the complete Phase 0 recurrent-selection experiment. It retains
the original 64 hosts and increases the combined replication to 128 hosts per
condition.

The scientific conditions are unchanged:

- two whole-trophosome growth histories (`T/10` and `T`);
- two ramifying architectures (8,192 larger lobules and 131,072 smaller
  lobules);
- neutral and within-host-selection arms; and
- 32 sampled terminal lobules from every simulated host.

The extension uses seed blocks 4--7. The original experiment uses seed blocks
0--3, so no random stream or output block is reused. Each block contains 16 new
hosts per condition. All blocks live in the original scratch stage so the
existing streaming compiler can produce one combined 128-host report.

## Server workflow

The original 64-host experiment must be complete and must remain in scratch.
After pulling the committed extension, inspect it without writing anything:

```bash
bash scripts/hpc/launch_phase0_multilobule_selection_extension.sh --dry-run
```

Verify the original 32 blocks and create the extension manifest:

```bash
bash scripts/hpc/launch_phase0_multilobule_selection_extension.sh --prepare-only
```

Run the extension in a persistent session:

```bash
tmux new -s trophosome-phase0-multilobule-extension
bash scripts/hpc/launch_phase0_multilobule_selection_extension.sh
```

The default is eight concurrent condition blocks. To reduce server load:

```bash
TROPHOSOME_PHASE0_MULTILOBULE_JOBS=4 \
  bash scripts/hpc/launch_phase0_multilobule_selection_extension.sh
```

Repeating the same command audits and skips valid completed extension blocks.
After all 64 blocks (32 original plus 32 new) pass validation, the launcher
recompiles the tables and updates the stand-alone report for 128 hosts per
condition.

Audit or rebuild without simulation using:

```bash
bash scripts/hpc/launch_phase0_multilobule_selection_extension.sh --audit-only
bash scripts/hpc/launch_phase0_multilobule_selection_extension.sh --report-only
```
