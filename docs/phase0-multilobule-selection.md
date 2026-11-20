# Phase 0: population structure across terminal lobules

## Biological question

This experiment asks whether a ramifying trophosome creates different bacterial
communities in different terminal lobules, and whether within-host selection
strengthens or weakens that structure. It is designed for comparisons such as:

- neutral evolution versus within-host selection;
- fewer, larger lobules versus many, smaller lobules;
- rapid whole-trophosome growth versus growth continuing until host death;
- diversity inside one lobule versus diversity pooled across the host;
- compositional distance between closely and distantly related lobules.

The model does not simulate all 8,192 or 131,072 terminal lobules. Instead, it
chooses a finite collection of terminal lobules and simulates the smallest
branching subtree that connects them. This is exact for those sampled lobules
because branches that are not ancestral to a sampled terminal can never send
bacteria back after they separate.

![Sampled-subtree algorithm](figures/phase0-multilobule-selection/phase0-multilobule-sampled-subtree-algorithm.png)

## Algorithm in biological terms

For each simulated host:

1. Choose `q` terminal lobules uniformly without replacement. The default is
   `q=32`.
2. Grow the common founder lobule once.
3. At every relevant branch, divide every parental bacterium between the two
   daughters. Each daughter receives exactly half the cells. When both daughters
   lead to sampled terminals, their strain counts are exact complements.
4. Let the retained daughter populations grow independently. They never exchange
   migrants after a split.
5. Allow recurrent mutation in every simulated generation. A new mutant inherits
   its parent's within-host fitness plus a normally distributed effect with mean
   `-0.01` and SD `0.01`, truncated at zero fitness.
6. In the neutral arm, parental sampling is weighted by strain abundance only.
   In the selected arm, it is weighted by abundance times within-host fitness.
7. Record every sampled terminal at birth, at local maturity, and at host death.

Neutral and selected runs use the same sampled terminal topology for a given
history, architecture, seed block and host replicate. Their mutation and
reproduction draws are independent. This pairing prevents an accidental
difference in which parts of the trophosome were sampled from being mistaken for
an effect of selection.

When a simulated branch contains one strain, generations without mutation are
skipped using the exact probability of the first mutation time. Once two or more
strains are present, every Wright--Fisher generation is evaluated at strain-count
resolution. This changes speed, not the probability model.

## Frozen default design

The design crosses:

| Dimension | Levels |
|---|---|
| Whole-trophosome growth | reaches total capacity at `T/10`; reaches it at `T` |
| Architecture | 8,192 larger lobules; 131,072 smaller lobules |
| Within-host selection | disabled; enabled |

All eight conditions use `B=10`, `T=10,000`, and mutation probability
`mu=1e-5`. The default first experiment uses 64 simulated hosts per condition
and 32 sampled terminal lobules per host.

## Run on the Mac

Check the design without creating files:

```bash
cd /Users/maeva/Desktop/Modeling_trophosome
source .venv/bin/activate
python scripts/run_phase0_multilobule_selection.py --dry-run
```

Run a very small engineering check first:

```bash
MPLCONFIGDIR=/tmp/trophosome-mpl \
  python scripts/run_phase0_multilobule_selection.py \
  --smoke --jobs 1 \
  --output results/phase0-multilobule-selection-smoke
```

Then start the default experiment:

```bash
MPLCONFIGDIR=/tmp/trophosome-mpl \
  python scripts/run_phase0_multilobule_selection.py --jobs 1
```

Use `--jobs 2` only after the smoke run confirms that memory use is comfortable.
If interrupted, repeat the identical command with `--resume`. To add independent
replicates without overwriting the first block, use `--seed-block 1`.

## Complete experiment on the 940XA server

The complete design uses 64 hosts and 32 sampled terminal lobules in each of the
eight conditions. The dedicated HPC launcher divides the 64 hosts into four
restartable seed blocks of 16. On the server, run:

```bash
bash scripts/hpc/launch_phase0_multilobule_selection.sh --dry-run
bash scripts/hpc/launch_phase0_multilobule_selection.sh --prepare-only

tmux new -s trophosome-phase0-multilobule-smoke
bash scripts/hpc/launch_phase0_multilobule_selection.sh --smoke-only

bash scripts/hpc/launch_phase0_multilobule_selection.sh --check-smoke

tmux new -s trophosome-phase0-multilobule
bash scripts/hpc/launch_phase0_multilobule_selection.sh
```

The final command automatically resumes valid blocks, audits completion,
compiles the analysis tables and creates both standard and biologist-friendly
stand-alone reports. Full server setup, storage locations, resource controls
and recovery commands are documented in the
[HPC workflow guide](../scripts/hpc/README.md#phase-0-complete-multi-lobule-selection-experiment).

## Output files

Each condition and seed block is first saved as a restartable compressed block.
The runner then produces:

- `host-summary.csv`: alpha, gamma and beta diversity, haplotype FST, mean
  pairwise total-variation distance, founder loss and novel fixation for every
  simulated host;
- `terminal-summary.csv`: one row for every sampled terminal at birth, maturity
  and host death;
- `terminal-strain-counts.csv`: exact labelled strain counts and within-host
  fitness values behind each terminal summary;
- `terminal-pairwise.csv`: endpoint compositional distance for every terminal
  pair, together with the number of branching levels they share;
- `strain-occupancy.csv`: how many sampled terminal lobules contain each strain,
  plus its pooled abundance across the host;
- `condition-summary.csv`, a summary figure, and Markdown and stand-alone HTML
  reports.

Terminal lobules receive simple within-host IDs in exported tables. Their binary
patch addresses are not exported. The biologically useful relationship between
lobules is retained as pairwise shared branching depth.

## Interpretation

`alpha` diversity describes a typical terminal lobule. `gamma` diversity
describes the pooled sampled host. Their multiplicative ratio is `beta`
diversity. Haplotype FST and mean pairwise total-variation distance measure how
different terminal lobules have become. A high pooled diversity together with
low within-lobule diversity and high FST indicates that different strains have
become concentrated in different lobules.

The exact terminal count tables also support a later rupture experiment: choose
only `r` of the `q` recorded terminal lobules, pool the bacteria they release,
and ask how strongly the released population depends on which lobules happened
to break.
