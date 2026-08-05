# redshift-ms Proteomics Preset: DOE Parameter Screen

> **Correction (superseded conclusion below):** this document's recommended
> `epsilon=0.3` was derived by scoring the sweep with a plain
> `purity * completeness` product, which badly underweights purity changes
> near the ceiling this domain operates in (e.g. purity 0.997->0.941 "looks
> like" a few points but is actually an ~19x increase in clustering error
> rate). Re-scored by `completeness / (1-purity)` across a finer sweep
> (`run_proteomics_eps_reanalysis.sh`), the real interior optimum on all
> three datasets is **`epsilon=0.05`**, not 0.3 -- this is what
> `SpectralExperiment::proteomics()` actually ships with. See
> `oxidems_lib/publication/main.tex`, "Tuning and Validation of the
> Proteomics Preset", for the full corrected derivation. The rest of this
> document is kept as the historical record of the screen itself (which is
> still valid) and its now-superseded epsilon conclusion -- read the
> auxiliary-factor findings (transform, tolerances, min_peaks/min_mz_range)
> as correct; read every `epsilon=0.3` recommendation as corrected to 0.05.

Validates redshift-ms clustering against MS-GF+ database search as ground
truth, on three label-free (non-multiplexed) human proteomics datasets
(PXD000561, PXD000865, PXD004452), via a 2-level factorial Design of
Experiments (DOE) screen followed by a targeted refinement round. This
mirrors the same screen-then-refine methodology already used to tune the
metabolomics preset.

## Cross-domain universal preset (proteomics + metabolomics)

The proteomics-only preset below bakes in a single fixed `epsilon=0.3`. That's
fine for a proteomics-only tool, but `epsilon` is the dominant factor
controlling the purity/completeness tradeoff and its optimum is domain- and
even dataset-dependent (see the metabolomics benchmarks below, where purity
degrades much faster with rising epsilon than in proteomics). For a
general-purpose default that has to work on *either* domain without
specialized tuning, `epsilon` is kept as a permanent free, user-facing dial
instead of a baked-in value. The question this section answers: what should
the other 7 factors be, so that whatever `epsilon` a user picks, the
purity-vs-completeness tradeoff is as favorable as possible across *both*
domains?

**Objective**: maximize the worst-case (across all 5 benchmarks) trapezoidal
AUC of the purity(x)-axis vs. completeness(y)-axis curve traced as `epsilon`
varies, over the 5 available benchmarks -- 3 proteomics (PXD000561,
PXD000865, PXD004452) + 2 metabolomics library-search benchmarks (MoNA,
GNPS, from the metabolomics preset's own screen).

### Final universal auxiliary preset

```
--fragment-tolerance 0.05da --precursor-tolerance 20ppm --transform none \
--top-n-peaks 150 --min-peaks 3 --min-relative-intensity 0.0 --min-mz-range 50
```

`epsilon` is deliberately not included -- pick it per the tradeoff curve
below.

Note this differs from the proteomics-only preset above in `top_n_peaks` (150
vs. 50) and, notably, `min_mz_range` (50 vs. 100, see caveat below).

### Methodology (3 phases)

1. **Phase 1 -- crude shortlist** (`shortlist_universal_auxiliary.py`): mined
   the existing 2-level screens (proteomics 8-factor screen + metabolomics
   screen) for the auxiliary-factor combinations common to all 5
   benchmarks (`min_mz_range` and `epsilon` excluded from the combination
   key), computed a crude 2-point AUC per combination per benchmark, and
   picked the combination maximizing the *worst-case* AUC across all 5.
   Winner: `fragment_tolerance=0.05, precursor_tolerance=20, transform=none,
   top_n_peaks=150, min_peaks=3, min_relative_intensity=0.0`
   (limited by PXD004452). Full ranked shortlist in
   `phase1_shortlist_final.json`.
2. **Phase 2 -- fine sweep** (`factors/universal_epsilon_auc_sweep.json`):
   fixed the Phase 1 winner, swept `epsilon` in `{0.02, 0.05, 0.1, 0.2, 0.3,
   0.5}` x `min_mz_range` in `{50, 100}` (12 runs) on all 5 benchmarks.
3. **Phase 3 -- proper AUC** (`compute_universal_auc.py`): computed real
   trapezoidal AUC (not the crude 2-point estimate) per benchmark per
   `min_mz_range`, picked the `min_mz_range` maximizing worst-case AUC across
   benchmarks, and produced the final epsilon-response table at that setting.

### Epsilon-response curve (final, at `min_mz_range=50`)

| benchmark | AUC | purity/completeness pattern |
|---|---|---|
| PXD000561 | 0.1507 | purity 0.99→0.76 as epsilon 0.02→0.5; completeness 0.21→0.66 |
| PXD000865 | 0.1377 | purity 0.997→0.77; completeness 0.18→0.63 |
| PXD004452 | 0.0887 | purity 0.999→0.82; completeness 0.17→0.50 |
| MoNA | 0.0342 (worst case, binding) | purity 0.87→0.79; completeness 0.18→0.49 |
| GNPS | 0.0850 | purity caps ~0.52 regardless of epsilon; completeness 0.37→0.59 |

Qualitative guidance for picking `epsilon` within the dial:
- `0.05-0.10`: high purity everywhere (0.86-1.00), low-moderate completeness
  (0.14-0.50) -- conservative default.
- `0.20`: purity still >=0.85 on everything except GNPS (~0.52);
  completeness jumps to 0.31-0.60. Reasonable balanced default.
- `0.30+`: metabolomics purity starts degrading fast (MoNA 0.83); proteomics
  holds up better (still >=0.94).
- `0.50`: purity collapses even on proteomics (0.76-0.82) -- past the useful
  range for most uses.

GNPS is structurally different: its purity ceiling (~0.52) doesn't move with
`epsilon` at all -- a spectral-library redundancy ceiling (near-duplicate
library entries with different identities), not something these factors can
fix.

### Caveats specific to this section

- **`min_mz_range` reversal vs. the proteomics-only screen**: the
  proteomics-only screen (below) found `min_mz_range` has *zero* measurable
  effect. That's still true for pure proteomics data. It matters here because
  metabolomics benchmarks are far more sensitive to it. The universal value
  (50) is chosen for the worst-case benchmark (MoNA, which prefers 50 over
  100: 0.0342 vs. 0.0255) and happens to be a no-op for proteomics, so there's
  no cross-domain tension on this factor -- it's a free win for metabolomics
  with no proteomics cost.
- Same single-replicate-per-cell caveat as the rest of this document applies
  to Phases 1-3.
- All 5 Phase 2 metrics directories (for reproducing Phase 3's AUC
  computation) are under `<dataset>_universal_auc_out/metrics/` next to each
  dataset's other DOE outputs (3 proteomics dirs alongside the screen/
  refinement outputs; the 2 metabolomics dirs under `metabolomics/`).

## Recommended settings (proteomics-only, fixed epsilon)

```
--epsilon 0.3 --fragment-tolerance 0.05da --precursor-tolerance 20ppm \
--transform none --top-n-peaks 50 --min-relative-intensity 0.01 \
--min-peaks 3 --min-mz-range 100
```

`min_peaks` and `min_mz_range` are confirmed to have **zero** measurable
effect on purity or completeness in any dataset tested (identical outputs
across their tested levels) -- any reasonable value is fine; 3 / 100 are
just the screen's low levels.

This is a single, robust, cross-dataset default chosen to minimize worst-case
regret, not any one dataset's individual optimum (see below). If you're
tuning for one specific dataset rather than shipping a general preset, the
per-dataset optimum may differ slightly:

| Dataset | epsilon | transform | top_n_peaks | score | regret vs. universal default |
|---|---|---|---|---|---|
| PXD000561 | 0.3 | sqrt | 50 | 0.612 | universal default scores 0.604 (1.27% regret) |
| PXD000865 | 0.3 | none | 50 | 0.564 | universal default is this exact optimum (0% regret) |
| PXD004452 | 0.3–0.5 (flat) | sqrt | 50 | 0.492 | universal default scores 0.489 (0.58% regret) |

`transform` and `top_n_peaks` are the only factors with a genuine per-dataset
interaction (the single best combination differs by dataset even though
`transform=none` wins on average). `transform=none, top_n_peaks=50` was
chosen because it has the smaller worst-case regret (1.27%) against the
alternative (`sqrt`, 2.76% worst-case regret) -- see "Methodology" below for
how this was derived from the data, not asserted.

`score = weighted_purity * weighted_completeness`, both in `[0, 1]`; see
"Metrics" below for exact definitions.

## Layout

```
doe/
  generate_grid.py           # builds a full-factorial run grid from a factors JSON
  run_row.py                 # runs redshift-ms + evaluate_clustering.py for one grid row
  run_grid.py                # concurrency-controlled driver over every row in a grid
  evaluate_clustering.py     # purity/completeness computation against ground truth
  analyze_grid.py            # main-effects / top-N / best-tradeoff report over a metrics/ dir
  submit_slurm_node_local.sh # optional SLURM convenience wrapper (node-local staging)
  shortlist_universal_auxiliary.py # Phase 1: crude 2-point AUC shortlist across all 6 benchmarks
  compute_universal_auc.py         # Phase 3: proper trapezoidal AUC + epsilon-response table
  prepare_metabolomics_library.py  # builds the MoNA/GNPS library-search benchmarks
  factors/
    proteomics_screen.json             # the 8-factor 2-level screen (256 runs)
    proteomics_epsilon_refinement.json # the follow-up epsilon x transform x top_n_peaks sweep
    metabolomics_screen.json           # the metabolomics preset's own 2-level screen
    universal_epsilon_auc_sweep.json   # Phase 2: fine epsilon x min_mz_range sweep (12 runs)
  requirements.txt
```

The core pipeline (`generate_grid.py` / `run_row.py` / `run_grid.py` /
`evaluate_clustering.py` / `analyze_grid.py`) is plain Python + pandas, with
no SLURM or cluster-path dependency -- it runs identically on a laptop, a CI
runner, or one HPC node. `submit_slurm_node_local.sh` is an optional wrapper
around it for running at HPC scale: it stages the input spectra, ground
truth, and redshift-ms binary onto one node's local disk (avoiding repeated
network-storage I/O during the O(n log n)-ish-per-partition clustering step),
runs the grid there, and syncs results back. Skip it and call `run_grid.py`
directly if you don't need that.

## Reproducing

Inputs needed per dataset: a text file listing spectrum file paths (one per
line), and a ground-truth CSV with `USI,PeptideSequence` columns (MS-GF+
search results reduced to one row per identified spectrum).

**Single machine / no SLURM:**
```bash
python3 generate_grid.py --factors factors/proteomics_screen.json \
  --dataset PXD000561 --out-dir results/PXD000561_screen --phase screen

python3 run_grid.py \
  --grid-csv results/PXD000561_screen/PXD000561_screen_grid.csv \
  --input-list PXD000561_spectra.txt \
  --ground-truth PXD000561_ground_truth.csv \
  --metrics-dir results/PXD000561_screen/metrics \
  --redshift-bin /path/to/redshift-ms \
  --concurrency 8

python3 analyze_grid.py \
  --grid-csv results/PXD000561_screen/PXD000561_screen_grid.csv \
  --metrics-dir results/PXD000561_screen/metrics
```

**HPC via SLURM, one node per dataset, node-local staging:**
```bash
./submit_slurm_node_local.sh PXD000561 <node> PXD000561_spectra.txt \
  PXD000561_ground_truth.csv /path/to/redshift-ms \
  factors/proteomics_screen.json screen 96 8
```

Repeat with `factors/proteomics_epsilon_refinement.json` and `--phase
refinement` as a follow-up round once the screen results are in.

## Metrics

For each cluster: **purity** = (largest single-peptide-identity's spectrum
count in that cluster) / (cluster size), weighted by cluster size across all
clusters (`weighted_purity`).

For each ground-truth peptide with at least `--min-peptide-support` (default
2) annotated spectra: **completeness** = (that peptide's spectrum count in
its single largest cluster) / (**that peptide's total annotated spectrum
count in the ground-truth database**), weighted by that total count across
all qualifying peptides (`weighted_completeness`).

The bolded part is the important detail: the denominator is the peptide's
*full* annotated count, not just however many of its spectra happened to end
up in some cluster. This matters because redshift-ms's clustering step
(`graph_dbscan`) is real DBSCAN with a noise concept -- any spectrum with
zero qualifying similarity edges becomes unclustered "noise", not a
singleton cluster. An earlier version of this metric computed completeness
only over the clustered subset, which meant a setting that excluded almost
the entire corpus as noise (very strict `epsilon`) could still show a
deceptively high completeness score on whatever tiny, easy, near-duplicate
subset survived -- confirmed concretely: `epsilon=0.001` on PXD004452
clustered only 1,769 of the corpus's spectra (65 of 3,399,980 ground-truth
annotated spectra matched at all) yet the old metric reported
`completeness=0.909`. Fixed, it reports `~0.0000` for that same run, which is
the correct read: that setting clustered essentially nothing. This is why
`epsilon=0.3` -- discarded as "worse" in earlier passes over this data under
the old metric -- turned out to be the actual optimum once completeness
properly penalized noise-exclusion.

`purity` and `completeness` pull in different directions and the tradeoff is
real, not an artifact of a bad metric: pushing `epsilon` down past ~0.3
buys purity back at real completeness cost (fewer spectra qualify for
clustering at all); pushing it up past ~0.3 buys completeness at real purity
cost (more false-positive edges connect different peptides). `score = purity
* completeness` has a genuine interior optimum at that crossover, not a
boundary artifact -- confirmed by testing well past it (up to `epsilon=0.7`,
where purity collapses to 0.42-0.68 across all three datasets).

## Methodology

1. **Screen** (`factors/proteomics_screen.json`): 8 factors x 2 levels,
   full-factorial, 256 runs/dataset. Levels centered on the proteomics
   preset's existing defaults vs. a relaxed/alternate level, same approach
   used for the metabolomics preset. `precursor_tolerance`'s high level is
   20ppm rather than 50ppm: 50ppm was tried first and caused OOM under
   concurrent execution (wide precursor window -> combinatorial candidate-
   pair blowup) without any corresponding quality benefit.

   Main effects (256 runs/dataset, corrected metric):
   - `epsilon`: dominant factor. 0.3 beats 0.05 by a wide margin in every
     dataset (completeness ~0.45-0.58 vs. ~0.16-0.21), at a real but much
     smaller purity cost (~0.97-0.99 vs. ~0.998). Confirmed as a genuine
     interior optimum, not a boundary artifact, by the refinement round below.
   - `fragment_tolerance=0.05`, `precursor_tolerance=20ppm`,
     `min_relative_intensity=0.01`: consistent, robust winners in every
     dataset, small effect sizes.
   - `transform`: `none` wins on average in every dataset, but the single
     best row differs by dataset (PXD000561 wants `sqrt` at its own optimum
     corner) -- a genuine interaction, not resolvable by picking one value
     that's optimal everywhere.
   - `top_n_peaks`: weak, corner-dependent effect, same caveat as `transform`.
   - `min_peaks`, `min_mz_range`: zero measurable effect in any dataset.

2. **Refinement** (`factors/proteomics_epsilon_refinement.json`): since
   `epsilon=0.3` was the highest level tested in the screen, a follow-up
   sweep (`epsilon` in `{0.3, 0.5, 0.7}` x `transform` x `top_n_peaks`, 12
   runs/dataset) tested whether pushing it higher kept helping. It doesn't:
   `0.3` is at or within noise of the true peak in all three datasets (score
   already declining by `0.5`, collapsing by `0.7` as purity craters). This
   is what confirms `epsilon=0.3` as a genuine interior optimum rather than
   an artifact of the screen's tested range.

## Caveats

- Single-replicate point estimates per grid cell -- no confidence intervals.
  Effect sizes reported as "consistent across all three datasets" should
  still be read as directional, not statistically certified.
- `transform` and `top_n_peaks`'s per-dataset optimum disagreement means the
  single universal recommendation above is a robustness pick (minimizes
  worst-case regret), not literally optimal for any one dataset. Use the
  per-dataset table if tuning for a single dataset rather than shipping one
  general preset.
- `min_peptide_support` (default 2 in `evaluate_clustering.py`) excludes
  singleton-annotated peptides from the completeness calculation entirely;
  not varied in this screen.
