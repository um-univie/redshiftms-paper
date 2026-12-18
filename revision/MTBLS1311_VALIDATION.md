# MTBLS1311 reference-mapped validation — 10 November 2026

**EX05 is PARTIAL.** The frozen runs now have a conditional quality analysis on
an unambiguously reference-mapped subset. **EX06 remains blocked on provenance**:
this is not a certified held-out evaluation. Neither request is marked DONE.

This addition addresses R2's request for homogeneous repeated-acquisition
metabolomics validation. It adds measured compound-ion recovery and explicitly
limited purity/error estimates, replacing the previous preparation-only report.
It does not establish whole-corpus chemical correctness or superiority to Falcon.

## Sources and annotation rules

The user supplied all six supplements to Narayanaswamy et al.,
[MetaboKit: a comprehensive data extraction tool for untargeted metabolomics](https://doi.org/10.1039/D0MO00030B).
The unchanged source files are retained under the artifact root below. S1
(`supp_d0mo00030b2.xlsx`, `ISF`) supplies single-compound empirical ion m/z values;
S2 (`supp_d0mo00030b3.xlsx`, `MetaboliteSTDMix_identification`) supplies mixture
membership, TrueRT in minutes, detection flags and isomer flags. The captions in
`supp_d0mo00030b1.pdf` establish the table meanings. Mouse-liver and DIA tables
are not used as labels. Source hashes are in `frozen_annotation_policy.json`.

S1 contains 86 rows / 84 unique normalized compound names; S2 contains 91 rows /
89 names. Duplicate glucose-6-phosphate and phosphoenolpyruvate records are
collapsed by identity, not counted as distinct standards. Their Order columns
do not match. Joining uses normalized name **and exact molecular formula**;
78 S1 compound names have a numeric S2 reference RT.

The policy was written before quality scoring and reads no clustering output:

1. Use S1 M+H, M+Na and M-H parent ions and S2 TrueRT, converted to seconds.
   Choline and acetylcholine are permanent `[M]+` cations, as explicitly recorded
   in S2, despite S1 placing their m/z values under M+H.
2. Require precursor agreement within **15 ppm** and RT within **±10 seconds**.
   The ±5 and ±20 second sensitivity analyses were also fixed before scoring;
   all three are reported. These are operational mapping windows, not an
   empirically calibrated identification false-discovery rate.
3. Exclude S2 isomer-flagged compounds, polarity-specific “Not detected” entries,
   absent reference RTs, and S1 m/z values given at two or fewer decimal places
   from primary assignments. Low-signal entries may still qualify.
4. Veto a match if another S1 parent, adduct or in-source fragment matches the
   same mass/RT window with a different ion identity. Identical duplicate source
   rows do not constitute ambiguity. This checks documented confounders, not all
   possible contaminants or unreported isomers.
5. Score the composite key `(standard name, ion charge, adduct, polarity-specific
   IDA series)`. Three replicates are pooled per polarity. Collision energy is
   explicitly unrecorded; identical energy conditions cannot be established.
   Reference ion charges are annotation fields only and are never inserted into
   the clustering input.

S2 contains run-specific feature columns named PosIDA-1/2/3 and NEGIDA-1/2/3,
matching the selected acquisition series. Its TrueRT range is compatible with
the measured run duration. This supports reference transfer to those acquisitions;
it does not resolve the deposited HILIC assay name versus short C18-gradient
description. The exact LC method remains uncertain. Software-predicted MS/MS
identifications in S2 are not treated as scan-level truth.

## Frozen processing and measured results

The six mzML inputs, export verification, unknown-charge diagnostic, binary and
commands are documented in [MTBLS1311_PREPARATION.md](MTBLS1311_PREPARATION.md).
The existing clustering outputs were scored without rerunning or retuning them:
metabolomics preset, epsilon 0.5, positive and negative acquisitions separated,
and **unknown-charge filtering explicitly disabled**. All input charges remain
unknown. Preprocessing retained 6,692 positive and 2,893 negative spectra; 6,007
and 2,478 were clustered. The output CSV contains clustered spectra only, so its
row count is not a preprocessing-retention count.

| Polarity | RT window (±s) | Labels / input | Labelled clustered | Conditional purity | Identity completeness | Erroneous / labelled pairs |
|---|---:|---:|---:|---:|---:|---:|
| Positive | 5 | 546 / 6,808 | 533 | 1.00000 | 0.97248 | 0 / 1,928 |
| **Positive** | **10 (primary)** | **618 / 6,808** | **605** | **1.00000** | **0.97569** | **0 / 2,668** |
| Positive | 20 | 638 / 6,808 | 625 | 1.00000 | 0.97488 | 0 / 2,870 |
| Negative | 5 | 386 / 3,457 | 319 | 1.00000 | 0.82642 | 0 / 1,224 |
| **Negative** | **10 (primary)** | **454 / 3,457** | **376** | **1.00000** | **0.82819** | **0 / 1,787** |
| Negative | 20 | 473 / 3,457 | 391 | 1.00000 | 0.82664 | 0 / 1,968 |

At the primary window there are **1,072 labelled scans, 65 compound names and
128 polarity/adduct-specific compound ions** (76 positive, 52 negative).
Labels cover **9.08%** of positive inputs and **13.13%** of negative inputs;
97.90% and 82.82% of those labelled scans are clustered. Overall clustering rates
use all nonempty MS2 inputs: 88.23% positive and 71.68% negative.
The 19 scans with conflicting reference ions are excluded. Wider windows can
introduce conflicts and therefore need not retain every narrower-window identity.

Purity is the sum of majority labelled-identity counts per cluster divided by all
labelled clustered scans. Pair error counts discordant labelled pairs divided by
all within-cluster labelled pairs. Identity completeness uses, for each compound
ion with at least two labels in the input, its largest recovered cluster count;
these counts are summed and divided by the full labelled input count for those
eligible ions. The primary completeness fractions are **602/617** and **376/454**.
Unclustered labelled scans remain in that denominator.

The primary labelled clusters contain **68 positive and 30 negative unlabelled
spectra** whose identities remain untested. A further 5,334 positive and 2,072
negative clustered spectra lie in clusters without any primary labels. Thus
conditional purity 1.0 and zero observed labelled-pair errors **do not establish
zero chemical error**, even inside the labelled clusters. Reference selection
excludes challenging isomers and uses precursor m/z, which also constrains
clustering; this favors separable identities. Mass/RT transfer is not independent
MS/MS confirmation and does not detect every coeluting background ion. No
full-corpus accuracy, confidence interval, or comparative advantage is inferred.

## Independence and what remains

The earlier audit found no provenance-text or exact/rounded peak matches against
8,206 archived files (4,115,178 records). Altered derivatives and undocumented
prior use remain possible. `excluded_from_all_tuning` has **not** been asserted;
the strict `evaluate_holdout.py` guard is unchanged. EX06 requires supported
prior-use provenance and sufficiently strong labels. EX05 still needs broader
feature/identity annotation, ambiguous-species resolution and acquisition metadata
reconciliation before its full requested scope can be closed.

## Reproduction and checks

Artifact root:
`/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-labels-20261110/`.
Compact labels, reference-ion records, policies, all six score rows, per-run
diagnostics and verification reports are versioned in `results/mtbls1311_labels/`.
Full original source workbooks remain in the artifact bundle.

- `annotate_mtbls1311.py`: Python 3.12, openpyxl 3.1.5, run with
  `uv run --no-project --with openpyxl==3.1.5 python experiments/annotate_mtbls1311.py`.
  Refuses to overwrite its frozen output directory.
- `verify_mtbls1311_labels.py`: same environment; reconstructs all labels, checks
  source hashes and every m/z/RT bound, and tests duplicate collapse, ambiguous
  parents, fragment veto, polarity and RT handling.
- `score_mtbls1311.py` / `.sbatch`: standard-library scoring, Slurm job **187381**;
  synthetic checks cover mixed clusters, unlabelled members, noise, singleton
  identities, empty pair denominators and duplicate labels.
- The independently implemented pandas scorer in `reanalyze.py` agrees on all
  six purity, completeness, pair-error and clustered-count results. Compound
  names are never subjected to peptide I/L equivalence.

Initial scoring job 187379 incorrectly named output-CSV row counts “retained”;
its results are preserved in `scores_superseded_count_columns`. Job 187381 removes
those unsupported fields. The quality values are unchanged; preprocessing counts
come from the original run logs. No clustering outputs or labels changed.

Integration checks: main manuscript (44 pages) and SI (24 pages) compile without undefined references or citations. The SI has no overfull boxes. The new methods, result table and contents were visually inspected; existing main-text/bibliography layout warnings remain. Original bibliography entries and citation numbering are unchanged. The historical 9-Nov renderer now refuses to overwrite these later audited additions.
