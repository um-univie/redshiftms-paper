# MTBLS1311 preparation — 10 November 2026

**Historical preparation report, superseded in part on 10 November:** the user supplied the MetaboKit supplements. Reference mapping and conditional scoring are now complete; see [MTBLS1311_VALIDATION.md](MTBLS1311_VALIDATION.md). The access failure and “unscored” status below describe the earlier preparation stage. EX05 is now partial; EX06 remains blocked on provenance.

**Downloads, acquisition audit, conversion and two unscored clustering runs are
complete. EX05/EX06 quality validation remains open.** No compound labels,
purity, identity completeness or certified held-out result are reported.

## What this fixes

This supplies an actual repeated-acquisition standards-mixture input for the
reviewer's homogeneous-metabolomics request (EX05), replacing the earlier
download shortlist. It establishes exact usable scan counts, metadata limitations,
and a reproducible preparation policy. EX06 still needs the prior-use/overlap
assessment and verified labels before its independence declaration can be made.

## Acquisitions and conversion

All six selected IDA mzML files were downloaded from the public MetaboLights
repository, checked against their listed sizes, hashed and parsed to completion.
Total acquisition download: **781,241,120 bytes**. The first-download manifest is
versioned in `results/mtbls1311/input_manifest.json`.

| Polarity / replicate | MS1 records | MS2 records | Nonempty MS2 |
|---|---:|---:|---:|
| Positive 1 | 996 | 9,960 | 2,281 |
| Positive 2 | 1,015 | 10,150 | 2,279 |
| Positive 3 | 1,020 | 10,200 | 2,248 |
| Negative 1 | 1,393 | 13,930 | 1,152 |
| Negative 2 | 1,451 | 14,510 | 1,142 |
| Negative 3 | 1,374 | 13,740 | 1,163 |
| **Total** | **7,249** | **72,490** | **10,265** |

All 10,265 nonempty MS2 spectra have a precursor m/z. All lack charge-state and
collision-energy values. Empty MS2 records are acquisition placeholders and are
not counted as acquired nonempty spectra in the preparation-run denominator.
MS1 records are excluded from the prepared clustering inputs.

The deposited assay filename says HILIC, while the investigation describes a
3.5-minute C18 gradient. Observed nonempty MS2 retention times extend to about
900 seconds. This discrepancy must be reconciled before applying a reference RT
table or writing final acquisition methods; the exact method is not inferred here.

Native frozen-CLI ingestion (job **186467**) retained zero spectra. Its parsed
count of 17,514 equals MS1 plus nonempty MS2, and must not be reported as an MS2
count. The default unknown-charge filter is enabled; no guessed charges were
inserted to circumvent that filter.

For the separate unscored preparation runs, the actual nonempty MS2 spectra were
exported to six MGF files with unchanged numerical peaks, precursor m/z and RT.
Charges remain unknown: no `CHARGE` line is added. Original native IDs and source
indices are preserved in a scan map. The CLI is explicitly given
`--filter-unknown false`, and positive/negative files are run separately. This is
a **declared acquisition-handling departure from the default command**. The
metabolomics preset, epsilon 0.5, binary and other clustering settings are unchanged.

## Unscored execution

| Polarity | Nonempty input MS2 | Retained after preprocessing | Clustered spectra | Clusters |
|---|---:|---:|---:|---:|
| Positive | 6,808 | 6,692 | 6,007 | 1,357 |
| Negative | 3,457 | 2,893 | 2,478 | 519 |

These counts describe processing only. They do not establish chemical purity,
identity recovery, comparative quality, or the suitability of a preset. No
parameters were selected from these outputs. The complete command plan was
written before either run; job **186486** completed both runs successfully.

The binary SHA-256 is
`615631dfe542b1fc61f160d84e586c448c642ee6268289c49c02638b57fb6cdc`.
The frozen plan keeps `excluded_from_all_tuning=false`; it is not a runnable
manifest for the fail-closed scored evaluator. Any future scored protocol must
explicitly support and disclose the unknown-charge policy before execution.

Verification passed: all 10,265 exported scan identifiers are unique and map to
the corresponding original nonempty MS2 record; precursor/RT/peak counts match;
9,788 spectra with at least three positive peaks have identical exact numerical
fingerprints before/after export. The remaining 477 sparse spectra pass metadata
and peak-count checks but are excluded from the fingerprint comparison. Every
clustered identifier maps to the correct source/polarity and retains charge zero.

The initial scan map incorrectly included `.mgf` in predicted CLI identifiers.
The observed CLI uses the filename stem. The map and preparation script were
corrected, and all output joins then verified. Original mapping, executed script
and correction hashes are retained; spectra, frozen plan and clustering outputs
were not changed or rerun.

## Identity reference recovery

The original [MetaboKit paper](https://doi.org/10.1039/D0MO00030B) describes
individual-standard verification and refers to supplementary Tables S1/S2.
Public publisher requests returned HTTP 403; those tables have not been recovered.
The current MetaboLights deposition and its two metadata revisions expose assay,
sample and investigation metadata, not a verified scan-to-standard label table.

Author repositories were inspected. The later
[MetaboAnalystR 4.0 source-data workbook and supplement](https://doi.org/10.1038/s41467-024-48009-6)
were recovered from the publisher and Europe PMC. Their inspected material
contains benchmark summaries, other feature tables and plots, but did not supply
the missing MTBLS1311 individual-standard RT/ion table. An HTML access page saved
by a direct PMC attachment request was not treated as an XLSX file.
The Spectraverse author repository and final metadata header were also inspected:
the latter has identity/adduct fields but no retention-time field. It is not a
replacement for the acquisition-specific standard reference table.

Required next: verify the mixture membership and individual-standard precursor,
adduct/charge and RT references; reconcile chromatography metadata; define
ambiguous/ISF handling and acquisition-condition groups before assigning scan
labels. A library prediction or membership in the nominal 91-compound mixture
alone is insufficient ground truth.

## Overlap audit

The acquisition and historical-library audit is run by `audit_mtbls1311.py` (job
**186457**). It checks archived prepared MoNA, GNPS, Enamine and MS3 inputs for
acquisition-name/accession evidence and two content fingerprints: exact positive
peaks, and positive peaks rounded to 0.0001 Da with base-peak-normalized
intensities rounded to 0.00001. At least three positive peaks are required.

The audit completed successfully. **No provenance-text, exact-fingerprint or
rounded/normalized-fingerprint matches were found.**

| Historical input | Files | Records checked | Records with at least three positive peaks fingerprinted |
|---|---:|---:|---:|
| MoNA | 6 | 102,577 | 96,958 |
| GNPS | 105 | 2,091,382 | 2,003,794 |
| Enamine | 1,292 | 600,566 | 559,577 |
| MS3 | 6,803 | 1,320,653 | 1,263,994 |
| **Total** | **8,206** | **4,115,178** | **3,924,323** |

Final counts are recorded in `results/mtbls1311/overlap_summary.json`; the empty
match-candidate file and the complete historical file-hash manifest are pinned
by `artifact_checksums.json` and retained in the artifact directory.
Absence of these matches cannot exclude filtered, merged, differently centroided
or otherwise altered derivatives. It is not sufficient by itself to certify
exclusion from all tuning. The earlier scoped text audit also found no references
to this accession in the checked development records.

## Artifacts and reproduction

Artifact root: `/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109/`.
The directory retains the start date; preparation and compute runs completed on
10 November. Full scan maps, assignments, metadata and reference snapshots remain
there; compact manifests, logs and summaries are versioned in `results/mtbls1311/`.
Exact manuscript/SI changes and reviewer mapping are in `mtbls1311_edits.json`.
All three Slurm jobs completed with exit code zero. Main manuscript (43 pages)
and SI (22 pages) compile without undefined references; the new SI paragraph
was visually inspected. Existing main-text/bibliography layout warnings remain.

Use `uv run --no-project python experiments/download_mtbls1311.py` to retrieve and
verify the pinned input bytes. Slurm entry points are `audit_mtbls1311.sbatch`,
`mtbls1311_ingestion.sbatch` and `prepare_mtbls1311.sbatch`. Audit/preparation scripts
refuse to overwrite existing output directories. The preparation environment is
the existing locked revision Python environment. Run `verify_mtbls1311.py` with
that environment to check the converted spectra and output mapping.
