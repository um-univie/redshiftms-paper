# RedshiftMS × NIST: GNPS collaborator run package

**Status: optional labelled workflow; no NIST experiment has been run.** The
validation report uses synthetic spectra only. Yasin's NIST20 format kit is now
reviewed in `NIST20.md`; this optional workflow still needs an adapter for its
SMILES and nonstandard precursor types. The supported path for that kit is the
clustering DOE with local validation. This package targets small-molecule
**tandem MS2** records. EI, MS3/MS4, and records without a defensible precursor
ion are excluded, not relabelled as MS2. NIST's tandem collection contains
multiple ion types and fragmentation conditions; see the
[NIST collection description](https://www.nist.gov/programs-projects/tandem-mass-spectral-library).

## What this experiment fixes

It tests metabolomics parameter selection against library compound identities,
addressing the absence of compound-labelled tuning behind the historical
Astral MS–RT proxy. It adds a new development/holdout experiment relevant to
EX05/EX06/EX08/EX09; it does not retroactively make the historical datasets held
out. Library spectra do not validate chromatography, complex biological samples,
or the identities of the existing Astral clusters.

**Please return only `WORK/shareable/` after a successful evaluation.** It
contains aggregate counts, metrics, the protocol and provenance hashes. Raw
NIST exports, normalized MGF, compound identifiers, assignments and logs stay
on your machine. Review the free-text prior-use statement before sharing it.
No upload, email, or network submission is performed by the runner.

## Inputs and first audit

Use a UTF-8 MSP or MGF export. An MSP entry starts with `Name:` and has a
`Num Peaks:` count. Peaks are one `m/z intensity` pair per line or semicolon
separated; quoted annotations are accepted. Unsupported syntax, malformed peak
counts and conflicting labels on identical spectra fail explicitly.

Required metadata (case/punctuation insensitive):

| Meaning | Accepted field names | Rule |
|---|---|---|
| Compound | `InChIKey` | Full standard InChIKey, not compound name |
| Ion | `Precursor_type`, `Adduct`, `Ion_type` | Bracketed ion such as `[M+H]+`, `[M-H]-`, `[M+2H]2+` |
| Precursor | `PrecursorMZ`, `Precursor m/z`, `PEPMASS` | Positive finite m/z; no MSn precursor list |
| MS level | `Spectrum_type`, `MS_level` | Explicit `MS2`, `MS/MS` or `2` |
| Charge, if present | `Charge`, `Precursor_charge` | Must agree with the adduct |
| Instrument, optional | `Instrument_type`, `Instrument` | Preserved locally, missingness counted |
| Collision energy, optional | `Collision_energy`, `CE` | Preserved verbatim; units are not guessed |

If the exporter embeds these fields in an unstructured `Comments` line or drops
them, provide a CSV sidecar with `record_index` (1-based ordinal in the export)
and any of `inchikey,adduct,precursor_mz,ms_level,charge,instrument,collision_energy`.
Sidecar fields override corresponding headers. Do not infer missing identities,
charge or MS level from names. Record the sidecar's origin in the prior-use
statement. The input and sidecar hashes are retained privately.

Preparation removes records with missing/unsupported required metadata,
non-MS2 records, and exact numeric duplicates. It records each exclusion reason.
Inspect `manifest.json` before starting expensive runs: source/eligible counts,
excluded fraction, number of compounds per split, and instrument/CE coverage.
Absence of a valid manifest means preparation failed and cannot be tuned.

## Frozen protocol

1. Split approximately 80/20 by a seeded hash of the **connectivity block**
   (first 14 InChIKey characters). All stereoisomers, adducts, polarities,
   energies and instruments of that connectivity group stay together. This
   is a compound-disjoint split, not a scaffold-disjoint challenge.
2. Remove exact precursor/charge/positive-peak-list duplicates before splitting.
   Intensities are not rounded or rescaled. Near duplicates, differently scaled
   exports, shared source scans and consensus origins require a separate audit.
3. Cluster positive/negative ions separately. Primary identity is the **full
   InChIKey + normalized adduct + signed charge**. Stereoisomer errors therefore
   count as errors even when MS2 cannot resolve them. Instrument and collision
   energy are pooled, not silently treated as equivalent acquisition conditions.
4. On development compounds, run 24 settings: epsilon 0.1–0.8 in steps of 0.1,
   hash size 400/800/1600. The original metabolomics preset (0.5, 800) is included.
   All other preprocessing and candidate-search settings remain at the
   metabolomics preset. `protocol_features.json` instead tunes a `grid` over any
   RedshiftMS parameter (60 settings: epsilon 0.3/0.5/0.7 × linkage × neighbour
   overlap × minimum shared peaks); choose the protocol **before** preparing, as
   it is frozen into the work directory. Parameter names are as in README.md. ANN may activate above 30,000 spectra in a partition. This is
   not the collision-free ablation and not a claim that ANN is deterministic.
5. Maximize identity completeness at **pooled purity ≥0.99**; then minimize pair
   error, maximize coverage, prefer the baseline, and finally use grid order.
   The purity floor is a point-estimate constraint, not a confidence bound.
   If no setting qualifies, record failure; do not lower the floor after seeing
   the holdout. The old `C/(1−P)` ratio is not a selection criterion.
6. Evaluate only that selection and the original preset on the held-out
   compounds. If they coincide, run once. Never search the held-out grid.
   A later protocol change after inspecting this holdout requires a new external
   validation set; a new random split does not restore independence.

The metrics are spectrum-weighted purity, identity completeness, clustered
fraction, annotated coverage and within-cluster pair error. Completeness uses
all eligible input spectra for identities with at least two spectra, including
those subsequently dropped by preprocessing or left unclustered. Single-member
output clusters do not count as clustered. All eligible records are labelled,
so annotated coverage equals clustering rate here. Denominators and results
are exported separately for each polarity and pooled; the selection floor is
pooled and does not guarantee the same quality in each polarity.

Independence from earlier manuscript work is **unverified** by default. Supply
`--exclude-groups prior_used_inchikeys.txt` to exclude previously used connectivity
groups (one full InChIKey or 14-character block per line), and describe which
GNPS/MoNA/NIST-derived sources were checked. Automated splitting alone cannot
certify an undocumented history. Even with an exclusion list, the exported
report retains the qualification until that provenance audit is reviewed.

## Run on Linux

Requires `uv` and a compatible Linux executable. `bin/redshift-ms` in the release
bundle is built from the included newest RedshiftMS/OxideMS sources, with the source and binary
hashes in `bundle_manifest.json`. Rebuild with Rust/Cargo when the provided
Linux x86_64 binary is incompatible. Rust 1.99.1 was used for this handoff;
`build.sh` uses stable Rust and the locked dependency graph. The initial build downloads dependencies; the
Python runner has no third-party packages and does not access the network.

Replace the `/path/to/...` placeholders below with your own writable storage. Keep temporary/spill files on real disk,
reserve space for normalized spectra plus up to 48 development assignment CSVs,
and schedule the work on a compute node. Start with 8 CPUs and 64 GiB and inspect
your preparation counts; this is a resource request, not a measured requirement
for the unknown export. The runner limits Rayon threads, not OS CPU affinity.

```bash
export NIST_PACKAGE=/path/to/redshiftms-nist-handoff
export NIST_WORK=/path/to/work/nist-labelled-run-001
export UV_CACHE_DIR=/path/to/uv-cache

# Optional rebuild; cargo/rustc must be on PATH.
export NIST_BUILD_ROOT=/path/to/redshiftms-build
bash "$NIST_PACKAGE/build.sh"
export NIST_BINARY="$NIST_BUILD_ROOT/bin/redshift-ms"
# Or use the bundle's tested Linux executable:
# export NIST_BINARY="$NIST_PACKAGE/bin/redshift-ms"

# This creates a NEW work directory and freezes the protocol and inputs.
uv run --no-project python "$NIST_PACKAGE/run.py" prepare \
  --input /path/to/licensed-nist-export.msp \
  --release 'REPLACE WITH ACTUAL NIST RELEASE AND COLLECTION' \
  --prior-use-statement 'REPLACE WITH OVERLAP AUDIT, OR EXPLICITLY UNKNOWN' \
  --work "$NIST_WORK"
# Optional arguments on prepare: --metadata export_metadata.csv
#                              --exclude-groups prior_used_inchikeys.txt

uv run --no-project python "$NIST_PACKAGE/run.py" tune \
  --work "$NIST_WORK" --binary "$NIST_BINARY" --threads 8
uv run --no-project python "$NIST_PACKAGE/run.py" evaluate \
  --work "$NIST_WORK" --binary "$NIST_BINARY" --threads 8
```

Preparation, tuning and evaluation refuse to overwrite an existing stage by
default. After an interruption, repeat the identical tuning/evaluation command
with `--resume`. It verifies completed cells and their assignment hashes, archives
incomplete cell directories, and reruns only those cells. It does not expand the
grid or retune on holdout data. Freeze the package itself: changing `run.py`, the
prepared data, the protocol, binary or thread count invalidates the recorded run.
The input/protocol/runner/binary/assignment hashes, exact CLI commands and local
logs support reproducibility. Timing is diagnostic, not a controlled benchmark.

## Software checks

```bash
export NIST_TEST_ROOT=/path/to/work/nist-synthetic-test-001
uv run --no-project python "$NIST_PACKAGE/test_runner.py"
uv run --no-project python "$NIST_PACKAGE/run.py" tune \
  --work "$NIST_TEST_ROOT/prepared" --binary "$NIST_BINARY" --threads 2
uv run --no-project python "$NIST_PACKAGE/run.py" evaluate \
  --work "$NIST_TEST_ROOT/prepared" --binary "$NIST_BINARY" --threads 2
```

These use 400 generated spectra and a two-cell grid, labelled
`SYNTHETIC-NOT-NIST`. They verify the end-to-end pipeline and both polarities;
they provide no evidence about NIST performance. `validation.json` records the
actual handoff checks. Source licenses are retained alongside the bundled code.
