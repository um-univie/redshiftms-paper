# NIST clustering DOE for GNPS collaborators

**18 November: this package runs the newest RedshiftMS** (main `bcb1d12`,
OxideMS `e353b2b`) and can tune every clustering and preprocessing option,
including complete linkage, neighbour-overlap link pruning, minimum shared
peaks, medoid splitting (`--rep-min-cosine`) and the rank transform. See
[What changed](#what-changed-on-18-november). Collaborators using Claude Code
can start from [CLAUDE.md](CLAUDE.md).

**15 November: Yasin's NIST20 export needs the conversion in
[NIST20.md](NIST20.md) before this runner.** Its unsigned `CHARGE` field does not
encode polarity. Do not feed the raw export to the generic preparation command
or assign a default positive charge. The updated runner rejects that layout.

Run RedshiftMS on your local **tandem MS/MS** export, validate the cluster
assignments with your own NIST metadata, and return aggregate results. **No
InChIKeys or compound labels are required to run the clustering DOE.**

The package includes the newest RedshiftMS CLI, a tested Linux x86_64 binary
(glibc 2.38 or newer; otherwise build from source, see [BUILD.md](BUILD.md)), locked build sources, a Python runner with no third-party
dependencies, and a validation-results template. NIST data are not included or
uploaded. No NIST performance result is claimed: package validation uses synthetic
spectra. Yasin's kit now identifies NIST20 and documents the export; the full
licensed library has not been supplied or run here.

## Start with the three-setting pilot

Requires `uv` and Linux. Replace the `/path/to/...` placeholders with your own writable storage. Use a compute node, initially 8 CPUs
and 64 GiB. This is a suggested reservation, not a measured NIST requirement.

```bash
export NIST_PACKAGE=/path/to/redshiftms-nist-handoff
export NIST_WORK=/path/to/work/nist-doe-pilot-001
export NIST_BINARY="$NIST_PACKAGE/bin/redshift-ms"
export UV_CACHE_DIR=/path/to/uv-cache

uv run --no-project python "$NIST_PACKAGE/doe.py" prepare \
  --input /path/to/licensed-nist-ms2-export.msp \
  --release 'REPLACE WITH ACTUAL RELEASE/COLLECTION' \
  --design pilot --work "$NIST_WORK"

# Review manifest.json: eligible counts, exclusions and charge sources.
uv run --no-project python "$NIST_PACKAGE/doe.py" run \
  --work "$NIST_WORK" --binary "$NIST_BINARY" --threads 8
uv run --no-project python "$NIST_PACKAGE/doe.py" collect --work "$NIST_WORK"
```

`prepare` accepts MSP or MGF and creates a **new** work directory. It normalizes
scan identifiers and writes `private_record_mapping.csv`: output identifier →
1-based source record index, title/name and source ID where present. This lets
you join assignments to your own annotations even when identifiers are absent
from the export. Positive and negative ions are clustered separately. Original
records are retained; your validation should audit duplicates/consensus origins.

Required spectral information: precursor m/z (`PrecursorMZ`, `Precursor m/z`,
or `PEPMASS`), charge or a bracketed adduct (`Precursor_type`, `Adduct`, `Ion_type`),
MS level (`MS_level` or `Spectrum_type`), and peaks. Header matching ignores case
and punctuation. MSP entries start with `Name:` and must have `Num Peaks:`;
quoted peak annotations and semicolon-separated peak pairs are accepted.

If MS-level headers are missing, use `--ms2-only-export` **only after confirming
the export contains MS2 records**. Explicit MS3/MS4/EI records remain excluded.
If all records are known singly charged positive ions but charge/adduct headers
are missing, `--default-charge 1` is an explicit, recorded fallback (`-1` for
known negative ions). Do not use this fallback for mixed/unknown charge. Records
with unusable metadata are counted as exclusions. Unsupported peak syntax fails
explicitly; send the format description if the exporter needs a different parser.

## Available designs

| Design | Runs per nonempty polarity | Purpose |
|---|---:|---|
| `pilot` | 3 | Epsilon 0.3/0.5/0.7, hash size 800; verify export, joins, resources and validation |
| `epsilon-hash` | 24 | Epsilon 0.1–0.8 by 0.1 × hash size 400/800/1600; includes original preset |
| `factorial` | 257 | Complete 2⁸ preprocessing screen below, plus original preset as a separate reference |
| `features` | 72 | Linking options added since the manuscript CLI (second table below); includes original preset |
| `custom` | any | Your own grid and/or explicit cells over any parameter, from `--design-file`; original preset appended |

Print any design, with the exact command-line arguments of every cell, before
preparing data: `doe.py plan --design features` (or `--design custom
--design-file designs/transform.json`). Choose the next design in a **fresh** work directory. `design.json` and
`design.csv` show every setting before running. The full factorial crosses:

| Factor | Low | High |
|---|---:|---:|
| Epsilon | 0.2 | 0.8 |
| Fragment tolerance | 0.02 Da | 0.05 Da |
| Precursor tolerance | 10 ppm | 20 ppm |
| Intensity transform | none | square root |
| Top peaks | 50 | 150 |
| Minimum peaks | 3 | 5 |
| Minimum m/z span | 50 Da | 100 Da |
| Relative intensity threshold | 0 | 0.01 |

The `features` design crosses epsilon 0.3/0.5/0.7 (hash size 800) with:

| Factor | Levels |
|---|---|
| `linkage` | `single`, `complete` |
| Neighbour overlap | off; `--min-neighbor-overlap 0.3` (Jaccard); `--min-neighbor-overlap 1 --overlap-measure smaller` |
| `min_shared_peaks` | 0 (off), 3 |
| `rep_min_cosine` | off, 0.7 |

Overlap pruning cuts chains through spectra resembling two unrelated groups and
is meant to let a larger epsilon keep purity; check this against your purity
numbers rather than assuming it. Complete linkage and the 1.0/`smaller` overlap
are the strictest settings and lower coverage.

### Custom designs

A design file is JSON with a `grid` (full factorial over level lists), explicit
`cells`, or both; see `designs/transform.json` (intensity transforms including
rank) and `designs/every_parameter.json` (one cell listing **every** tunable
parameter, as a template). Parameter names are the CLI flags with underscores:
`epsilon`, `hash_size`, `precursor_tolerance`, `fragment_tolerance`, `transform`,
`top_n_peaks`, `min_peaks`, `min_mz_range`, `min_relative_intensity`, `min_mz`,
`max_mz`, `remove_precursor_tol`, `remove_precursor_isotopes`, `contaminant_tol`,
`min_shared_peaks`, `linkage`, `min_neighbor_overlap`, `overlap_measure`,
`rep_min_cosine`, `exact` (true/false), `approx_threshold`, `batch_threshold`.
Unknown names, out-of-range values and malformed tolerances are rejected when
the design is built. A value equal to the CLI default is dropped, so equivalent
settings are one cell. Unset preprocessing options keep the metabolomics preset.
`run` checks that the binary supports every flag before clustering anything.
Because NIST20 precursor m/z values are calculated, do not read a precursor
tolerance sweep as robustness to instrument mass error (see NIST20.md).

The factorial fixes hash size at 800. The original metabolomics preset is
epsilon 0.5/hash size 800, with its archived preprocessing unchanged. These are
**prospective screening levels**, not a claim that they are optimal for NIST or
an exact replay of the historical Astral screen. The screen has no replicate
factor: effects/interactions are descriptive, not replicate-based significance
tests. Start with the pilot before committing to 257 full-library runs.

The candidate-search/streaming thresholds stay at 30,000 spectra per partition
for ANN (tunable as `approx_threshold`) and an estimated 200,000 spectra for
streaming. The full NIST20 polarity files exceed 200,000 spectra, so they use
the streaming path; every feature above is supported there. ANN can be
stochastic; all assignments are hashed and retained. Each cell gets its own
spill directory. Timing is diagnostic, not a controlled performance comparison.

To distribute cells with a scheduler, run one `--cell cell_000` per job and
change the cell ID. A SLURM example is in `doe_array.sbatch`. Never run the same
cell concurrently. Interrupted runs can use `--resume`: completed cells and
assignment hashes are verified, incomplete cells are archived and rerun.
`collect` marks incomplete grids as partial and reports missing cells.

## Validate locally and return results

Local assignments are `WORK/runs/cell_NNN/{positive,negative}_clusters.csv`.
The original-to-normalized mapping is `WORK/private_record_mapping.csv`.
The exported `shareable/validation_template.csv` has one row per completed
cell/polarity. Make a copy named `validation_results.csv`, fill it, and describe:

- Your identity definition, including whether adducts, charges, stereoisomers,
  instrument types and collision energies are distinguished or pooled.
- Duplicate/consensus-source handling, annotation exclusions and label coverage.
- Whether these compounds/source spectra appeared in prior GNPS/MoNA/NIST
  development resources, and how any later held-out set was separated.

Please provide the integer numerators/denominators as well as the fractions:

- **Purity:** majority labelled members per cluster, summed / all labelled
  clustered members.
- **Identity completeness:** for each identity with ≥2 labelled eligible input
  spectra, take the maximum recovered member count in any multi-member cluster;
  sum / all input labels for those identities, including unclustered or filtered
  spectra. Unlabelled members must not be assigned guessed identities.
- **Pair error:** differently labelled pairs / all labelled within-cluster pairs.
- **Annotated coverage:** labelled clustered spectra / all labelled input spectra.

Count only output clusters with at least two total members. Use blank/NA when a
denominator is zero, not 100%. The runner reports raw eligible-input clustering
rate separately; it cannot infer purity/completeness from cluster sizes. Do not
substitute N10 or an RT proxy for identity validation.

Return **only `WORK/shareable/` plus a short validation-method note**. This folder
contains aggregate run counts, parameters, hashes and a blank validation template;
it has no spectra, record mapping, compound identities or assignment rows. The
clustering summary explicitly says validation has not been performed by this
runner. Keep the source spectra, mapping, assignment CSVs and detailed logs local.

All DOE inputs are development data once their results inform parameter choices.
For a later validation claim, reserve compounds/source groups **before** tuning;
do not split individual spectra at random. Freeze a selected configuration and
compare it with the original preset on that reserved set. For a concrete optional
implementation once InChIKeys are available, see
[LABELLED_PROTOCOL.md](LABELLED_PROTOCOL.md). It provides compound-disjoint
tuning/holdout evaluation with a predeclared 0.99 purity floor. Neither workflow
automatically certifies independence from earlier manuscript development.

## Build and software checks

The bundle's `bundle_manifest.json` records all file hashes and the RedshiftMS
and OxideMS commits. Sources/licenses and Cargo lockfiles are included. If the binary is
incompatible with your Linux system, compile it from the bundled sources.
[BUILD.md](BUILD.md) has the full instructions; in short, with Rust/Cargo on PATH:

```bash
export NIST_BUILD_ROOT=/path/to/redshiftms-build
bash "$NIST_PACKAGE/build.sh"
export NIST_BINARY="$NIST_BUILD_ROOT/bin/redshift-ms"
```

The build was tested with stable Rust 1.99.1 (1.85 or newer is needed) and uses
`--locked`; `RUSTC_BOOTSTRAP` is no longer needed.
Dependency downloads happen only during build; the runners do not upload data.
`validation.json` records the actual checks. Synthetic test commands are in
[LABELLED_PROTOCOL.md](LABELLED_PROTOCOL.md); the DOE-specific tests are
`test_doe.py` and use the same `NIST_TEST_ROOT` environment variable.

This package addresses compound-labelled parameter exploration (EX05/EX08/EX09)
and prepares a path toward EX06. It does not close those reviewer requests until
the collaborators' actual results and validation methods are reviewed. Library
data also do not establish the identities of the existing Astral clusters.

## What changed on 18 November

- **Binary and sources:** newest RedshiftMS main (`bcb1d12`) on OxideMS
  `e353b2b`, replacing the archived manuscript CLI (core `427eb43`). The
  15 November package remains unchanged for replicating the manuscript
  implementation; results from the two packages are not interchangeable.
- **Runner flags:** the removed `--filter-unknown true` is replaced by
  `--drop-unknown-charge`. The older runner cannot drive the new binary and the
  new runner refuses a binary that lacks a flag it needs.
- **New designs:** `features` and `custom` (any parameter), plus `doe.py plan`.
  The labelled workflow accepts a `grid` over any parameter; see
  `protocol_features.json` and LABELLED_PROTOCOL.md.
- **Provenance:** each cell's `environment.json` also records the binary's
  `--version`. Both CLIs report version 0.1.2, so identify builds by
  `binary_sha256`.
- Preset-dependent defaults are unchanged: epsilon 0.5, hash size 800, 20 ppm
  precursor and 0.05 Da fragment tolerance for the metabolomics preset.

