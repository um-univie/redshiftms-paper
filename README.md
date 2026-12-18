# RedshiftMS paper — reproducing code

Every figure and table in *"RedshiftMS: fast, memory-efficient spectral
clustering for large-scale mass spectrometry data"* is produced by a script in
this repository. Nothing here is hand-drawn or hand-tabulated.

The manuscript source itself lives elsewhere; this repository is the analysis
code only.

It is organised in three layers, from raw data to finished figure:

| Directory | Stage |
|---|---|
| `benchmark/` | Runs Falcon, `redshift-ms`, and Incremental_Clustering head to head, and produces the epsilon-sweep results Figure 1 is scored from |
| `doe/` | The design-of-experiments screens behind the proteomics and metabolomics presets, plus the cross-domain study |
| `scripts/` | Turns the outputs of the two stages above, or the summary CSVs in `data/`, into the figures and LaTeX tables in the paper |

The analyses added in the revision (experiments EX01 to EX11, the identical-settings
comparison with Falcon, the NIST20 summary scores and the RedshiftMS 0.1.6 runtime
measurements) are in [`revision/`](revision/README.md).

`benchmark/` and `doe/` each carry their own README with full setup and
reproduction instructions; start there for anything requiring a re-run rather
than just re-plotting what is already in `data/`.

Related repositories:

| Repository | What it is |
|---|---|
| [`um-univie/RedshiftMS`](https://github.com/um-univie/RedshiftMS) | The clustering CLI benchmarked in the paper |
| [`um-univie/OxideMS`](https://github.com/um-univie/OxideMS) | The Rust toolkit it is built on, including the `examples/` used by some figures |
| [`um-univie/oxidems_py`](https://github.com/um-univie/oxidems_py) | Python bindings for OxideMS |

## Setup

### With Docker

The `Dockerfile` builds the whole environment from a bare Ubuntu image: the
RedshiftMS CLI, the Python bindings, and this repository's scripts. It
regenerates the data-free figures as part of the build, so a successful build
is itself the check that the environment is complete.

```bash
docker build -t redshiftms-paper .
docker run --rm -it redshiftms-paper
```

Datasets are not baked into the image. Mount them and point
`REDSHIFT_SPECTRA_DIR` at the mount:

```bash
docker run --rm -it -v /path/to/datasets:/data \
    -e REDSHIFT_SPECTRA_DIR=/data redshiftms-paper
```

### Without Docker

Python 3.10 or newer, and nothing else for the figures that need no external
data:

```bash
./setup.sh                 # creates .venv and installs requirements.txt
source .venv/bin/activate
make figures-selftest      # regenerates the four data-free figures
```

`setup.sh` is idempotent — rerunning it reuses the existing virtual
environment. If you prefer to manage the environment yourself:

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

One optional external tool: the ACS submission wants the table-of-contents
graphic as a 300 dpi TIF, which `generate_toc_graphic.py` produces by calling
ImageMagick's `magick`. Without it on `PATH` the script still writes the PNG
and PDF and says it skipped the TIF.

Anything under `benchmark/` or `doe/` compiles `redshift-ms` from source, which
needs a Rust toolchain and, on Linux, `pkg-config` plus the fontconfig
development headers (`sudo apt install pkg-config libfontconfig-dev`, or
`sudo dnf install pkgconf-pkg-config fontconfig-devel`). The figure scripts
above need none of that.

## Which script makes what

Each row gives the plotting step and, where the plot consumes something other
than a summary CSV shipped in `data/`, the step that produced that input.

| Figure / table in the paper | Plotted by | Its input comes from |
|---|---|---|
| Fig. 1 `master_csv_proteomics_final_comparison.png` | `scripts/generate_fig1_comparison.py` | `benchmark/run_falcon_eps_sweep_ds4.sh` (Falcon + `redshift-ms` sweep), `scripts/build_ms_rt_proxy.py` (MS-RT ground truth), `scripts/extract_mzid_annotations.py` (MS-DB ground truth) |
| Fig. 2 `performance_metrics.png`, Table `redshift_performance_gb` | `scripts/generate_performance_metrics.py` | `slurm/run_pxd000561_scaling_ds4_v2.sh`; summary ships in `data/` |
| Fig. 3 `rubisco_true_eic.png` | `scripts/generate_rubisco_eic.py` | one `redshift-ms` run (see below) plus `scripts/extract_mzid_annotations.py` |
| Fig. 4 `astral_purity_completeness.png` | `scripts/generate_astral_purity_completeness.py` | the compiled `astral_figures` example from the OxideMS repository |
| Windowed-partitioning schematic | `scripts/generate_partitioning_figure.py` | nothing — seeded synthetic illustration |
| Table-of-contents graphic | `scripts/generate_toc_graphic.py` | nothing — seeded synthetic illustration |
| Table `tab:proteomics_preset` (epsilon sweep) | `scripts/build_epsilon_table.py` | `slurm/02_epsilon_sweep_ds4.sbatch` + `scripts/generate_epsilon_grid.py`; metrics ship in `data/eps_fill/` |
| Table `tab:metab_preset` (preset tuning) | — | `doe/` (`factors/metabolomics_screen.json`, `prepare_metabolomics_library.py`) and OxideMS's `astral_doe_screen` example |
| SI Tables S1, S2 | `scripts/build_si_tables.py` | `slurm/06_si_sensitivity_ds4.sbatch`; summary ships in `data/` |
| SI Table S3 (Astral full-scale run) | — | `slurm/09_astral_si_ds4.sbatch`; summary ships in `data/` |
| SI Fig. S1 `si/pxd023047_purity_completeness_eps.pdf` | `scripts/generate_si_purity_figure.py` | `doe/run_pxd023047_si_purity.sh`; metrics ship in `data/si_purity/` |
| SI Table S4 (PXD023047 MS-DB purity/completeness) | `scripts/build_si_purity_table.py` | `doe/run_pxd023047_si_purity.sh`; metrics ship in `data/si_purity/` |
| Speedup figures quoted in the text | `scripts/summarize_timing.py` | `slurm/04_timing_repeats_ds4.sbatch`; summary ships in `data/` |

Figures are written to `figures/`, LaTeX table bodies to `tables/`. Both are
gitignored: this repository stores the code that makes them, not the outputs.

### Purity and completeness

`doe/evaluate_clustering.py` computes both, weighted differently, and they are
not interchangeable:

- **Weighted purity** is per cluster, weighted by the cluster's annotated
  spectrum count: the fraction of a cluster's annotated spectra carrying its
  dominant ground-truth identity.
- **Weighted completeness** is per ground-truth identity, weighted by that
  identity's total annotated spectrum count: the fraction of *all* of a
  peptide's (or InChIKey's) annotated spectra that ended up together in the
  single largest cluster containing it. The denominator is the identity's full
  count in the ground truth, not just the part that was clustered, so spectra
  left as noise count against it. Without that correction a run that clusters
  almost nothing, but places the few easy near-duplicates together, would score
  a near-perfect completeness while having fragmented that identity into one
  small cluster plus noise.

A consequence worth remembering when reading the tables: completeness can never
exceed `n_annotated_matched / n_annotated_total`, the fraction of the annotated
corpus that entered any cluster. Both `scripts/build_epsilon_table.py` and
`scripts/build_si_purity_table.py` refuse to typeset rows that violate this,
since such a row carries the older uncorrected metric.

Everything whose input "ships in `data/`" can be re-plotted immediately on a
fresh clone with no datasets present — that is what `make figures-selftest`
exercises. Everything else needs the raw data staged first.

## Data you need to supply

The raw datasets run to hundreds of gigabytes and the intermediate clustering
outputs to several more, so none of it is versioned here. Every script that
needs external data finds it through an environment variable and fails with an
explicit message naming the variable if it is unset.

| Variable | Points at |
|---|---|
| `REDSHIFT_SPECTRA_DIR` | Parent directory holding one subdirectory per accession, e.g. `$REDSHIFT_SPECTRA_DIR/PXD021518/*.mgf` |
| `OXIDEMS_REPO` | An `oxidems_lib` checkout, used for its compiled Rust examples |
| `MSCB_RESULTS` | This repository's `benchmark/results` directory, once `benchmark/` has been run |

Every dataset is public and was published before this work:

| Accession | Repository | Contents |
|---|---|---|
| PXD023047 | PRIDE | *Arabidopsis thaliana*, lipid droplets |
| PXD021518 | PRIDE | *Arabidopsis thaliana*, seedlings |
| PXD000561 | PRIDE | *Homo sapiens*, multi-tissue draft map |
| PXD000865, PXD004452 | PRIDE | Proteomics preset tuning |
| MSV000093526 | MassIVE | NIST fecal reference material, Thermo Astral |
| ALL_GNPS | [GNPS](https://gnps-external.ucsd.edu/gnpslibrary) | Community spectral library |

Raw Thermo files were converted to MGF with ThermoRawFileParser 1.4.5 at
default parameters (`benchmark/data/convert_raw_to_mgf.sh` wraps this).

Peptide ground truth came from searching those MGFs with MS-GF+ 2024.03.26
against the matching reference proteome. `scripts/extract_mzid_annotations.py`
turns the resulting `.mzid` files into the `overall_spectrum_annotations.csv`
that Figure 1's MS-DB panel and Figure 3 both read, filtered to 1% FDR:

```bash
python scripts/extract_mzid_annotations.py \
    --basenames basenames.txt \
    --mzid-search-root /path/to/msgf_output \
    --output "$REDSHIFT_SPECTRA_DIR/PXD021518/overall_spectrum_annotations.csv"
```

Each accession directory is expected to carry that CSV alongside its MGFs.

## Reproducing a figure that needs data

Figure 3 (the RuBisCO pseudo-EIC) is the shortest complete example. Cluster
PXD021518 with the proteomics preset, then plot the largest resulting cluster:

```bash
export REDSHIFT_SPECTRA_DIR=/path/to/your/datasets

redshift-ms -p proteomics "$REDSHIFT_SPECTRA_DIR/PXD021518" -o clusters.csv
python scripts/generate_rubisco_eic.py clusters.csv
```

The script reports the cluster it picked, how many members MS-GF+ confirms as
DLAVEGNEIIR, and the largest retention-time-cohesive component within them —
the three numbers quoted in the paper's case-study section.

## Re-running the benchmarks and the DOE screens

`benchmark/setup.sh` bootstraps its own toolchain, conda environment, Falcon
installation, and `redshift-ms` build; `benchmark/data/download_data.sh` stages
the public datasets. `doe/` takes a path to an already-built `redshift-ms`
binary and a factor definition from `doe/factors/`. Both are written to run on
an ordinary machine and are the entry points to use for an independent re-run —
see their own READMEs.

`slurm/` is different in kind: those batch scripts are the record of exactly how
the reported runs were submitted on our cluster, absolute paths and partition
names included. Treat them as documentation of what was run, not as portable
scripts. The timing and memory figures in the paper were all measured on one
exclusively reserved node (Intel Xeon Gold 6230, 80 cores, 512 GB RAM), so
reproducing those particular numbers meaningfully requires equivalent isolation;
clustering quality metrics (purity, completeness, N10) are deterministic
functions of the input and parameters and carry no such requirement.
