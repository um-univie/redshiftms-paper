# RedshiftMS paper — reproducing code

Every figure and table in *"RedshiftMS: fast, memory-efficient spectral
clustering for large-scale mass spectrometry data"* is produced by a script in
this repository. Nothing here is hand-drawn or hand-tabulated.

The manuscript source itself lives elsewhere; this repository is the analysis
code only.

Related repositories:

| Repository | What it is |
|---|---|
| [`um-univie/RedshiftMS`](https://github.com/um-univie/RedshiftMS) | The clustering CLI benchmarked in the paper |
| [`um-univie/OxideMS`](https://github.com/um-univie/OxideMS) | The Rust toolkit it is built on, plus the Python bindings |
| `ms-cluster-benchmark` | The Falcon comparison harness and the design-of-experiments screens |

## Setup

Python 3.10 or newer, and nothing else for the figures that need no external
data:

```bash
./setup.sh                 # creates .venv and installs requirements.txt
source .venv/bin/activate
make figures-selftest      # regenerates the three data-free figures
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

## Which script makes what

| Figure / table in the paper | Script | Needs external data? |
|---|---|---|
| Fig. 1 `master_csv_proteomics_final_comparison.png` | `scripts/generate_fig1_comparison.py` | yes — sweep results + raw spectra |
| Fig. 2 `performance_metrics.png`, Table `redshift_performance_gb` | `scripts/generate_performance_metrics.py` | no — ships in `data/` |
| Fig. 3 `rubisco_true_eic.png` | `scripts/generate_rubisco_eic.py` | yes — clustering output + raw spectra |
| Fig. 4 `astral_purity_completeness.png` | `scripts/generate_astral_purity_completeness.py` | yes — a compiled OxideMS example |
| Windowed-partitioning schematic | `scripts/generate_partitioning_figure.py` | no — seeded synthetic illustration |
| Table-of-contents graphic | `scripts/generate_toc_graphic.py` | no — seeded synthetic illustration |
| Proteomics epsilon table | `scripts/build_epsilon_table.py` | no — ships in `data/` |
| SI Tables S1, S2 | `scripts/build_si_tables.py` | no — ships in `data/` |
| MS-RT proxy ground truth (input to Fig. 1) | `scripts/build_ms_rt_proxy.py` | yes — raw spectra |

Figures are written to `figures/`, LaTeX table bodies to `tables/`. Both are
gitignored: this repository stores the code that makes them, not the outputs.

## Data you need to supply

The raw datasets run to hundreds of gigabytes and the intermediate clustering
outputs to several more, so none of it is versioned here. Every script that
needs external data finds it through an environment variable and fails with an
explicit message naming the variable if it is unset.

| Variable | Points at |
|---|---|
| `REDSHIFT_SPECTRA_DIR` | Parent directory holding one subdirectory per accession, e.g. `$REDSHIFT_SPECTRA_DIR/PXD021518/*.mgf` |
| `OXIDEMS_REPO` | An `oxidems_lib` checkout, used for its compiled Rust examples |
| `MSCB_RESULTS` | The `ms-cluster-benchmark` `benchmark/results` directory |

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
default parameters. Peptide ground truth came from MS-GF+ 2024.03.26; each
accession directory is expected to carry the resulting
`overall_spectrum_annotations.csv` alongside its MGFs.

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

## Cluster jobs

`slurm/` holds the SLURM batch scripts behind the benchmark numbers, kept as a
record of exactly how the reported runs were submitted. They carry absolute
paths and partition names specific to the cluster the benchmarks ran on, so
treat them as documentation rather than as portable scripts — the timing and
memory figures in the paper were all measured on one exclusively reserved node
(Intel Xeon Gold 6230, 80 cores, 512 GB RAM), and reproducing those numbers
meaningfully requires equivalent isolation.
