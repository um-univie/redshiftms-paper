# ms-cluster-benchmark

Reproduces the falcon / redshift-ms / Incremental_Clustering comparison on
the PXD021518 dataset referenced in the OxideMS publication. Everything
needed to go from a bare machine to comparison results is in this repo:
environment setup, data download/conversion, and the benchmark drivers
themselves.

## Tools compared

| Tool | Source | Role |
|---|---|---|
| [falcon](https://github.com/XianghuWang-287/falcon/tree/public-version) | `XianghuWang-287/falcon@public-version` fork | Baseline spectral clustering (Bittremieux et al., *Rapid Commun. Mass Spectrom.* 2021) |
| [redshift-ms](https://github.com/um-univie/RedshiftMS) | `um-univie/RedshiftMS`, built on [OxideMS](https://github.com/um-univie/OxideMS) | This work's clustering tool |
| [Incremental_Clustering](https://github.com/Wang-Bioinformatics-Lab/Incremental_Clustering) | `Wang-Bioinformatics-Lab/Incremental_Clustering` @ `v1.0.0` | Scalable incremental clustering (Wang et al., *J. Proteome Res.* 2026, DOI: 10.1021/acs.jproteome.5c00998) |

falcon is pulled from the `XianghuWang-287/falcon` fork rather than upstream
`bittremieuxlab/falcon` because Incremental_Clustering's internal clustering
step shells out to this fork's CLI specifically; swapping in upstream falcon
changes its output format and breaks `incremental_clustering_sep_ver.py`.

> **Before this repo is handed to reviewers:** `um-univie/OxideMS` and
> `um-univie/RedshiftMS` must be public. `setup.sh` clones them over plain
> `https://github.com/...` with no auth, so it will fail with a 404-style
> clone error until those repos are flipped public.

## Data

[PXD021518](https://www.ebi.ac.uk/pride/archive/projects/PXD021518) (*Arabidopsis thaliana* seedlings, Q Exactive HF-X), 32 raw-acquisition
files, ~3.1M MS/MS spectra total. `mascotexport.mgf` and the
`mascotexport__F279279_` files on PRIDE are excluded — those are Mascot
identification exports, not raw injection files. Raw files are converted to
MGF with ThermoRawFileParser 1.4.5 (default parameters), matching the
publication's Experimental Section.

Expect on the order of tens of GB for the 32 `.raw` files plus their
converted `.mgf` counterparts; budget disk and download time accordingly. A
`[N]` smoke-test mode is available at every step to work with just the first
1-2 files.

## Quickstart

```bash
git clone <this-repo-url>
cd <this-repo>/benchmark

# 1. Bootstrap micromamba, rust, the ms_cluster_eval env, and build/clone
#    falcon/redshift-ms/Incremental_Clustering -- all self-contained under
#    this repo (vendor/, .micromamba/, .bin/, .cargo/, .rustup/).
./setup.sh

# 2. Download raw data and convert to MGF.
#    Pass a number to only fetch/convert the first N files for a quick check.
data/download_data.sh        # or: data/download_data.sh 2
data/convert_raw_to_mgf.sh

# 3a. Quick 2-file sanity run (~minutes)
bench/run_bench_smoke.sh

# 3b. Full 32-file comparison (plan for hours; see header comment in
#     bench/run_bench_full.sh for expected memory/time scaling)
bench/run_bench_full.sh
```

Results land under `results/<smoke|full>_<timestamp>/out/{falcon,redshift,ic}/`,
each with the tool's native output plus a `run.log` containing
`mem_monitor.py`'s wall-time and peak-RSS-across-the-whole-process-tree
summary line.

## Repository layout

```
setup.sh                    bootstrap: micromamba, rust, env, vendor/ clones+build
env/conda_env.yml           python env spec (falcon, pyopenms, pyteomics, ThermoRawFileParser, ...)
data/
  file_list.txt             the 32 canonical PXD021518 file basenames
  download_data.sh          fetch .raw from the PRIDE FTP archive
  convert_raw_to_mgf.sh     .raw -> .mgf via ThermoRawFileParser
tools/
  mem_monitor.py            wraps a command, reports wall time + peak RSS (whole process tree)
  mgf_to_mzml.py            .mgf -> .mzML with scan numbers preserved in the nativeID
                            (Incremental_Clustering parses "scan=<N>" out of the mzML
                            nativeID; pyopenms's plain MGF->mzML round-trip doesn't
                            populate that field)
  mgf_subset.py             extract the first N spectra from an MGF file
bench/
  run_bench_smoke.sh        2-file sanity run, plain bash, any machine
  run_bench_full.sh         full 32-file run, plain bash, any machine
slurm/
  run_bench_smoke.sbatch    optional SLURM wrapper around bench/run_bench_smoke.sh
  run_bench_full.sbatch     optional SLURM wrapper around bench/run_bench_full.sh
vendor/                     (created by setup.sh) OxideMS, RedshiftMS, Incremental_Clustering checkouts
results/                    (created by bench scripts) timestamped output per run
```

## Notes

- `bench/run_bench_full.sh` installs a SIGTERM/INT trap so that interrupting
  the job (Ctrl-C, `kill`, or a SLURM time-limit kill) during the
  Incremental_Clustering step rescues whatever it had written so far into
  `results/.../out/ic_partial/`, rather than losing that output along with
  the falcon/redshift-ms results that already succeeded.
- `incremental_clustering_sep_ver.py`'s internal falcon call writes
  `falcon.csv`/`falcon.mgf` relative to its CWD and refuses to overwrite
  pre-existing ones — both bench scripts already run it from a dedicated,
  per-run temp directory to avoid this.
- A "no clusters found" exit from any one tool is a valid outcome, not a
  crash; the bench scripts don't let it abort the other two tools or skip
  the results copy-back.

## License

MIT — see [LICENSE](LICENSE).
