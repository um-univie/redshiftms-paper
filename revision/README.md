# Revision analyses

Scripts, Slurm job files and result tables for the analyses added in the first
revision of the manuscript (experiments EX01 to EX11, the complete-linkage
sweeps, the identical-settings comparison with Falcon, the NIST20 validation and
the runtime and thread measurements of RedshiftMS 0.1.6). The figures and tables
of the revised manuscript and Supporting Information are rendered from the files
in `results/`.

The job files record the paths, nodes and resources of the runs on our cluster.
To rerun them elsewhere, adapt the paths at the top of each script. Raw spectra
are not included; the accessions are listed in the Data Availability statement
of the manuscript.

## Where to find what

| Analysis | Scripts | Results |
|---|---|---|
| EX01 to EX03: CPU-matched timing, thread scaling, stage profiles with hardware counters | `run_timing.py`, `run_thread_bench.py`, `run_profile*.py`, `perf_stages*.c`, `summarize_timing.py`, `summarize_profile*.py`, `cli_stage_timing.patch`, `*.sbatch` | `results/timing_*.csv`, `results/stage_*.csv`, `results/counter_limits.json`, `results/revision_20261123/` |
| EX04: signed-hashing ablation | `ablation.rs`, `analyze_ablation.py` | `results/hashing_*.csv`, `results/hashing_checks.json` |
| EX05: MTBLS1311 reference-mapped subset | `download_mtbls1311.py`, `prepare_mtbls1311.py`, `annotate_mtbls1311.py`, `score_mtbls1311.py`, `verify_mtbls1311*.py`, `audit_mtbls1311.py`; repeat with RedshiftMS 0.1.6 and Falcon: `rerun016_mtbls1311.py` | `results/mtbls1311/`, `results/mtbls1311_labels/`, `results/mtbls1311_016/` |
| EX07: Astral compound and feature labels, largest clusters | `astral_validation/` | `results/astral_top20_*.csv`, `results/revision_20261123/astral_validation/` |
| EX08: corrected target labels, matched purity floors, score sensitivity | `curate_target_labels.py`, `rescore_target_labels.py`, `render_target_comparison.py`, `reanalyze.py` | `results/matched_purity_floors.csv`, `results/matched_quality_points.csv`, `results/score_sensitivity_bounds.csv`, `results/unrounded_error_ratios.csv`, `results/methods_metrics/` |
| EX09: factorial-design reanalysis (all main effects and two-factor interactions) | `reanalyze.py` | `results/factorial_effects.csv`, `results/factorial_levels.csv`, `results/factorial_grid_audit.csv` |
| EX10 and EX11: partition and input-count audit | `summarize_chaining.py`, `bucket_stacks.py`, `pxd000561_audit.sbatch`, `acquisition_mode_audit.py` | `results/partition_and_input_audit.csv`, `results/revision_20261123/acquisition_mode.csv` |
| Complete linkage and post-processing options | `mitigation/` | `results/revision_20261127/mitigation/` |
| Astral water/methanol split: options and epsilon selected on the water half, evaluated on the methanol half | `mitigation/` (`make_linkage_figure.py` reads this folder) | `results/astral_split/`; `SELECTION_water.md` is the selection record written before the first methanol run (27 Nov 2026, 14:27 CET; first methanol result 14:36) |
| Falcon at identical settings | `matched/` | `results/matched_20261212/` |
| Falcon similarity work, recall and IVF comparison | `pair_work.py`, `falcon_ivf_complexity.py`, `falcon_fine.py`, `run_window_bench.py` | `results/revision_20261123/`, `results/revision_20261205/` |
| Runtime, memory and thread scaling of RedshiftMS 0.1.6 | `make_scaling016.py`, `make_figures016.py`, `*016*.sbatch`, `*017*.sbatch` | `results/revision_20261205/`, `results/revision_20261210/` |
| NIST20 validation | `nist_handoff/` (runner and protocol), `nist20/make_nist_figure.py` | `results/nist20_20261214/` |
| Figures redrawn for print size | `make_partitioning_figure.py`, `make_rubisco_figure.py`, `make_si_scaling_versions.py`, `make_si_quality_versions.py`, `make_si_ex02_figure.py` | `results/` inputs named in each script |

## NIST20

The NIST20 tandem mass spectral library is commercial. The analysis was run on a
licensed copy with the runner in `nist_handoff/`. Only summary scores per run
(clustering rate, purity, completeness, pair error, run times and memory) are
included here; no spectra, structures or compound identifiers.
