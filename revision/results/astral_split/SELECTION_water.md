# Astral selection, fixed on water half (runs 001-024) before any methanol run (2026-11-27)
Rule (pre-fixed): maximise ion_completeness subject to compound_purity >= 0.99; tie-break feature_within_run_purity.
- RedshiftMS primary (rule winner): overlap0.5 @ eps 0.10  (purity 0.9917, ion compl 0.6807, feature purity 0.7906)
- RedshiftMS secondary (reported, not selected by rule): complete @ eps 0.30 (0.9922, 0.6628, 0.8614) and complete @ eps 0.10 (0.9985, 0.4759, 0.8937; dominates Falcon matched on all three)
- Falcon (rule winner): matched @ eps 0.10 (0.9909, 0.4195, 0.8637)
Methanol is evaluated once for exactly these points.
