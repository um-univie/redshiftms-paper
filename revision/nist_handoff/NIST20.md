# Yasin's NIST20 format kit — reviewed 15 November 2026

The supplied `nist20_format_kit.zip` is a format specification, reference parser,
aggregate library statistics and **19 synthetic records**, not the licensed
library. Its reported full-library counts have not been independently reproduced
here: 1,015,217 spectra, 37,881,718 peaks, 756,250 positive / 258,967 negative
spectra, and 27,267 distinct nonmissing SMILES strings. 15,848 spectra lack a
structure. The exact real-file validation remains with the collaborators.

## Required conversion

This export's `CHARGE=1` means singly charged in either polarity. `CHARGE=0`
represents multiply charged ions and a small radical-cation subset. `ADDUCT` uses
unbracketed NIST precursor types, including neutral losses, isotope precursors,
multimers and permanent cations. Use Yasin's supplied `nist_mgf.py`; it implements
the format-specific rules, including SMILES formal charge for permanent cations.
Do not replace them with a default charge or simple string-sign parsing.

The old generic DOE parser, if given the raw synthetic file with
`--ms2-only-export`, misclassified all four negative examples as positive and
dropped its multiply charged example. Without that flag it rejected the records
because MS-level metadata are absent. The updated DOE runner aborts on the raw
NIST20 layout, so it cannot silently run that incorrect interpretation.

Convert **both polarities**, then prepare/run each as its own work directory:

```bash
export NIST_KIT=/path/to/nist20_format_kit
export NIST_INPUT=/path/to/licensed/library.mgf
export NIST_PACKAGE=/path/to/redshiftms-nist-handoff
export NIST_ROOT=/path/to/work/nist20-pilot-001
export NIST_BINARY="$NIST_PACKAGE/bin/redshift-ms"
export UV_CACHE_DIR=/path/to/uv-cache
mkdir -p "$NIST_ROOT/converted"

for nist_polarity in positive negative; do
  uv run --no-project python "$NIST_KIT/nist_mgf.py" to-mgf \
    "$NIST_INPUT" "$NIST_ROOT/converted/$nist_polarity.mgf" \
    --polarity "$nist_polarity"
  uv run --no-project python "$NIST_PACKAGE/doe.py" prepare \
    --input "$NIST_ROOT/converted/$nist_polarity.mgf" \
    --release 'NIST20; Yasin format kit 2026-11-12; signed-charge conversion' \
    --ms2-only-export --design pilot --work "$NIST_ROOT/$nist_polarity"
  uv run --no-project python "$NIST_PACKAGE/doe.py" run \
    --work "$NIST_ROOT/$nist_polarity" --binary "$NIST_BINARY" --threads 8
  uv run --no-project python "$NIST_PACKAGE/doe.py" collect \
    --work "$NIST_ROOT/$nist_polarity"
done
```

The MS2 declaration follows this particular kit's tandem-MS/MS specification;
it is not inferred from arbitrary MGF input. The converter writes signed charges
while preserving peaks, precursor values and NIST spectrum identifiers. Original
`SCANS` can have gaps after selecting a polarity. Our normalized mapping joins
by **SPECTRUMID / source_id**, not by assuming a converted ordinal equals the
original scan. Check the complete real export with `nist_mgf.py summary` against
the supplied `expected_summary.json` before running the full library. For the
unfiltered real conversion, require the reported 756,250/258,967 split and no
unreadable adducts; investigate discrepancies before clustering.

Keep a private copy/hash of the original library, kit/parser, summary and
conversion commands alongside the generated work directories. The DOE manifests
hash the converted inputs; those alone do not document the original conversion.
Return each polarity's `shareable/` directory with its validation table and
method note. Keep the licensed spectra and mappings local.

## What the metadata support

- `SPECTRUMID` and `TITLE` are stable matching identifiers. **SMILES is present**
  except for the documented missing subset; InChIKeys are not fields of this
  export. This permits local structure-based validation, rather than requiring
  annotations from a new library search. Canonicalize the structures before
  grouping: the kit reports 27,267 SMILES strings but 27,263 distinct InChIKeys.
  Do not turn `SMILES=nan` into one shared chemical identity.
- Use compound structure **plus precursor type and signed charge** for primary
  identity; intact-parent SMILES alone would collapse adducts, multimers,
  isotopologues and in-source fragments. Report instrument/energy-stratified
  results as well as pooled results. A confirmed structure does not make the
  file a homogeneous acquisition set.
- `COLLISION_ENERGY=0.0` means missing, not zero-energy fragmentation. The kit
  reports 242,304 missing energies, including every ion-trap record. Energy units
  are unspecified; do not equate numerical HCD and Q-TOF values without further
  information. There is no retention time, so the MS–RT proxy is unsuitable.
- `PEPMASS` is **computed from structure and ion type**, rather than measured.
  A precursor-tolerance sweep on this library would test partition behavior,
  not robustness to acquisition mass error. For the first tuning pass use the
  epsilon/hash sweep with precursor tolerance fixed. The old 257-run factorial
  is available but should not be interpreted as an instrument-error experiment.
  The 18 November `features` design and `designs/transform.json` keep precursor
  tolerance at the preset's 20 ppm for this reason.
- HCD represents 88.7% of spectra. Pooled scores may conceal weaker Q-TOF or
  ion-trap performance. A useful sequence is a pilot on each polarity, then
  instrument-specific summaries before committing to a broader screen.
- The kit describes a columnar copy, and its synthetic MGF/columnar round trip
  passes. RedshiftMS currently receives MGF in this workflow; the existence of
  the columnar copy does not imply native Parquet ingestion by the CLI.

All data inspected during tuning become development data. Reserve compound/source
groups before tuning for any later holdout claim. The earlier optional
`run.py` labelled workflow still needs an InChIKey/metadata adapter; it is **not**
made compatible merely by converting signed charges. The primary clustering DOE
with collaborator-side validation is the supported path for this kit.

## Verification and remaining questions

All **47 supplied kit tests passed**, including the columnar round trip. On the
19 synthetic records, conversion preserves every peak pair and precursor value,
all identifiers, and the expected signed charges: 15 positive and 4 negative.
The corrected DOE pipeline is separately smoke-tested against these conversions;
see `nist20_validation.json`. These are compatibility tests, not real NIST
accuracy or runtime measurements.

The kit reports a structure/precursor mass check covering 937,045 real records;
48 other records matched no tested charge and are described as possibly having
incorrect structures. Ask for their identifiers as a local validation-exclusion
list, plus the handling of missing structures, isotope precursors, duplicate or
consensus origins, and overlap with earlier GNPS/MoNA development material. Do
not claim that all supplied library labels or dataset independence are verified.

The reference reader's `strict=True` passes the supplied examples, but it does
not enforce every textual invariant in FORMAT.md (for example, duplicate header
keys overwrite earlier values). Treat its full-file checks as collaborator-
reported evidence; retain hashes and compare the expected summary on the actual
input rather than describing strict mode as a complete format certification.
