"""
Prepares a metabolomics spectral library (MGF or MSP) for the DOE pipeline:
normalizes it into one or more .mgf files with clean, unique, sequential scan
numbers, and emits a ground-truth CSV mapping each spectrum's *predicted*
redshift-ms output identifier to its identity (InChIKey, usually).

Two grouping strategies, since different libraries have different structure:

  --grouping feature-id: for libraries that concatenate many original LC-MS/MS
    injections into one file (their spectra carry a FEATURE_ID/
    FEATURELIST_FEATURE_ID field referencing a source .mzML). Splits into one
    .mgf per original injection. Needed because redshift-ms's output
    identifier is "mzspec:USI000000:{input_filename}:scan:{scan_number}" --
    built from the INPUT FILE's name plus the spectrum's SCANS value. A flat,
    single-file library gives every spectrum in it the same input filename,
    so two spectra from *different* original injections whose SCANS values
    happen to coincide (common -- each injection's own instrument scan
    numbering restarts from 1) would collide onto the same output identifier.

  --grouping flat: for libraries that are just a flat collection of
    individually-submitted reference spectra with no injection/LC-run
    structure at all (e.g. MoNA, GNPS's own community library) -- there's
    nothing meaningful to split by, so this just reassigns a clean sequential
    scan number across one (or a few, for parser memory headroom) output
    file(s) instead.

Either way, every spectrum's SCANS field is rewritten to a clean sequential
integer rather than relying on redshift-ms's internal non-numeric-SCANS
fallback (record id / enumeration order) -- that fallback is a legitimate
robustness improvement in the tool itself, but predicting its exact value
from Python to build ground truth would be fragile (it depends on which
internal ingestion path runs and in what order). Writing a clean sequential
SCANS ourselves makes the resulting identifier fully deterministic.

If the identity field is missing but a SMILES field is present, InChIKey is
computed from the SMILES with RDKit (structural computation, not a search) --
use --smiles-fallback to enable.

Usage:
  python3 prepare_metabolomics_library.py --input ALL_GNPS.mgf --format mgf \
    --grouping flat --out-dir out/ --identity-field INCHIAUX \
    --identity-name InChIKey --smiles-fallback

  python3 prepare_metabolomics_library.py --input MoNA-export.msp --format msp \
    --grouping flat --out-dir out/ --identity-name InChIKey
"""
import argparse
import csv
import os
import re
from collections import defaultdict

FEATURE_FIELD_CANDIDATES = ("FEATURE_ID", "FEATURELIST_FEATURE_ID")
MZML_RE = re.compile(r"([^/\\]+?)\.mzML", re.IGNORECASE)


# --- MGF parsing ---

def iter_mgf_records(path):
    with open(path, "r", errors="replace") as f:
        buf = []
        in_record = False
        for line in f:
            if line.startswith("BEGIN IONS"):
                in_record = True
                buf = [line]
            elif line.startswith("END IONS"):
                buf.append(line)
                yield "".join(buf)
                in_record = False
            elif in_record:
                buf.append(line)


def _clean(value):
    # "N/A" (any case) and blank are how these libraries spell "missing" --
    # must be treated as no value, not as a literal identity/SMILES string.
    if value is None:
        return None
    stripped = value.strip()
    if stripped == "" or stripped.upper() == "N/A":
        return None
    return stripped


def get_mgf_field(record_text, field_name):
    prefix = field_name + "="
    for line in record_text.splitlines():
        if line.startswith(prefix):
            return _clean(line[len(prefix):])
    return None


def rewrite_mgf_scans(record_text, new_scan_number):
    lines = record_text.splitlines(keepends=True)
    out = []
    replaced = False
    for line in lines:
        if line.startswith("SCANS="):
            out.append(f"SCANS={new_scan_number}\n")
            replaced = True
        else:
            out.append(line)
    if not replaced:
        out.insert(1, f"SCANS={new_scan_number}\n")
    return "".join(out)


def source_injection(record_text):
    for field in FEATURE_FIELD_CANDIDATES:
        val = get_mgf_field(record_text, field)
        if val:
            m = MZML_RE.search(val)
            if m:
                return m.group(1)
    return None


# --- MSP (NIST-style) parsing ---

def iter_msp_records(path):
    with open(path, "r", errors="replace") as f:
        buf = []
        for line in f:
            if line.strip() == "" and buf:
                yield buf
                buf = []
            elif line.strip() != "":
                buf.append(line.rstrip("\n"))
        if buf:
            yield buf


def parse_msp_record(lines):
    header = {}
    peaks = []
    in_peaks = False
    n_peaks = 0
    for line in lines:
        if line.lower().startswith("num peaks:"):
            n_peaks = int(line.split(":", 1)[1].strip())
            in_peaks = True
            continue
        if in_peaks:
            parts = line.split()
            if len(parts) >= 2:
                peaks.append((parts[0], parts[1]))
        else:
            if ":" in line:
                k, v = line.split(":", 1)
                header[k.strip()] = v.strip()
    return header, peaks, n_peaks


def msp_to_mgf_block(header, peaks, scan_number):
    precursor_mz = header.get("PrecursorMZ", header.get("PRECURSORMZ", "0"))
    charge = "1"
    lines = ["BEGIN IONS\n", f"SCANS={scan_number}\n", f"PEPMASS={precursor_mz}\n", f"CHARGE={charge}\n"]
    inchikey = _clean(header.get("InChIKey"))
    if inchikey:
        lines.append(f"INCHIAUX={inchikey}\n")
    smiles = None
    for k in ("SMILES", "Comments"):
        if k in header and "SMILES=" in header.get(k, ""):
            m = re.search(r"SMILES=([^\s\"]+)", header[k])
            if m:
                smiles = m.group(1)
                break
        elif k == "SMILES" and k in header:
            smiles = header[k]
    if smiles:
        lines.append(f"SMILES={smiles}\n")
    for mz, inten in peaks:
        lines.append(f"{mz} {inten}\n")
    lines.append("END IONS\n")
    return "".join(lines)


# --- SMILES -> InChIKey fallback ---

_rdkit_converter = None


def smiles_to_inchikey(smiles):
    global _rdkit_converter
    if _rdkit_converter is None:
        from rdkit import Chem
        from rdkit.Chem import inchi as rdkit_inchi

        def convert(smi):
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                return None
            try:
                return rdkit_inchi.MolToInchiKey(mol)
            except Exception:
                return None
        _rdkit_converter = convert
    return _rdkit_converter(smiles)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--format", choices=["mgf", "msp"], default="mgf")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--grouping", choices=["feature-id", "flat"], default="feature-id")
    ap.add_argument("--flat-chunk-size", type=int, default=100_000,
                     help="for --grouping flat, split output into chunks of this many spectra (parser memory headroom)")
    ap.add_argument("--identity-field", default="INCHIAUX",
                     help="MGF metadata field to use as the ground-truth identity key (msp always uses InChIKey)")
    ap.add_argument("--identity-name", default="InChIKey",
                     help="column name for the identity key in the output ground-truth CSV")
    ap.add_argument("--smiles-fallback", action="store_true",
                     help="if the identity field is missing, compute it from a SMILES field via RDKit")
    ap.add_argument("--drop-unresolved", action="store_true",
                     help="(feature-id grouping only) drop spectra whose injection can't be determined instead of bucketing them into 'unknown'")
    args = ap.parse_args()

    mgf_dir = os.path.join(args.out_dir, "mgf")
    os.makedirs(mgf_dir, exist_ok=True)

    if args.format == "mgf":
        raw_records = ((r, get_mgf_field(r, args.identity_field), get_mgf_field(r, "SMILES"), r)
                        for r in iter_mgf_records(args.input))
    else:
        def _msp_iter():
            for lines in iter_msp_records(args.input):
                header, peaks, n_peaks = parse_msp_record(lines)
                identity = _clean(header.get("InChIKey"))
                smiles = None
                for k in ("SMILES",):
                    if k in header:
                        smiles = header[k]
                if smiles is None and "Comments" in header:
                    m = re.search(r"SMILES=([^\s\"]+)", header["Comments"])
                    if m:
                        smiles = m.group(1)
                yield (header, identity, _clean(smiles), peaks)
        raw_records = _msp_iter()

    n_total = 0
    n_unresolved = 0
    n_no_identity = 0
    n_smiles_recovered = 0

    ground_truth_path = os.path.join(args.out_dir, "ground_truth.csv")
    input_list_path = os.path.join(args.out_dir, "input_list.txt")

    with open(ground_truth_path, "w", newline="") as gt_f, open(input_list_path, "w") as list_f:
        gt_writer = csv.writer(gt_f)
        gt_writer.writerow(["USI", args.identity_name])

        if args.grouping == "feature-id":
            assert args.format == "mgf", "feature-id grouping requires --format mgf"
            by_injection = defaultdict(list)
            for record, identity, smiles, _ in raw_records:
                n_total += 1
                injection = source_injection(record)
                if injection is None:
                    n_unresolved += 1
                    if args.drop_unresolved:
                        continue
                    injection = "unknown"
                if identity is None and args.smiles_fallback and smiles:
                    identity = smiles_to_inchikey(smiles)
                    if identity:
                        n_smiles_recovered += 1
                if identity is None:
                    n_no_identity += 1
                by_injection[injection].append((record, identity))

            for injection, entries in by_injection.items():
                out_path = os.path.join(mgf_dir, f"{injection}.mgf")
                with open(out_path, "w") as out_f:
                    for i, (record, identity) in enumerate(entries, start=1):
                        out_f.write(rewrite_mgf_scans(record, i))
                        if identity is not None:
                            usi = f"mzspec:USI000000:{injection}:scan:{i}"
                            gt_writer.writerow([usi, identity])
                list_f.write(out_path + "\n")
            n_files = len(by_injection)

        else:  # flat
            base_name = os.path.splitext(os.path.basename(args.input))[0]
            chunk_idx = 0
            i_in_chunk = 0
            out_f = None
            out_path = None
            for entry in raw_records:
                if args.format == "mgf":
                    record, identity, smiles, _ = entry
                else:
                    header, identity, smiles, peaks = entry

                n_total += 1
                if identity is None and args.smiles_fallback and smiles:
                    identity = smiles_to_inchikey(smiles)
                    if identity:
                        n_smiles_recovered += 1
                if identity is None:
                    n_no_identity += 1

                if out_f is None or i_in_chunk >= args.flat_chunk_size:
                    if out_f is not None:
                        out_f.close()
                    chunk_idx += 1
                    i_in_chunk = 0
                    out_path = os.path.join(mgf_dir, f"{base_name}_{chunk_idx:04d}.mgf")
                    out_f = open(out_path, "w")
                    list_f.write(out_path + "\n")

                i_in_chunk += 1
                if args.format == "mgf":
                    out_f.write(rewrite_mgf_scans(record, i_in_chunk))
                else:
                    out_f.write(msp_to_mgf_block(header, peaks, i_in_chunk))

                if identity is not None:
                    chunk_basename = f"{base_name}_{chunk_idx:04d}"
                    usi = f"mzspec:USI000000:{chunk_basename}:scan:{i_in_chunk}"
                    gt_writer.writerow([usi, identity])
            if out_f is not None:
                out_f.close()
            n_files = chunk_idx

    print(f"{n_total} spectra read, {n_files} .mgf file(s) written to {mgf_dir}")
    if args.grouping == "feature-id":
        print(f"{n_unresolved} spectra had no resolvable source injection "
              f"({'dropped' if args.drop_unresolved else 'bucketed into unknown.mgf'})")
    print(f"{n_no_identity} spectra had no identity value even after SMILES fallback "
          f"(excluded from ground truth, still clustered)")
    if args.smiles_fallback:
        print(f"{n_smiles_recovered} spectra had their identity recovered from SMILES via RDKit")
    print(f"Wrote ground truth to {ground_truth_path}")
    print(f"Wrote input list to {input_list_path}")


if __name__ == "__main__":
    main()
