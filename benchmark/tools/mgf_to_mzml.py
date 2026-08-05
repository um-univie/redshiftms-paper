#!/usr/bin/env python3
"""Convert an MGF file to mzML, preserving scan numbers in the nativeID.

incremental_clustering_sep_ver.py parses scan numbers out of the mzML
nativeID (expects "...scan=<N>"). pyopenms's MascotGenericFile loader does
not populate that from MGF TITLE/SCANS fields, so a plain
MzMLFile.store(MascotGenericFile.load(...)) round-trip produces index-based
IDs that the clustering script cannot parse. This rebuilds each spectrum by
hand from the MGF TITLE/SCANS/RTINSECONDS/PEPMASS/CHARGE fields instead.
"""
import argparse
import re

import pyopenms as oms
from pyteomics import mgf


def convert(mgf_path: str, mzml_path: str) -> int:
    exp = oms.MSExperiment()
    n = 0
    with mgf.read(mgf_path) as reader:
        for entry in reader:
            params = entry["params"]
            title = params.get("title", "")
            m = re.search(r"scan=(\d+)", title)
            if not m and "scans" in params:
                m = re.search(r"(\d+)", str(params["scans"]))
            scan_num = int(m.group(1)) if m else n + 1

            spec = oms.MSSpectrum()
            spec.setNativeID(f"controllerType=0 controllerNumber=1 scan={scan_num}")
            spec.setMSLevel(2)

            rt = params.get("rtinseconds")
            if rt is not None:
                spec.setRT(float(rt))

            pepmass = params.get("pepmass", (0.0, 0.0))
            precursor_mz = pepmass[0] if isinstance(pepmass, (tuple, list)) else pepmass

            charge_field = params.get("charge")
            charge = 0
            if charge_field:
                raw = charge_field[0] if isinstance(charge_field, (list, tuple)) else charge_field
                charge = int(re.sub(r"[+-]", "", str(raw)))

            prec = oms.Precursor()
            prec.setMZ(float(precursor_mz))
            if charge:
                prec.setCharge(charge)
            spec.setPrecursors([prec])

            spec.set_peaks((entry["m/z array"], entry["intensity array"]))
            exp.addSpectrum(spec)
            n += 1

    oms.MzMLFile().store(mzml_path, exp)
    return n


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mgf_path")
    ap.add_argument("mzml_path")
    args = ap.parse_args()
    count = convert(args.mgf_path, args.mzml_path)
    print(f"{args.mgf_path} -> {args.mzml_path}: {count} spectra")
