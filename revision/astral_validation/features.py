"""Chromatographic feature labels for the Astral benchmark (MSV000093526, 48 DDA top-40 runs).

Stage `detect` (one run): OpenMS MassTraceDetection -> ElutionPeakDetection -> FeatureFindingMetabo on
the centroided MS1 spectra; writes <run>.featureXML.
Stage `link` (all runs): MapAlignerPoseClustering (RT alignment) + FeatureLinkerUnlabeledQT, then assigns
every MS/MS scan of the benchmark MGF files to a feature of its own run and through it to a consensus
(cross-run) feature. A scan is assigned when its precursor m/z lies within PPM of one of the feature's
mass traces (monoisotopic or isotopic) and its retention time falls inside that trace's RT extent widened
by RT_PAD seconds. Scans matching several features are marked ambiguous and receive no label.
Output: scan_features.csv (run, scan, rt, precursor_mz, feature, consensus, status).

Feature labels use only MS1 data and precursor selection, never MS/MS similarity, so they are independent
of the clustering being evaluated. They are not compound identities: adducts, in-source fragments and
co-eluting isobars form separate features.
usage: features.py detect RUN.mzML OUTDIR | features.py link OUTDIR MGFDIR
"""
import sys, csv, bisect
from pathlib import Path
import pyopenms as oms

PPM, RT_PAD = 5.0, 2.0


def detect(mzml, outdir):
    exp = oms.MSExperiment(); oms.MzMLFile().load(str(mzml), exp)
    exp.setSpectra([s for s in exp.getSpectra() if s.getMSLevel() == 1])
    mtd = oms.MassTraceDetection(); p = mtd.getDefaults()
    p.setValue('mass_error_ppm', PPM); p.setValue('noise_threshold_int', 1.0e4); p.setValue('chrom_peak_snr', 3.0)
    mtd.setParameters(p); traces = mtd.run(exp, 0)
    epd = oms.ElutionPeakDetection(); p = epd.getDefaults()
    p.setValue('chrom_fwhm', 3.0); p.setValue('width_filtering', 'auto'); epd.setParameters(p)
    split = epd.detectPeaks(traces)
    fm = oms.FeatureMap()
    ffm = oms.FeatureFindingMetabo(); p = ffm.getDefaults()
    p.setValue('isotope_filtering_model', 'none'); p.setValue('remove_single_traces', 'false')
    p.setValue('report_convex_hulls', 'true'); p.setValue('local_mz_range', 6.5); p.setValue('chrom_fwhm', 3.0)
    p.setValue('charge_lower_bound', 1); p.setValue('charge_upper_bound', 3)
    ffm.setParameters(p); ffm.run(split, fm)
    fm.setUniqueIds(); fm.setPrimaryMSRunPath([str(mzml).encode()])
    out = Path(outdir) / (Path(mzml).stem + '.featureXML'); oms.FeatureXMLFile().store(str(out), fm)
    print(mzml, 'traces', len(traces), 'peaks', len(split), 'features', fm.size(), flush=True)


def link(outdir, mgfdir):
    outdir = Path(outdir)
    files = sorted(outdir.glob('*.featureXML')); assert len(files) == 48, len(files)
    maps = []
    for f in files:
        fm = oms.FeatureMap(); oms.FeatureXMLFile().load(str(f), fm); maps.append(fm)
    # RT alignment to the map with most features, then QT linking.
    ref = max(range(len(maps)), key=lambda i: maps[i].size())
    al = oms.MapAlignmentAlgorithmPoseClustering(); p = al.getDefaults()
    p.setValue('max_num_peaks_considered', 10000); p.setValue('pairfinder:distance_MZ:max_difference', 10.0)
    p.setValue('pairfinder:distance_MZ:unit', 'ppm'); al.setParameters(p); al.setReference(maps[ref])
    aligned = []
    for i, fm in enumerate(maps):
        if i == ref: aligned.append(fm); continue
        try:
            trafo = al.align(fm)
            oms.MapAlignmentTransformer().transformRetentionTimes(fm, trafo, True)
        except RuntimeError as e:  # no landmark pairs: keep the run's own RTs (same LC method and sequence)
            print('alignment failed, unaligned:', files[i].stem, e, flush=True)
        aligned.append(fm)
    cmap = oms.ConsensusMap()
    lk = oms.FeatureGroupingAlgorithmQT(); p = lk.getDefaults()
    p.setValue('distance_RT:max_difference', 15.0); p.setValue('distance_MZ:max_difference', 5.0)
    p.setValue('distance_MZ:unit', 'ppm'); lk.setParameters(p)
    lk.group(aligned, cmap)
    owner = {}
    for ci, cf in enumerate(cmap):
        for h in cf.getFeatureList():
            owner[(h.getMapIndex(), h.getUniqueId())] = ci
    oms.ConsensusXMLFile().store(str(outdir / 'linked.consensusXML'), cmap)
    # Per-run trace index from the ORIGINAL (unaligned) maps: precursor RTs are in run time.
    rows = []; stats = dict(assigned=0, ambiguous=0, none=0)
    for mi, f in enumerate(files):
        orig = oms.FeatureMap(); oms.FeatureXMLFile().load(str(f), orig)
        tr = []  # (mz, rt_lo, rt_hi, feature uid)
        for feat in orig:
            for hull in feat.getConvexHulls():
                pts = hull.getHullPoints()
                if len(pts) == 0: continue
                rts = [q[0] for q in pts]; mzs = [q[1] for q in pts]
                tr.append((sum(mzs) / len(mzs), min(rts) - RT_PAD, max(rts) + RT_PAD, feat.getUniqueId()))
        tr.sort(); mzs = [t[0] for t in tr]
        run = f.stem
        scan = rt = pmz = None
        with open(Path(mgfdir) / (run + '.mgf')) as fh:
            for line in fh:
                if line.startswith('SCANS='): scan = int(line[6:])
                elif line.startswith('RTINSECONDS='): rt = float(line[12:])
                elif line.startswith('PEPMASS='): pmz = float(line[8:].split()[0])
                elif line.startswith('END IONS'):
                    lo = bisect.bisect_left(mzs, pmz * (1 - PPM * 1e-6)); hi = bisect.bisect_right(mzs, pmz * (1 + PPM * 1e-6))
                    hits = {tr[k][3] for k in range(lo, hi) if tr[k][1] <= rt <= tr[k][2]}
                    if len(hits) == 1:
                        uid = hits.pop(); status = 'assigned'; feat = f'{run}:{uid}'; cons = owner.get((mi, uid), '')
                    else:
                        status = 'ambiguous' if hits else 'none'; feat = cons = ''
                    stats[status] += 1
                    rows.append((run, scan, rt, pmz, feat, cons, status))
    with open(outdir / 'scan_features.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['run', 'scan', 'rt', 'precursor_mz', 'feature', 'consensus', 'status']); w.writerows(rows)
    print('consensus features', cmap.size(), stats, flush=True)


if __name__ == '__main__':
    {'detect': lambda: detect(sys.argv[2], sys.argv[3]), 'link': lambda: link(sys.argv[2], sys.argv[3])}[sys.argv[1]]()
