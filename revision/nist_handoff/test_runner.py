"""Scientific and ingestion controls; synthetic spectra, never NIST results."""
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import unittest

spec = importlib.util.spec_from_file_location('runner', Path(__file__).with_name('run.py'))
r = importlib.util.module_from_spec(spec)
spec.loader.exec_module(r)
ROOT = Path(os.environ['NIST_TEST_ROOT'])
ROOT.mkdir(parents=True, exist_ok=True)


class Controls(unittest.TestCase):
    def test_denominators_and_mixed_cluster(self):
        labels = dict(a='A', b='A', c='B', d='B', e='C', f='D')
        m = r.metrics([('a', 1), ('b', 1), ('c', 1), ('e', 2), ('f', -1)], labels)
        self.assertEqual(m['purity'], 2/3)
        self.assertEqual(m['identity_completeness'], 3/4)
        self.assertEqual(m['clustering_rate'], 3/6)
        self.assertEqual(m['pair_error'], 2/3)
        self.assertEqual(m['raw_total'], 6)

    def test_unknown_and_duplicate_ids_rejected(self):
        for assignments in [[('z', 0)], [('a', 0), ('a', 0)]]:
            with self.assertRaises(ValueError):
                r.metrics(assignments, {'a': 'A'})

    def test_empty_metrics_not_perfect(self):
        m = r.metrics([], {'a': 'A'})
        self.assertIsNone(m['purity'])
        self.assertIsNone(m['identity_completeness'])
        self.assertEqual(m['clustering_rate'], 0)

    def test_group_split_and_ion_identity(self):
        p = json.loads(Path(__file__).with_name('protocol.json').read_text())
        base = dict(inchikey='AAAAAAAAAAAAAA-BBBBBBBBBB-C', precursortype='[M+H]+', precursormz='300.1', spectrumtype='MS2')
        a = r.normalize(base)
        b = r.normalize(dict(base, inchikey='AAAAAAAAAAAAAA-CCCCCCCCCC-D', precursortype='[M-H]-'))
        self.assertEqual(r.split_group(a['group'], p), r.split_group(b['group'], p))
        self.assertNotEqual(a['identity'], b['identity'])
        self.assertEqual(b['charge'], -1)
        for updates in [dict(charge='2+'), dict(spectrumtype='MS3'), dict(inchikey=''), dict(precursormz='nan')]:
            with self.assertRaises(ValueError):
                r.normalize(dict(base, **updates))

    def test_msp_mgf_and_truncation(self):
        path = ROOT/'parser.msp'
        path.write_text('Name: x\nNum Peaks: 2\n50 1 "fragment; note"; 100 2\n')
        self.assertEqual(list(r.records(path))[0][1], [(50, 1), (100, 2)])
        path.write_text('Name: x\nNum Peaks: 3\n50 1; 100 2\n')
        with self.assertRaises(ValueError):
            list(r.records(path))
        path = ROOT/'parser.mgf'
        path.write_text('BEGIN IONS\nPEPMASS=300.1 100\n50 1\nEND IONS\n')
        self.assertEqual(len(list(r.records(path))), 1)
        path.write_text('BEGIN IONS\n50 1\n')
        with self.assertRaises(ValueError):
            list(r.records(path))

    def test_selection_respects_floor_and_no_ratio(self):
        p = json.loads(Path(__file__).with_name('protocol.json').read_text())
        def cell(e, purity, completeness):
            return dict(configuration=dict(epsilon=e, hash_size=800), metrics=dict(purity=purity, identity_completeness=completeness, pair_error=0, clustering_rate=.5))
        self.assertEqual(r.choose([cell(.1, 1, .1), cell(.5, .99, .7), cell(.8, .98, .9)], p)['configuration'], p['baseline'])
        self.assertIsNone(r.choose([cell(.8, .98, .9)], p))

    def test_feature_protocol_grid_and_v1_grid(self):
        here = Path(__file__).parent
        v1 = json.loads((here/'protocol.json').read_text())
        self.assertEqual(len(r.configurations(v1)), 24)
        features = json.loads((here/'protocol_features.json').read_text())
        configs = r.configurations(features)
        self.assertEqual(len(configs), 60)
        self.assertIn(r.normalize_config(features['baseline']), configs)
        # overlap_measure without an overlap threshold collapses to the default.
        self.assertEqual(r.normalize_config(dict(epsilon=.5, min_neighbor_overlap=0, overlap_measure='smaller')), dict(epsilon=.5))
        self.assertEqual(r.cli_args(dict(exact=True, linkage='complete')), ['--exact', '--linkage', 'complete'])
        self.assertNotIn('--filter-unknown', v1['fixed_cli_args'])
        with self.assertRaises(ValueError):
            r.configurations(dict(features, epsilons=[.5]))

    def test_end_to_end_preparation_freeze_and_dedup(self):
        source = ROOT/'synthetic.msp'
        blocks = []
        for g in range(100):
            group = ''.join(chr(65+(g//26**j)%26) for j in range(14))
            for rep in range(4):
                charge = '+' if g % 2 == 0 else '-'
                adduct = '[M+H]+' if charge == '+' else '[M-H]-'
                blocks.append(f'Name: synthetic_{g}_{rep}\nInChIKey: {group}-BBBBBBBBBB-C\nPrecursor_type: {adduct}\nPrecursorMZ: {300+g*1.1:.6f}\nSpectrum_type: MS2\nInstrument_type: SYNTHETIC\nCollision_energy: {10+rep} eV\nNum Peaks: 5\n50 {20+rep}\n80 60\n120 100\n180 50\n240 30\n')
        source.write_text('\n'.join(blocks + [blocks[0]]))
        work = ROOT/'prepared'
        p = json.loads(Path(__file__).with_name('protocol.json').read_text())
        p.update(epsilons=[.5, .8], hash_sizes=[800])
        protocol = ROOT/'smoke_protocol.json'
        r.write_json(protocol, p)
        subprocess.run([sys.executable, str(Path(r.__file__)), 'prepare', '--input', str(source), '--protocol', str(protocol), '--work', str(work), '--release', 'SYNTHETIC-NOT-NIST', '--prior-use-statement', 'Synthetic software test only'], check=True)
        manifest, _ = r.load_frozen(work, 'development')
        self.assertEqual(manifest['exclusions']['exact_duplicate'], 1)
        self.assertEqual(sum(manifest['counts'].get(s+'_'+q, 0) for s in ('development', 'heldout') for q in ('positive', 'negative')), 400)
        original = (work/'development_positive.mgf').read_bytes()
        with (work/'development_positive.mgf').open('a') as f:
            f.write('\n')
        with self.assertRaises(ValueError):
            r.load_frozen(work, 'development')
        (work/'development_positive.mgf').write_bytes(original)


if __name__ == '__main__':
    unittest.main()
