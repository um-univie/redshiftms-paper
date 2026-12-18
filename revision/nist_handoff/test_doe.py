"""DOE controls without chemical identity metadata."""
import json
import os
from pathlib import Path
import unittest
import doe

ROOT = Path(os.environ['NIST_TEST_ROOT'])
ROOT.mkdir(parents=True, exist_ok=True)


class DOEControls(unittest.TestCase):
    def test_raw_nist20_unsigned_charge_is_rejected(self):
        for adduct, charge in [('M+H', '1'), ('M-H', '1'), ('M+2H', '0'), ('Cat', '1')]:
            with self.assertRaisesRegex(RuntimeError, 'requires conversion'):
                doe.ion_metadata(dict(spectrumid='NIST0000001', adduct=adduct, charge=charge, pepmass='300'), True, 1)
        # Yasin's conversion retains the raw adduct, but writes signed charges.
        self.assertEqual(doe.ion_metadata(dict(spectrumid='NIST0000001', adduct='M-H', charge='1-', pepmass='300'), True, None), (300, -1, 'charge_header'))

    def test_shared_exclusion_reasons_omit_original_header_values(self):
        self.assertEqual(doe.exclusion_reason(ValueError("could not convert string to float: 'PRIVATE_RECORD_NAME'")), 'invalid_numeric_metadata')
        self.assertEqual(doe.exclusion_reason(ValueError('missing_or_invalid_charge')), 'missing_or_invalid_charge')

    def test_design_is_complete_and_includes_baseline(self):
        for name, count in [('pilot', 3), ('epsilon-hash', 24), ('factorial', 257), ('features', 72)]:
            plan = doe.design(name)
            self.assertEqual(len(plan['cells']), count)
            self.assertEqual(len({json.dumps(c['parameters'], sort_keys=True) for c in plan['cells']}), count)
            self.assertTrue(any(c['parameters'] == doe.BASELINE for c in plan['cells']))
        cells = doe.design('factorial')['cells'][:-1]
        for factor, levels in doe.FACTORS.items():
            self.assertEqual(sum(c['parameters'][factor] == levels[0] for c in cells), 128)
            self.assertEqual(sum(c['parameters'][factor] == levels[1] for c in cells), 128)

    def test_feature_design_covers_new_linking_options(self):
        cells = [c['parameters'] for c in doe.design('features')['cells']]
        self.assertEqual(sum(c.get('linkage') == 'complete' for c in cells), 36)
        self.assertEqual(sum(c.get('min_neighbor_overlap') == 1 and c.get('overlap_measure') == 'smaller' for c in cells), 24)
        self.assertEqual(sum(c.get('min_shared_peaks') == 3 for c in cells), 36)
        self.assertEqual(sum(c.get('rep_min_cosine') == .7 for c in cells), 36)
        # Default-valued options are dropped, so the original preset is one cell.
        self.assertEqual(sum(c == doe.BASELINE for c in cells), 1)

    def test_custom_designs_validate_every_parameter(self):
        here = Path(__file__).parent/'designs'
        every = json.loads((here/'every_parameter.json').read_text())
        self.assertEqual(set(every['cells'][0]), set(doe.TUNABLE_NAMES))
        plan = doe.design('custom', every)
        args = doe.cli_args(plan['cells'][0]['parameters'])
        for flag in ['--linkage', '--min-neighbor-overlap', '--rep-min-cosine', '--min-shared-peaks', '--exact', '--transform']:
            self.assertIn(flag, args)
        self.assertEqual(plan['cells'][-1]['parameters'], doe.BASELINE)
        self.assertEqual(len(doe.design('custom', json.loads((here/'transform.json').read_text()))['cells']), 13)
        for bad in [dict(grid=dict(epsilon=[1.5])), dict(grid=dict(linkage=['average'])), dict(cells=[dict(filter_unknown=True)]),
                    dict(cells=[dict(low_mem_threshold=1)]), dict(grid=dict(fragment_tolerance=['0.02']))]:
            with self.assertRaises(ValueError):
                doe.design('custom', bad)
        with self.assertRaises(ValueError):
            doe.design('pilot', every)

    def test_binary_supports_every_flag_used(self):
        binary = os.environ.get('NIST_BINARY')
        if not binary:
            self.skipTest('NIST_BINARY not set')
        every = doe.design('custom', json.loads((Path(__file__).parent/'designs'/'every_parameter.json').read_text()))
        doe.check_binary(binary, every['fixed_cli_args'], [c['parameters'] for c in every['cells']])
        with self.assertRaisesRegex(ValueError, 'does not support'):
            doe.check_binary(binary, ['--filter-unknown', 'true'], [])

    def test_metadata_requires_no_identity(self):
        meta = dict(pepmass='300.1', charge='1-', spectrumtype='MS2')
        self.assertEqual(doe.ion_metadata(meta, False, None), (300.1, -1, 'charge_header'))
        self.assertEqual(doe.ion_metadata(dict(precursormz='301', precursortype='[M+2H]2+', mslevel='2'), False, None), (301, 2, 'adduct'))

    def test_explicit_assumptions_and_conflicts(self):
        base = dict(pepmass='300')
        with self.assertRaises(ValueError):
            doe.ion_metadata(base, False, None)
        self.assertEqual(doe.ion_metadata(base, True, -1), (300, -1, 'explicit_user_default'))
        for updates in [dict(spectrumtype='MS3'), dict(charge='1+', adduct='[M-H]-'), dict(charge='0')]:
            with self.assertRaises(ValueError):
                doe.ion_metadata(dict(base, **updates), True, -1)

    def test_assignments_validate_members_and_ignore_singletons(self):
        path = ROOT/'doe_assignments.csv'
        prefix = 'mzspec:USI000000:library_positive:scan:'
        path.write_text('identifier,cluster\n'+''.join(f'{prefix}{i},{c}\n' for i,c in [(1,0),(2,0),(3,1),(4,-1)]))
        allowed = {prefix+str(i) for i in range(1,5)}
        result = doe.assignment_counts(path, 'library_positive', allowed)
        self.assertEqual(result, dict(clustered_spectra=2, clusters=1, largest_cluster=2))
        with self.assertRaises(ValueError):
            doe.assignment_counts(path, 'library_positive', {prefix+'1'})


if __name__ == '__main__':
    unittest.main()
