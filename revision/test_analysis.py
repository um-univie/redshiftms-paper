"""Small independent checks of scientific scoring and sensitivity conventions."""
import unittest
import pandas as pd
from reanalyze import score

class Metrics(unittest.TestCase):
    def test_noise_counts_against_identity_completeness(self):
        g=pd.DataFrame({'USI':list('abcdef'),'PeptideSequence':['A','A','A','B','B','B']})
        c=pd.DataFrame({'identifier':list('abcdef'),'cluster':[1,1,-1,1,2,2]})
        r=score(c,g,6)
        self.assertAlmostEqual(r['purity'],4/5)
        self.assertAlmostEqual(r['identity_completeness'],4/6)
        self.assertAlmostEqual(r['clustering_rate'],5/6)
        self.assertAlmostEqual(r['pair_error'],1/2)
        self.assertNotAlmostEqual(r['pair_error'],1-r['purity'])
    def test_duplicate_spectrum_is_rejected(self):
        g=pd.DataFrame({'USI':['a','b'],'PeptideSequence':['A','A']})
        c=pd.DataFrame({'identifier':['a','a'],'cluster':[1,1]})
        with self.assertRaises(AssertionError):score(c,g,2)
    def test_complete_recovery(self):
        g=pd.DataFrame({'USI':list('abcd'),'PeptideSequence':['A','A','B','B']})
        c=pd.DataFrame({'identifier':list('abcd'),'cluster':[1,1,2,2]})
        r=score(c,g,4)
        for k in ['purity','identity_completeness','clustering_rate']:self.assertEqual(r[k],1)
        self.assertEqual(r['pair_error'],0)
    def test_identity_levels_and_second_peptides(self):
        # A occurs at charge 2 (a,b) and charge 3 (c,d); e is labelled B but also carries A.
        g=pd.DataFrame({'USI':list('abcdefg'),'PeptideSequence':['A','A','A','A','B','B','B']})
        ident=pd.DataFrame({'USI':list('abcdefg'),'charge_group':[0,0,1,1,2,2,2],'mass_group':[0,0,1,1,2,2,2],'second_peptides':['','','','','A','','']})
        c=pd.DataFrame({'identifier':list('abcdefg'),'cluster':[1,1,2,2,1,3,3]})
        r=score(c,g,7,ident)
        self.assertAlmostEqual(r['identity_completeness'],4/7)
        self.assertAlmostEqual(r['identity_completeness_charge'],6/7)
        self.assertAlmostEqual(r['identity_completeness_mass'],6/7)
        self.assertAlmostEqual(r['pair_error'],2/5)
        self.assertEqual(r['pair_error_unflagged'],0)
        self.assertEqual(r['pair_error_second_allowed'],0)
        self.assertEqual(r['purity_unflagged'],1)
        self.assertEqual(score(c,g,7)['pair_error'],r['pair_error'])
    def test_mutual_second_peptides_count_once(self):
        g=pd.DataFrame({'USI':list('ab'),'PeptideSequence':['A','B']})
        ident=pd.DataFrame({'USI':list('ab'),'charge_group':[0,1],'mass_group':[0,1],'second_peptides':['B','A']})
        c=pd.DataFrame({'identifier':list('ab'),'cluster':[1,1]})
        self.assertEqual(score(c,g,2,ident)['pair_error_second_allowed'],0)
if __name__=='__main__':unittest.main()
