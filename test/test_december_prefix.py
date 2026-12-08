import sys
from pathlib import Path
import unittest
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'script'))
from plot_december import retained_prefix


class PrefixTests(unittest.TestCase):
    def test_preserve_successful_initial_part(self):
        h=np.ones((5,27));h[:,0]=[0,1,2,2,2]
        c=np.ones((5,17));c[3:,4]=9
        r=np.ones((5,3))
        hh,cc,rr,meta=retained_prefix(h,c,r)
        self.assertEqual(len(hh),3)
        self.assertEqual(meta['excluded_rows'],2)
        self.assertEqual(len(h),5)
        np.testing.assert_array_equal(cc,c[:3])

    def test_unchanged_duplicate_not_catastrophe(self):
        h=np.ones((3,27));h[:,0]=[0,1,1]
        c=np.ones((3,17));r=np.ones((3,3))
        self.assertEqual(len(retained_prefix(h,c,r)[0]),3)


if __name__=='__main__':
    unittest.main()
