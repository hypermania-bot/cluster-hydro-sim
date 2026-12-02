from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'script'))
from compare_plan_dm import validate_match


class DarkMatterComparisonTest(unittest.TestCase):
    def test_only_dm_may_change(self):
        baseline=dict(dm_ratio=0,zones=500,stellar_number=1e6,model=3)
        halo=dict(baseline,dm_ratio=1)
        validate_match(baseline,halo)
        for key,value in [('dm_ratio',.5),('zones',1000),('model',2),('stellar_number',1e8)]:
            with self.subTest(key=key),self.assertRaises(ValueError):
                validate_match(baseline,dict(halo,**{key:value}))


if __name__=='__main__':unittest.main()
