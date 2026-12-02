from pathlib import Path
import json
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'script'))
from audit_plan import audit, expected_dm_to_stars


class AuditTest(unittest.TestCase):
    def test_primordial_trace_normalization(self):
        ini=dict(primordial_number_fraction=1e-6,binary_density_floor=1e-10)
        self.assertAlmostEqual(expected_dm_to_stars(dict(dm=0,model=1),ini)/1e-16,
                               (1-1e-6)/(1+1e-6),places=15)
        self.assertEqual(expected_dm_to_stars(dict(dm=1,model=1),ini),1)

    def test_incomplete_plan_is_not_accepted(self):
        root=Path(__file__).resolve().parents[1]/'output'
        with tempfile.TemporaryDirectory(dir=root,prefix='audit-test-') as tmp:
            path=Path(tmp)
            (path/'manifest.json').write_text(json.dumps(dict(cases=[])))
            with self.assertRaisesRegex(ValueError,'complete 58-case'):
                audit(path)


if __name__=='__main__':unittest.main()
