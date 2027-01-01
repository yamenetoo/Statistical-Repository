import tempfile
import unittest
from pathlib import Path
import numpy as np
from kwlccharts import research_v11 as v

class ResearchV11Tests(unittest.TestCase):
    def test_fast_estimator(self):
        r=v.numerical_check()
        self.assertLessEqual(r["max_log_theta_error"],2e-5)
    def test_task_counts(self):
        c=v.cfg("smoke",{})
        self.assertEqual(len(list(v.tasks(c,"guarantee"))),2)
        self.assertEqual(v.expected_rows(c,["guarantee",0,5,55,0]),3)
        self.assertEqual(len(list(v.tasks(c,"drift"))),1)
        t=list(v.tasks(c,"fr"))
        self.assertTrue(any(x[0]=="fr_weibull" for x in t))
    def test_rank_theory_and_percentile(self):
        c=v.cfg("smoke",{})
        rows=v.execute(c,["rank",0,5,"SA",.05],None)["rows"]
        self.assertEqual(len(rows),c["rank_MC"]+1)
        self.assertEqual(rows[-1]["average_scale"],"percentile")
        self.assertAlmostEqual(rows[-1]["LCL"],np.mean([r["LCL"] for r in rows[:-1]]))
        self.assertAlmostEqual(v.resolution_theory()[0]["expected_conditional_ARL"],300.)
    def test_rng(self):
        np.testing.assert_array_equal(v.rng(1,"a",2).random(10),v.rng(1,"a",2).random(10))
        self.assertFalse(np.array_equal(v.rng(1,"a",2).random(10),v.rng(1,"a",3).random(10)))
    def test_checkpoint_and_audit(self):
        c=v.cfg("smoke",{})
        t=["known",0,5]
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); h="test"
            self.assertFalse(v.valid(root,c,t,h))
            v.run(root,c,"known",h,1,0,1,1,None)
            self.assertTrue(v.valid(root,c,t,h))
            p=v.target_path(root,t)
            before=p.stat().st_mtime_ns
            v.run(root,c,"known",h,1,0,1,1,None)
            self.assertEqual(before,p.stat().st_mtime_ns)
            v.audit(root,c,h,["known"])
            self.assertTrue(v.read(root/"audit.json")["all_selected_complete"])
            self.assertTrue((root/"merged"/"known.csv").exists())
            self.assertFalse(v.valid(root,c,t,"different"))
    def test_guarantee_modes(self):
        c=v.cfg("smoke",{})
        rows=v.execute(c,["guarantee",0,5,55,0],None)["rows"]
        self.assertEqual({r["mode"] for r in rows},{"unadjusted","median","guaranteed"})
        for r in rows:
            if r["feasible"]:
                self.assertEqual(r["failed"],r["p"]>.005)
        self.assertFalse(any(r["meets_per_scenario_bound"] for r in v.outer_summary(rows,c)))

if __name__=="__main__": unittest.main()
