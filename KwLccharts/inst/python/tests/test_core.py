import unittest
import numpy as np
from scipy.integrate import quad
import kwlccharts as k
from kwlccharts.studies import comparison,gradual,guarantee_summary,weibull_fit

class KwLTests(unittest.TestCase):
    def test_distribution(self):
        for p in [(1,1.5,1.5),(1.5,2,1),(2,.75,2),(.01,.5,3),(20,30,.2)]:
            u=np.array([1e-9,.01,.05,.5,.95,1-1e-9])
            np.testing.assert_allclose(k.cdf(k.ppf(u,*p),*p),u,atol=2e-8)
            self.assertAlmostEqual(quad(lambda x:k.pdf(x,*p),0,np.inf)[0],1,places=5)
        np.testing.assert_allclose(k.cdf(k.ppf([.1,.5,.9],1,30,.001),1,30,.001),[.1,.5,.9],atol=1e-8)
        self.assertAlmostEqual(float(k.ppf(.05,1,1.5,1.5)),.2097099642,places=8)
        self.assertEqual(float(k.cdf(-1,1,1,1)),0.)
        self.assertTrue(np.isinf(k.ppf(1,1,1,1)))
    def test_profile_and_anchor(self):
        p=(1,1.5,1.5); x=k.rvs(90,*p,rng=42)
        f=k.fit_profile(x)
        self.assertTrue(f.converged)
        self.assertGreaterEqual(f.loglik,k.logpdf(x,*p).sum()-1e-6)
        for row in k.rvs((10,5),*p,rng=20):
            a=k.fit_anchored(row,*p[1:]); chk=k.fit_anchored_checked(row,*p[1:])
            self.assertLess(abs(a.loglik-chk.loglik),1e-5)
    def test_ranks_and_percentile_invariance(self):
        d=k.rank_design(); self.assertEqual(d.B,19999); self.assertAlmostEqual(d.achieved,.0027)
        p=(1,1.5,1.5)
        a=k.build_chart(p,alpha=.1,k=3,u=.05,rng=8)
        b=k.build_chart(p,alpha=.1,k=3,u=.1,rng=8)
        self.assertEqual((a.lower,a.upper),(b.lower,b.upper))
        self.assertNotEqual(a.displayed,b.displayed)
        z=k.statistic(k.rvs((50,5),*p,rng=9),"SA",p)
        np.testing.assert_array_equal(k.alarm(z,a),k.alarm(z,b))
        e=k.performance(np.array([(a.lower+a.upper)/2]),a)
        self.assertEqual(e["hits"],0); self.assertTrue(np.isinf(e["arl"]))
    def test_estimated_design_smoke(self):
        p=(1,1.5,1.5); d=k.rank_design(.1,2); rng=np.random.default_rng(42)
        out=comparison(p,5,d,100,rng,history=k.rvs(80,*p,rng=rng),
                       shifts=(1,1.05),methods=("SA","Lindley","Weibull","SA-Weibull","Xbar"))
        self.assertEqual(len(out),10)
        self.assertEqual({r["phase1"] for r in out},{80})
        self.assertTrue(all(r["hits"]<=100 for r in out))
    def test_nested_calibration(self):
        p=(1,1.5,1.5)
        out=k.calibrate_phase1(k.rvs(100,*p,rng=6),alpha=.1,k=3,R=3,M=500,
                               target=5,rng=7)
        self.assertIn("feasible",out)
        if out["feasible"]: self.assertLessEqual(out["alpha_prime"],.1)
    def test_drift(self):
        rows=gradual((1,1.5,1.5),5,k.rank_design(.1,2),100,np.random.default_rng(9),
                     rate=.01,horizon=3,methods=("SA",))
        self.assertTrue(all(a["detect_by_t"]<=b["detect_by_t"] for a,b in zip(rows,rows[1:])))
        self.assertEqual(rows[0]["restricted_mean_delay"],1)
    def test_fr_and_tax_workflow(self):
        from kwlccharts.studies import tax_diagnostics
        p=(1,1.5,1.5); rng=np.random.default_rng(1)
        rows=comparison(p,5,k.rank_design(.2,2),20,rng,shifts=(1,1.1),methods=("FR","SA"))
        self.assertEqual(len(rows),4)
        x=k.rvs(59,*p,rng=8)
        r=tax_diagnostics(x,rng=9,R=2,design=k.rank_design(.1,2))
        self.assertEqual(r["retrospective"]["unused_tail"],4)
        self.assertEqual(r["retrospective"]["complete_Phase_II_groups"],0)
    def test_guarantee_uncertainty(self):
        r=dict(theta=1,a=1.5,b=1.5,n=5,phase1=250,mode="guaranteed",
               failed=False,uncertain=True,feasible=True)
        s=guarantee_summary([r]*50)[0]
        self.assertEqual(s["uncertain"],50)
        self.assertFalse(s["meets_empirical_target"])

if __name__=="__main__": unittest.main()
