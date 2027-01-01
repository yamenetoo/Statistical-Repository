import unittest
import numpy as np
from kwlccharts import core, fast_profile_v12 as fast

class AnalyticalProfileTests(unittest.TestCase):
    def test_score_matches_original(self):
        for x in (np.array([.1,.4,1.,2.,4.]),
                  np.array([.001,.002,.003,.01]),
                  np.array([5.,20.,60.,100.])):
            for z in (np.log([.4,.7]),np.log([1.7,2.1]),np.log([25.,.2])):
                f,g,b=fast.score(x,z)
                h=1e-5; eye=np.eye(2)
                fd=np.array([(fast.original_objective(x,z+h*e)-fast.original_objective(x,z-h*e))/(2*h) for e in eye])
                np.testing.assert_allclose(f,fast.original_objective(x,z),rtol=1e-10,atol=1e-8)
                np.testing.assert_allclose(g,fd,rtol=2e-4,atol=2e-4)
                self.assertTrue(core.BOUNDS[0]<=b<=core.BOUNDS[1])
    def test_reference_fits(self):
        rng=np.random.default_rng(312)
        for p in ((1,1.5,1.5),(1.5,2,1),(2,.75,2)):
            for n in (5,10,55):
                x=core.rvs(n,*p,rng=rng)
                old=fast.REFERENCE(x); new=fast.fit_profile(x)
                self.assertGreaterEqual(new.loglik,old.loglik-.005)
                np.testing.assert_allclose(np.log(core.ppf([.05,.10],*old.params)),
                                           np.log(core.ppf([.05,.10],*new.params)),
                                           atol=.02,rtol=0.)
    def test_public_api_not_patched(self):
        self.assertIs(core.fit_profile,fast.REFERENCE)

if __name__=="__main__":
    unittest.main()
