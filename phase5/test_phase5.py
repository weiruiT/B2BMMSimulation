"""No subprocess, drift or avalanche launches."""
import unittest
from tempfile import TemporaryDirectory
from common import Path, np, sha, write_json
from plan import tasks, accepted, receipt
from audit import classify
from library import Kernel, Swarm, assemble
from offline import stream
from plate_joint import box
from summary import interval, compare


class TestPhysics(unittest.TestCase):
    def test_regions(self):
        for side,s in zip("AB",[1,-1]):
            self.assertEqual([classify(side,s*z) for z in [.09,.105,.111,.15,.45]],
                             ["outside","amplification","mesh","drift","outside"])

    def test_charge(self):
        t=np.arange(3401)*.25-50
        self.assertAlmostEqual(.25*sum(box(t,.37,1600.,-1.)),-(800.125-.37)/(1600.-.37))
        self.assertAlmostEqual(.25*sum(box(t,-51.,-49.,-1.)),-1.125/2)
        self.assertEqual(sum(box(t,803.,900.,-1.)),0)

    def test_streams(self):
        keys=["run/A/0/1","run/A/0/2","run/B/0/1"]
        self.assertEqual(list(map(stream,keys)),list(map(stream,keys[::-1]))[::-1])
        self.assertEqual(len(set(map(stream,keys))),3)

    def test_swarm(self):
        g=Swarm(.01,.008,.012,0)
        rng=np.random.default_rng(4)
        samples=np.array([g.advance(.13,0,0,rng) for _ in range(12000)])
        mean,sigma,width,_=g.predict(.13)
        self.assertTrue(np.min(samples[:,0])>0)
        self.assertAlmostEqual(samples[:,0].mean(),mean,delta=.02)
        np.testing.assert_allclose(samples.std(axis=0),[sigma,width,width],rtol=.03)
        self.assertIsNone(Swarm(.01,0,0,1e6).advance(.12,0,0,rng))
        with self.assertRaises(ValueError):
            g.predict(0)

    def test_draw(self):
        a=np.zeros((3,20))
        a[[0,2],3]=-4.
        bank=[Kernel("zero","A",.02,"direct",(0,0),0,0,a,"births"),
              Kernel("full","A",.02,"crossing",(0,0),0,5,a,"births")]
        rng=np.random.default_rng(6)
        def draw(u,**kw):
            return assemble(bank,[(1,"A",u,0.,0.,.125)],rng,bins=20,**kw)
        y,trace=draw(.02)
        np.testing.assert_array_equal(y[0,3:5],[-2,-2])
        self.assertEqual(trace[0][1],"zero")
        y,trace=draw(.03,use_bulk=True,swarm=Swarm(.01,0,0,0))
        np.testing.assert_allclose(y[0,7:9],[-2,-2])
        self.assertAlmostEqual(trace[0][2],-3.875)
        for u in (.03,.01,.15):
            with self.assertRaises(ValueError):
                draw(u)
        with self.assertRaises(ValueError):
            draw(.02,component="joint")

    def test_resume(self):
        plan=list(tasks(2))+list(tasks(2,near=True))
        self.assertEqual(len(plan),len({r["seed"] for r in plan}))
        with TemporaryDirectory() as d:
            job=Path(d)
            attempt=job/"try0"
            attempt.mkdir()
            self.assertIsNone(accepted(job))
            write_json(attempt/"accepted.json",receipt(attempt))
            self.assertEqual(accepted(job),attempt)
            (attempt/"corrupt").touch()
            with self.assertRaises(ValueError):
                accepted(job)

    def test_missing_stats(self):
        self.assertIsNone(interval([np.nan,1])["std"])
        self.assertAlmostEqual(interval([1,2,3,4],[4,3,2,1])["rho"],-1.)
        self.assertIsNotNone(interval([0,0,1,1])["bootstrap95"]["median"])
