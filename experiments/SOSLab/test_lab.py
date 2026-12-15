"""独立代回原动力学做回归检查。采样用于排查符号和坐标变换错误。"""
import unittest
import numpy as np
from sos_lab import scalar,joint,alternating,bounded


def law(k,q,v):
    return -k[0]*q-k[1]*v-k[2]*q**3-k[3]*q**2*v


class TestSOS(unittest.TestCase):
    def test_scalar(self):
        x=np.linspace(-3,3,401)
        for price in [.1,.4,.9,1,1.2]:
            r=scalar(price=price)
            k,l=r['k']
            f=x+2*x**3-x**5-k*x-l*x**3
            np.testing.assert_allclose(-x*f-.4*x**2,(x**3-r['b']*x)**2,atol=1e-10)

    def test_joint(self):
        z=np.random.default_rng(12).normal(size=(2,300))
        q,v=z
        for a in [.15,.5,1.2]:
            s=joint(a)
            P=np.array(s['P'])
            y=P@z
            V=np.sum(y*z,axis=0)
            u=law(s['k'],q,v)
            Vdot=2*(y[0]*v+y[1]*(q+q**3+u))
            R=np.sum(y*(np.array(s['Q0'])@y),axis=0)+2*s['d']*q**2*y[1]**2
            np.testing.assert_allclose(-Vdot-2*a*V,R,atol=1e-9)
            self.assertTrue(np.all(R>=-1e-9))

    def test_alternating(self):
        q,v=np.random.default_rng(99).normal(size=(2,500))
        for a0,c0,d0 in [(1.5,.25,.5),(3.,1.,.8),(6.,1.6,1.6)]:
            s=alternating(c0,12,8,a0,d0)
            prev=0.
            for h in s['hist']:
                a,c,d=h['V']
                u=law(h['k'],q,v)
                Vdot=(2*a*q+2*c*v+4*d*q**3)*v+(2*c*q+2*v)*(q+q**3+u)
                self.assertLessEqual(np.max(Vdot+2*h['t']*(1+q*q)*(q*q+v*v)),1e-9)
                self.assertTrue(prev<=h['t']+1e-8<=s['tstar']+1e-7)
                prev=h['t']
            self.assertAlmostEqual(s['tstar'],4-np.sqrt(7))

    def test_local(self):
        t=np.linspace(0,2*np.pi,721)
        r=np.linspace(0,1,33)[:,None]
        for R in [1,1.8,3.]:
            q=R*r*np.cos(t)
            v=R*r*np.sin(t)-q
            lo=bounded(R,full=True)
            hi=bounded(R,linear=True,full=True)
            self.assertLessEqual(lo['U'],hi['U']+1e-6)
            for z in (lo,hi):
                u=law(z['k'],q,v)
                V=q*q+(q+v)**2
                Vdot=2*q*v+2*(q+v)*(v+q+q**3+u)
                self.assertLessEqual(np.max(np.abs(u)),z['U']+2e-6)
                self.assertLessEqual(np.max(Vdot+2*z['rate']*V),2e-6)
                self.assertEqual(len(z['grams']),4)


if __name__=='__main__':
    unittest.main(verbosity=2)
