import unittest,numpy as np
from trace_xy import path,trace,section,scores
class Tracing(unittest.TestCase):
    def test_anchored_path(self):
        mask=np.zeros(80,bool)
        mask[8:-8]=True
        cost=np.ones((80,25))
        cost[:,18]=0
        s=path(cost,mask)
        self.assertEqual(max(abs(s)),6)
        self.assertTrue((s[~mask]==0).all())
        self.assertLessEqual(max(abs(np.diff(s))),1)
    def test_constant(self):
        with self.assertRaises(ValueError):scores(np.zeros((50,37)),np.arange(50)>8)
    def test_sheet(self):
        y,x=np.mgrid[:11,:11]
        g=np.stack([x*10,20+0*x,y*10],-1)
        m=(abs(y-5)<2)&(abs(x-5)<2)
        p,axis,mask=section(g,m,52)
        self.assertEqual(axis,1)
        q,dx=trace(p,axis,mask,lambda u:30+100*np.exp(-(u[:,:,1]-20)**2/6))
        np.testing.assert_array_equal(p,q)
        with self.assertRaises(ValueError):section(g,m,180)
if __name__=='__main__':unittest.main()
