from apply_overlay import merge
import numpy as np
from mesh_overlay import convert,support
import unittest

class Tests(unittest.TestCase):
    def test_preserve(self):
        a=np.array([[1,2,3,4],[0,0,0,8]],'u1')
        s=np.array([[0,1,2,2]])
        v=np.array([[np.nan,np.nan,42.2,27.]])
        b=merge(a,s,v,1)
        self.assertEqual(b.tolist(),[[1,2,3,4],[0,0,42,8]])
        self.assertEqual(a[1,2],0)
        with self.assertRaises(ValueError):merge(a,s,v,2)
        with self.assertRaises(ValueError):merge(a,s,v*float('nan'),1)
    def test_flanks(self):
        a=np.ones((40,1,2),'u1')
        a[:4]=0
        a[-5:,0,0]=0
        self.assertEqual(support(a,16,24).tolist(),[[False,True]])
    def test_intensity(self):
        for scan,lo,hi in [('324',12460,61260),('791',12240,59440)]:
            self.assertEqual(convert(scan,np.array([0,lo,(hi+lo)//2,hi,65535],'u2')).tolist(),[0,0,127,255,255])
if __name__=='__main__':unittest.main()
