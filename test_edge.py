"""Offline regression tests for dense w011 gap filtering."""
import unittest
import numpy as np
from review_crop import edge_support

class EdgeTests(unittest.TestCase):
    def test_flanks_and_threshold(self):
        x=np.zeros((80,1,5),dtype='u1')
        x[:12,0,[0,2]]=1
        x[64:76,0,[1,2]]=1
        x[:11,0,3]=1
        x[64:75,0,3]=1
        before=x.copy()
        g=edge_support(x,16,64)
        np.testing.assert_array_equal(x,before)
        np.testing.assert_array_equal(g[:,0,0],np.arange(48)<8)
        np.testing.assert_array_equal(g[:,0,1],np.arange(48)>=40)
        self.assertTrue(g[:,0,2].all())
        self.assertFalse(g[:,0,3:].any())
        x[16:64]=255
        np.testing.assert_array_equal(edge_support(x,16,64),g)

    def test_no_overlap_in_short_gaps(self):
        x=np.zeros((40,1,1),dtype='u1')
        x[:16]=1
        for width in range(1,9):
            g=edge_support(x,16,16+width)
            np.testing.assert_array_equal(g[:,0,0],np.arange(width)<width//2)

    def test_bounds(self):
        for a,b in [(15,40),(16,16),(20,19),(16,49)]:
            with self.assertRaises(ValueError):
                edge_support(np.zeros((64,1,1)),a,b)

if __name__=='__main__':
    unittest.main()
