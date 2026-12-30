"""Offline regression tests for dense w011 gap filtering."""
import unittest
import numpy as np
from review_crop import edge_support, block_support
from surface_control import missed_cells

class BlockTests(unittest.TestCase):
    def test_corner_and_straight_edge(self):
        x=np.zeros((80,40,40),dtype='u1')
        x[:16,8:32,8:32]=1
        g=block_support(x,16,64)
        self.assertFalse(g[:,8,8].any())
        self.assertTrue(g[:8,16,8].all())
        self.assertFalse(g[8:].any())
        x[64:72,:8,:8]=1
        self.assertTrue(block_support(x,16,64)[:8,8,8].all())

    def test_interior_majority_and_target_isolation(self):
        x=np.ones((80,24,24),dtype='u1')
        x[:4,8:16,8:16]=0
        self.assertFalse(block_support(x,16,64)[20,8,8])
        x[0,8,8]=1
        before=x.copy()
        g=block_support(x,16,64)
        self.assertTrue(g.all())
        np.testing.assert_array_equal(x,before)
        x[16:64]=0
        np.testing.assert_array_equal(g,block_support(x,16,64))

    def test_direction_symmetry(self):
        x=np.random.default_rng(0).integers(0,2,(80,32,24),dtype='u1')
        np.testing.assert_array_equal(block_support(x,16,64),
                                      block_support(x[::-1],16,64)[::-1])

    def test_bounds(self):
        for shape,a,b in [((80,16,16),15,63),((80,16,16),16,65),
                          ((80,16,10),16,64),((80,16,16),16,63)]:
            with self.assertRaises(ValueError):
                block_support(np.zeros(shape),a,b)

    def test_zero_weight_corner(self):
        m=np.ones((32,16,16),dtype='u1')
        self.assertEqual(missed_cells(m,np.zeros_like(m),np.array([[7.,7.,15.]]),8),
                         [[8,0,0]])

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
