"""Offline regression tests for dense w011 gap filtering."""
import unittest
import numpy as np
from review_crop import edge_support, block_support, tapered_support
from surface_control import missed_cells

class TaperTests(unittest.TestCase):
    def test_no_target_access_or_mutation(self):
        x=np.zeros((160,64,80),dtype='u1')
        x[:16]=1
        x[-16:,:,:8]=1
        before=x.copy()
        g=tapered_support(x,16,144)
        np.testing.assert_array_equal(x,before)
        x[16:144]=255
        np.testing.assert_array_equal(g,tapered_support(x,16,144))
        np.testing.assert_array_equal(g,tapered_support(x[::-1],16,144)[::-1])
        self.assertTrue(np.all(g>=block_support(x,16,144)))
        self.assertTrue(g[:24,:,32].all())
        self.assertTrue(g[:16,:,48].all())
        self.assertFalse(g[16:24,:,48].any())
        self.assertFalse(g[8:24,:,56].any())
        self.assertFalse(g[24:104,:,8:].any())

    def test_requires_wide_patch(self):
        x=np.zeros((160,64,80),dtype='u1')
        x[:16,16:48,16:48]=1
        x[-16:,:,:8]=1
        self.assertFalse(tapered_support(x,16,144)[8:24].any())

    def test_short_gap_unchanged(self):
        x=np.random.default_rng(55).integers(0,2,(80,32,32),dtype='u1')
        np.testing.assert_array_equal(block_support(x,16,64),tapered_support(x,16,64))

class BlockTests(unittest.TestCase):
    def test_distinct_cells_on_every_crop_edge(self):
        for length in (2,3):
            x=np.zeros((80,40,40),dtype='u1')
            x[:16,:8*length,16:24]=1
            for k in range(4):
                for direction in (1,-1):
                    rotated=np.rot90(x[::direction],k,(1,2))
                    g=block_support(rotated,16,64)
                    g=np.rot90(g[::direction],-k,(1,2))
                    self.assertEqual(g[:8,:8,16:24].sum(),512 if length==3 else 0)
                    self.assertFalse(g[8:].any())
        x[:16]=1
        self.assertTrue(block_support(x,16,64)[:8].all())

    def test_hidden_reference_changes_scores_only(self):
        from unittest.mock import patch
        import review_crop as crop
        from surface_control import evaluate
        sample=crop.sample
        def predictions(value):
            x=np.ones((80,40,40),dtype='u1')
            x[64:,:,24:]=0
            x[16:64]=value
            raw=np.full_like(x,37)
            points=np.array([[12.5,11.,31.5],[30.,16.,43.25]])[None]
            seen=[]
            def record(volume,q):
                result=sample(volume,q)
                seen.append(result.copy())
                return result
            with patch.object(crop,'sample',record):
                scores=evaluate(x,raw,points,16,64)
            # Skip target and blank, compare all four actual estimates.
            self.assertEqual(len(seen),6)
            return scores['positives'],seen[2:]
        a,p=predictions(0)
        b,q=predictions(37)
        self.assertEqual((a,b),(0,2))
        np.testing.assert_array_equal(p,q)
        np.testing.assert_array_equal(p[-1],[[37,0]])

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
