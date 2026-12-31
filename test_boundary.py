import unittest
import numpy as np
from boundary_check import adjacent_pair, boundary, refine_support


class BoundaryTests(unittest.TestCase):
    def test_no_wrap_or_diagonal(self):
        x = np.zeros((5,5), bool)
        x[0,:2] = True
        result = np.zeros_like(x)
        result[0,2] = True
        for k in range(4):
            np.testing.assert_array_equal(adjacent_pair(np.rot90(x,k)),np.rot90(result,k))
        self.assertFalse(adjacent_pair(np.eye(5,dtype=bool)).any())

    def test_motion_symmetry_and_hidden_independence(self):
        x = np.zeros((160,128,128),dtype='u1')
        x[:8,:,:72] = 1
        x[8:16,:,:64] = 1
        x[-16:-8,:,:56] = 1
        x[-8:,:,:48] = 1
        before = x.copy()
        g = boundary(x,16,144)
        np.testing.assert_array_equal(x,before)
        self.assertTrue(g[:48,:,56].all())
        self.assertTrue(g[16:24,:,64].all())
        self.assertFalse(g[24:32,:,64].any())
        x[16:144] = 255
        np.testing.assert_array_equal(g,boundary(x,16,144))
        np.testing.assert_array_equal(g,boundary(x[::-1],16,144)[::-1])
        np.testing.assert_array_equal(g.transpose(0,2,1),boundary(x.transpose(0,2,1),16,144))

    def test_bilateral_retreat(self):
        x = np.ones((160,128,128),dtype='u1')
        x[8:16,:,120:] = 0
        x[-16:-8,:,64:] = 0
        x[-8:,:,80:] = 0
        g = boundary(x,16,144)
        self.assertFalse(g[-24:-16,:,56].any())
        self.assertTrue(g[-16:,:,56].all())
        self.assertTrue(g[-24:-16,:,48].all())

    def test_invalid_shape(self):
        for x,end in [(np.zeros((160,64,64)),144),(np.zeros((160,128,128)),64)]:
            with self.assertRaises(ValueError):
                boundary(x,16,end)

    def test_history_freezes_before_target(self):
        x = np.zeros((168,128,128),dtype='u1')
        x[:12,:,:72] = 1
        x[12:20,:,:64] = 1
        x[148:156,:,:56] = 1
        x[156:164,:,:48] = 1
        g = boundary(x,20,148)
        self.assertTrue(g[32:48,:,64].all())
        x[20:148] = 255
        np.testing.assert_array_equal(g,boundary(x,20,148))
        np.testing.assert_array_equal(g,boundary(x[::-1],20,148)[::-1])
        x[:4] = 0
        self.assertFalse(boundary(x,20,148)[32:48,:,64].any())

    def test_two_narrowing_flanks(self):
        x = np.zeros((160,128,128),dtype='u1')
        x[:8,:,:96] = 1
        x[8:16,:,:88] = 1
        x[-16:-8,:,:64] = 1
        x[-16:-8,64:,64:72] = 1
        x[-8:,:,:80] = 1
        g = boundary(x,16,144)
        self.assertTrue(g[-24:-16,96,64].all())
        self.assertFalse(g[-40:-32,96,64].any())
        np.testing.assert_array_equal(g,boundary(x[::-1],16,144)[::-1])
        np.testing.assert_array_equal(g.transpose(0,2,1),boundary(x.transpose(0,2,1),16,144))

    def test_original_ct_and_hidden_reference_are_separate(self):
        m=np.zeros((168,128,128),dtype='u1')
        m[:12,:,:72]=1
        m[12:20,:,:64]=1
        m[148:156,:,:56]=1
        m[156:164,:,:48]=1
        raw=np.full((128,128,128),40,dtype='u1')
        expected=refine_support(m,20,148,raw)
        self.assertTrue(expected[56:64,:,56].all())
        m[20:148]=255
        np.testing.assert_array_equal(expected,refine_support(m,20,148,raw))
        np.testing.assert_array_equal(expected,refine_support(m[::-1],20,148,raw[::-1])[::-1])
        self.assertTrue((raw==40).all())
        with self.assertRaises(ValueError):
            refine_support(m,20,148,raw[:-1])

    def test_exposed_trough(self):
        m=np.zeros((168,128,128),dtype='u1')
        m[:,:,:80]=1
        raw=np.full((128,128,128),50,dtype='u1')
        raw[32:40,32:64,72:80]=20
        g=refine_support(m,20,148,raw)
        self.assertFalse(g[32:40,32:40,72:80].any())
        self.assertTrue(g[32:40,40:56,72:80].all())
        self.assertTrue(g[32:40,32:40,64:72].all())
