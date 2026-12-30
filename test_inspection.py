import unittest
import numpy as np
from rim_check import rim
from local_trial import redraw
from review_crop import INNER, tapered_support

class InspectionTests(unittest.TestCase):
    def test_local_only(self):
        p=np.array([[100.,100.,z-INNER[2]] for z in (11131,11148,11196,11244,11259)])
        before=p.copy()
        q=redraw(p)
        np.testing.assert_array_equal(p,before)
        np.testing.assert_array_equal((q-p)[:,0],[0,0,14,0,0])
        np.testing.assert_array_equal(q[:,1:],p[:,1:])

    def test_rim(self):
        x=np.zeros((160,64,64),dtype='u1')
        x[:8,:,:48]=1
        x[8:16,:,:40]=1
        x[-16:,:,:24]=1
        g=rim(x,16,144)
        self.assertTrue(g[:16,:,32].all())
        self.assertFalse(g[16:,:,32].any())
        self.assertTrue(np.all(g>=tapered_support(x,16,144)))
        x[16:144]=255
        np.testing.assert_array_equal(g,rim(x,16,144))
        np.testing.assert_array_equal(g,rim(x[::-1],16,144)[::-1])
        x[-16:]=0
        self.assertFalse(rim(x,16,144)[8:16,:,32].any())
