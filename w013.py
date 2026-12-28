from samples import *
from PIL import Image
import numpy as np
mesh='PHerc1667/segments/20240304141531-w013_20240304141531_flatboi/mesh/20240304141531-on-20231117161658-7.91um.tifxyz/'
def plane(a):
    f=cache/('w013-'+a+'.tif')
    cache.mkdir(exist_ok=True)
    if not f.exists():
        with urlopen(root+mesh+a+'.tif',timeout=40) as r:b=r.read(6000001)
        assert len(b)<6000001
        f.write_bytes(b)
    with Image.open(f) as im:
        assert im.mode=='F'
        return np.array(im)
def grid():
    with concurrent.futures.ThreadPoolExecutor(3) as pool:return np.stack(list(pool.map(plane,'xyz')),-1)
