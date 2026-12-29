"""Apply supported samples only to a matching, single-plane uint8 mesh render."""
from pathlib import Path
import json
import numpy as np
from PIL import Image

def merge(base, status, values, offset):
    if base.dtype!=np.uint8 or base.ndim!=2 or status.shape!=values.shape:
        raise ValueError('unexpected image format')
    dst=base.copy()
    region=dst[offset:offset+len(status)]
    if offset<0 or region.shape!=status.shape or not np.isin(status,[0,1,2]).all():
        raise ValueError('bad placement or codes')
    if not np.array_equal(np.isfinite(values),status==2):
        raise ValueError('inconsistent support')
    mask=(status==2)&(region==0)&(values>=0.5)&(values<=255)
    region[mask]=np.rint(values[mask]).astype('u1')
    return dst

def read(path):
    with Image.open(path) as im:
        if im.n_frames!=1 or im.mode not in ('L','F'):
            raise ValueError('expected single plane grayscale')
        return np.array(im)

def apply(folder,source,out,scan):
    meta=json.loads((folder/'manifest.json').read_text())
    shape,offset,height={'324':((1517,22090),850,56),'791':((634,1217),0,634)}[scan]
    base=read(source)
    status=read(folder/'status.tif')
    if (meta['scan'],meta['row_offset'],meta['column_offset'],base.shape,status.shape)!=(scan,offset,0,shape,(height,shape[1])):
        raise ValueError('scan or grid mismatch')
    result=merge(base,status,read(folder/'guarded.tif'),offset)
    out.mkdir(exist_ok=False)
    for name,a in [('preview',result),('changed',np.uint8(base!=result)*255)]:
        path=out/(name+'.tif')
        Image.fromarray(a).save(path)
        if not np.array_equal(read(path),a):raise IOError('round trip failed')
    print('Changed pixels',np.count_nonzero(result!=base))

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ['folder','source','output']:p.add_argument(arg,type=Path)
    p.add_argument('--confirm-matching-grid',choices=['324','791'],required=True)
    a=p.parse_args()
    apply(a.folder,a.source,a.output,a.confirm_matching_grid)
