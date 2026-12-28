"""Paired level-zero chunks, PHerc1667. No writes to either dataset."""
from samples import cache,concurrent,urlopen
from urllib.error import HTTPError
import numpy as np
import json
urls=['https://data.aws.ash2txt.org/samples/PHerc1667/volumes/20231117161658-7.910um-53keV-masked.zarr/0/',
      'https://dl.ash2txt.org/full-scrolls/Scroll4/PHerc1667.volpkg/volumes_zarr/20231117161658.zarr/0/']
def get(key):
    source,z,y,x=key
    dtype=['|u1','<u2'][source]
    dest=cache/('1667v1_%d_%d_%d_%d.bin'%key)
    if not dest.exists():
        try:
            with urlopen(urls[source]+f'{z}/{y}/{x}',timeout=40) as f:data=f.read(128**3*(source+1)+1)
        except HTTPError as e:
            if e.code==404 and source==0:return None
            raise
        if len(data)!=128**3*(source+1):raise IOError('truncated or unexpected data')
        dest.write_bytes(data)
    return np.fromfile(dest,dtype).reshape((128,)*3)
def verify_metadata():
    cache.mkdir(exist_ok=True)
    for j,url in enumerate(urls):
        with urlopen(url+'.zarray',timeout=20) as f:meta=json.load(f)
        assert meta['shape']==[11173+j,3340,3440] and meta['dtype']==['|u1','<u2'][j]
        assert meta['chunks']==[128]*3 and meta['order']=='C' and meta['filters']==meta['compressor']==None and meta['dimension_separator']=='/'

def fit_transfer(m,r):
    use=m>0
    coeff=np.polyfit(r[use][::17],m[use][::17],1)
    if coeff[0]<=0:raise ValueError('invalid gain')
    return coeff
