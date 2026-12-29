"""Two-resolution PHerc1667 CT sampler. XYZ mesh coordinates, ZYX storage."""
from pathlib import Path
from urllib.request import urlopen, Request
from urllib.error import HTTPError
from concurrent.futures import ThreadPoolExecutor
import tempfile,json,io
import numpy as np
from PIL import Image
cache=Path(tempfile.gettempdir())/'ScrollLab-1667-review28'
cache.mkdir(exist_ok=True)
root='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1667/segments/'
paths={'791':'20240304141531-w013_20240304141531_flatboi/mesh/20240304141531-on-20231117161658-7.91um.tifxyz/',
       '324':'20260612121456-w011_20260108140509268_merged_v4_flatboi_straightened_v4/mesh/20260612121456-on-20231107190228-3.24um.tifxyz/'}
def mesh(scan):
    def load(axis):
        url=root+paths[scan]+axis+'.tif'
        if scan=='791':
            dest=cache/('w013-'+axis+'.tif')
            if not dest.exists():
                with urlopen(url,timeout=60) as f:b=f.read(6000001)
                if len(b)>6000000:raise ValueError('unexpected TIFF')
                dest.write_bytes(b)
            with Image.open(dest) as im:return np.array(im)
        start=8+22090*4*850
        size=22090*4*56
        dest=cache/('w011-850-'+axis+'.bin')
        if not dest.exists():
            req=Request(url,headers={'Range':f'bytes={start}-{start+size-1}'})
            with urlopen(req,timeout=60) as f:
                if f.status!=206 or not f.headers['Content-Range'].startswith(f'bytes {start}-{start+size-1}/'):raise ValueError('unexpected range')
                b=f.read(size+1)
            if len(b)!=size:raise ValueError('truncated')
            dest.write_bytes(b)
        return np.fromfile(dest,'<f4').reshape(56,22090)
    with ThreadPoolExecutor(3) as pool:return np.stack(list(pool.map(load,'xyz')),-1)
# Windows and gap limits reported by sqa2022, Villa #3146, comment 8118021776.
scans={'324':('20231107190228','3.240um-88keV',12460,61260,11132,11260),
       '791':('20231117161658','7.910um-53keV',12240,59440,4222,4606)}
def urls(scan):
    id,label,*_=scans[scan]
    return [f'https://data.aws.ash2txt.org/samples/PHerc1667/volumes/{id}-{label}-masked.zarr/0/',
            f'https://dl.ash2txt.org/full-scrolls/Scroll4/PHerc1667.volpkg/volumes_zarr/{id}.zarr/0/']
def get(key):
    scan,s,z,y,x=key
    dest=cache/(('1667v1' if scan=='791' else 'hi324')+('_%d_%d_%d_%d.bin'%(s,z,y,x)))
    if not dest.exists():
        try:
            with urlopen(urls(scan)[s]+f'{z}/{y}/{x}',timeout=60) as f:b=f.read(128**3*(1+s)+1)
        except HTTPError as e:
            if not s and e.code==404 and scan=='791' and z in (33,34):return None
            raise
        if len(b)!=128**3*(1+s):raise ValueError('unexpected length')
        dest.write_bytes(b)
    return np.fromfile(dest,('<u2' if s else 'u1')).reshape((128,)*3)
def convert(scan,a):
    lo,hi=scans[scan][2:4]
    return ((a.astype(np.int32).clip(lo,hi)-lo)*255//(hi-lo)).astype('u1')
def blocks(scan,y,x):
    ids=range(86,89) if scan=='324' else range(32,37)
    keys=[(scan,s,z,y,x) for z in ids for s in range(2)]
    with ThreadPoolExecutor(5) as pool:
        chunks=list(pool.map(get,keys))
    zero=np.zeros((128,)*3,'u1')
    return [np.concatenate([zero if a is None else a for a in chunks[s::2]]) for s in range(2)]
def support(m,lo,hi):
    return ((m[lo-16:lo]>0).sum(0)>=12)&((m[hi:hi+16]>0).sum(0)>=12)
def score(m,v,lo,hi):
    target=m[lo:hi]
    direct=v[lo:hi]
    if not np.any(target):raise ValueError('empty test')
    out=[]
    for gate in [True,(m[lo-1]>0)&(m[hi]>0),support(m,lo,hi)]:
        pred=np.where(gate,direct,0)
        out.append([int(((target==0)&(pred>0)).sum()),int(((target>0)&(pred==0)).sum()),int(((target>0)&(target!=direct)).sum())])
    return [int((target==0).sum()),int((target>0).sum()),out]
def check(m,v,lo,hi):
    for sl in [slice(0,lo),slice(hi,None)]:
        a,b=m[sl],v[sl]
        idx=np.argwhere(a[1:-1:5,1:-1:5,1:-1:5]>0)*5+1
        if len(idx)<1000:raise ValueError('too little support')
        ref=a[tuple(idx.T)]
        err=[np.mean(b[tuple((idx+d-1).T)]!=ref) for d in np.ndindex(3,3,3)]
        if err[13]!=0 or sorted(err)[1]<.01:raise ValueError('ambiguous or mismatched registration')
def interpolate(a,idx,w):
    return sum(a[tuple((idx+d).T)]*np.where(d,w,1-w).prod(1) for d in np.ndindex(2,2,2))
def render(a,m,v,origin,lo,hi):
    """Return UV indices, baseline, direct and supported samples. No source writes."""
    p=a.astype(float)-origin
    keep=((p>=[0,0,lo])&(p<[127,127,hi-1])).all(2)
    q=p[keep][:,::-1]
    idx=q.astype(int)
    w=q-idx
    gate=support(m,lo,hi)
    ok=np.ones(len(q),bool)
    for d in np.ndindex(2,2,2):
        z,y,x=(idx+d).T
        ok &= gate[y,x] | (np.where(d,w,1-w).prod(1)==0)
    base=interpolate(m,idx,w)
    direct=interpolate(v,idx,w)
    if np.any(base):raise ValueError('region no longer blank; inspect upstream before use')
    return keep,base,direct,ok

def run(scan,out,columns):
    for s,url in enumerate(urls(scan)):
        with urlopen(url+'.zarray',timeout=30) as f:meta=json.load(f)
        expected=dict(chunks=[128]*3,dtype=['|u1','<u2'][s],compressor=None,filters=None,order='C',dimension_separator='/',fill_value=0,zarr_format=2)
        if any(meta.get(k,'absent')!=val for k,val in expected.items()):raise ValueError('layout changed')
    a=mesh(scan)
    z0=128*(86 if scan=='324' else 32)
    lo,hi=[i-z0 for i in scans[scan][-2:]]
    status=np.zeros(a.shape[:2],'u1')
    direct=np.full(status.shape,np.nan,'f4')
    reports=[]
    for y,x in columns:
        m,r=blocks(scan,y,x)
        v=convert(scan,r)
        check(m,v,lo,hi)
        keep,base,values,ok=render(a,m,v,[128*x,128*y,z0],lo,hi)
        if np.any(status[keep]):raise ValueError('duplicate column')
        status[keep]=np.where(ok,2,1)
        direct[keep]=values
        row=dict(y=y,x=x,eligible=len(ok),accepted=int(ok.sum()),direct_positive=int((values>0).sum()),accepted_positive=int((values[ok]>0).sum()),controls=[score(m,v,32,96),score(m,v,len(m)-96,len(m)-32)])
        print(scan,row,flush=True)
        reports.append(row)
    if not reports or not np.any(status):raise ValueError('no surface samples')
    out.mkdir(exist_ok=False)
    offset=850 if scan=='324' else 0
    for name,img in [('direct',direct),('guarded',np.where(status==2,direct,np.nan)),('status',status)]:
        path=out/(name+'.tif')
        Image.fromarray(img).save(path)
        with Image.open(path) as im:
            if not np.array_equal(np.asarray(im),img,equal_nan=True):raise IOError('TIFF mismatch')
    info=dict(scan=scan,mesh=root+paths[scan],volumes=urls(scan),row_offset=offset,column_offset=0,z_half_open=scans[scan][-2:],codes=['outside','review only','supported'],columns=reports)
    (out/'manifest.json').write_text(json.dumps(info,indent=2))
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scan',choices=paths)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    run(args.scan,args.output,[(31,59),(32,59),(31,22)] if args.scan=='324' else [(9,11),(8,15),(17,16),(9,10)])
