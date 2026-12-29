"""Matched PHerc1667 gap test. Requires the pinned Rescue source on PYTHONPATH."""
import argparse, json, tempfile
from pathlib import Path
import numpy as np
from rescue import COARSE, FINE
from overlay import Overlay
from source import Remote
import mesh_overlay as lab

CONFIG = {'324':(FINE,10880,[(31,59),(32,59),(31,22)]),
          '791':(COARSE,3712,[(9,11),(8,15),(17,16),(9,10)])}

class Hidden:
    def __init__(self, src, a, b):
        self.src,self.scan,self.shape,self.a,self.b = src,src.scan,src.shape,a,b
    def tile(self, raw, coord):
        data=self.src.tile(raw,coord)
        if not raw:
            z=coord[0]*128
            data=data.copy()
            data[max(0,self.a-z):max(0,self.b-z)]=0
        return data
    def preview(self, raw, begin, end):
        if not raw and begin*32<self.b and end*32>self.a:
            raise ValueError('masked preview overlaps test')
        return self.src.preview(raw,begin,end)

def stats(truth,pred):
    return dict(fills=int(np.count_nonzero((truth==0)&(pred>0))),
                missed=int(np.count_nonzero((truth>0)&(pred==0))),
                wrong_positive=int(np.count_nonzero((truth>0)&(pred>0)&(truth!=pred))))

def compare(code,out,cache,offline):
    scan,a,columns=CONFIG[code]
    lo,hi=lab.scans[code][-2:]
    b=a+hi-lo
    src=Remote(scan,cache,offline)
    layer=Overlay(Hidden(src,a,b),mode='refined',bands=[(a,b)])
    real=Overlay(src,mode='refined')
    rows=[]
    mesh=lab.mesh(code)
    for y,x in columns:
        part=(slice(a,b),slice(y*128,(y+1)*128),slice(x*128,(x+1)*128))
        m=np.concatenate([src.tile(False,(z,y,x)) for z in range(a//128-1,b//128+1)])
        truth=m[128:-128]
        raw=np.concatenate([src.tile(True,(z,y,x)) for z in range(a//128,b//128)])
        direct=lab.convert(code,raw)
        gate=lab.support(m,128,len(m)-128)
        res=layer.read(part)
        if res.before.any() or not truth.any():raise ValueError('invalid control')
        row=dict(y=y,x=x,zeros=int((truth==0).sum()),positives=int((truth>0).sum()))
        for name,pred in [('direct',direct),('guard',direct*gate),('refined',res.after)]:
            row[name]=stats(truth,pred)
        # Actual defect: compare interpolated values, no accuracy labels.
        z0=(lo//128)*128
        stop=z0+(384 if code=="324" else 640)
        band=real.read((slice(z0,stop),*part[1:]))
        mm,raw=lab.blocks(code,y,x)
        if not np.array_equal(mm,band.before):raise ValueError('input mismatch')
        origin=[128*x,128*y,z0]
        _,_,d,g=lab.render(mesh,mm,lab.convert(code,raw),origin,lo-z0,hi-z0)
        _,_,r,_=lab.render(mesh,mm,band.after,origin,lo-z0,hi-z0)
        row['gap']=dict(vertices=len(d),direct=int((d>0).sum()),guard=int(((d>0)&g).sum()),
                        refined=int((r>0).sum()),different=int((abs(d-r)>1e-5).sum()))
        rows.append(row)
        print(code,row,flush=True)
    out.mkdir(exist_ok=False)
    (out/'scores.json').write_text(json.dumps(dict(scan=code,control=[a,b],gap=[lo,hi],rows=rows),indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scan',choices=CONFIG)
    p.add_argument('out',type=Path)
    p.add_argument('--cache',type=Path,default=Path(tempfile.gettempdir())/'scrolllab-refined')
    p.add_argument('--offline',action='store_true')
    args=p.parse_args()
    compare(args.scan,args.out,args.cache,args.offline)

