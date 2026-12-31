"""Evaluate w011 surface and volume errors on 128-plane masked gaps."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import numpy as np
import review_crop as c
lab=c.lab
tiles=[(420,25,59),(480,17,56),(7500,55,30),(20000,28,19)]
# Additional rim tests chosen by geometry after two absent masked tiles.
tiles.extend([(350,36,59),(362,34,59),(370,33,59),(390,30,59)])
nearby=[(356,35,59),(346,37,59),(395,29,59),(406,27,59)]
upper=[(370,34,59),(390,31,59),(410,28,59),(455,21,58),(7500,56,30),(20000,28,19)]
groups={'original':(85,tiles),'nearby':(85,nearby),'upper':(88,upper)}
a,b=20,148
def run(mesh,center,y,x,z0,*,candidate=None,comparison=None,use_raw=False,span=(a,b)):
    a,b=span
    origin=np.array([128*x,128*y,128*z0])
    patch=mesh[:,center-6:center+7].astype(float)-origin
    uv=np.indices((1101,241))/20
    q=np.stack([c.map_coordinates(t,uv,order=1) for t in patch.transpose(2,0,1)],-1)
    lengths=[np.linalg.norm(np.diff(patch,axis=k),axis=-1) for k in (0,1)]
    row,col=np.minimum(uv.astype(int),np.array([54,11])[:,None,None])
    ok=np.ones(row.shape,bool)
    for l in [lengths[0][row,col],lengths[0][row,col+1],lengths[1][row,col],lengths[1][row+1,col]]:
        ok&=(l>10)&(l<26)
    ok&=((q>=[0,0,a])&(q<[127,127,b-1])).all(-1)
    if not ok.any():raise ValueError('no eligible mesh samples')
    keys=[('324',s,z,y,x) for s in (0,1) for z in (z0,z0+1)]
    def read(key):
        try:
            return lab.get(key)
        except lab.HTTPError as e:
            if e.code==404 and key[1]==0:
                return None
            raise
    with ThreadPoolExecutor(4) as pool:
        parts=list(pool.map(read,keys[:2]))
    if any(chunk is None for chunk in parts):
        return dict(center=center,y=y,x=x,excluded='absent masked reference',
                    missing=[list(key) for key,chunk in zip(keys,parts) if chunk is None])
    with ThreadPoolExecutor(2) as pool:
        parts.extend(pool.map(read,keys[2:]))
    m=np.concatenate(parts[:2])
    raw=lab.convert('324',np.concatenate(parts[2:]))
    blank=m.copy()
    blank[a:b]=0
    rules={'direct':True,'edge8':c.edge_support(blank,a,b),'blocks':c.block_support(blank,a,b)}
    rules['tapered']=c.tapered_support(blank,a,b)
    if candidate is not None:
        rules['candidate']=candidate(blank,a,b)
    if comparison is not None:
        if candidate is None:
            raise ValueError('missing comparator')
        rules['boundary']=comparison(blank,a,b,raw[a:b]) if use_raw else comparison(blank,a,b)
    truth=c.sample(m,q)[ok]
    out=dict(center=center,y=y,x=x,n=len(truth),positives=int((truth>0).sum()))
    for name,gate in rules.items():
        blank[a:b]=raw[a:b]*gate
        before=m[a:b]
        after=blank[a:b]
        pred=c.sample(blank,q)[ok]
        out[name]=dict(exact=int(((truth>0)&(truth==pred)).sum()),miss=int(((truth>0)&(pred==0)).sum()),
            fill=int(((truth==0)&(pred>0)).sum()),mae=round(float(np.mean(abs(truth-pred),dtype=float)),6),
            voxel_fills=int(((before==0)&(after>0)).sum()),
            voxel_misses=int(((before>0)&(after==0)).sum()))
        if comparison is not None and name in ('candidate','boundary'):
            if name=='candidate':
                prior=pred.copy()
            else:
                out['lost_exact']=int(((truth>0)&(truth==prior)&(truth!=pred)).sum())
            # Horizontal stress test. Retain the same mesh points if still in bounds.
            if center in (398,410) and z0==88:
                offsets=out.setdefault('offsets',{})
                normal=np.cross(np.gradient(q,axis=0),np.gradient(q,axis=1))
                norm=np.linalg.norm(normal,axis=-1)
                normal/=np.maximum(norm[...,None],1e-12)
                for dx in (-4,-2,2,4,'normal-3','normal+3'):
                    if isinstance(dx,str):
                        shifted=q+normal*int(dx[-2:])
                        keep=ok & (norm>1e-12) & ((shifted>=[0,0,a])&(shifted<[127,127,b-1])).all(-1)
                    else:
                        shifted=q+[dx,0,0]
                        keep=ok & (shifted[...,0]>=0) & (shifted[...,0]<127)
                    pts=shifted[keep][None]
                    ref=c.sample(m,pts)
                    test=c.sample(blank,pts)
                    offsets.setdefault(str(dx),{})[name]=dict(
                        n=int(ref.size),positive=int((ref>0).sum()),
                        exact=int(((ref>0)&(ref==test)).sum()),
                        fill=int(((ref==0)&(test>0)).sum()))
    return out
def evaluate(group):
    z0,locations=groups[group]
    mesh=lab.mesh('324')
    rows=[run(mesh,*args,z0) for args in locations]
    scored=[r for r in rows if 'excluded' not in r]
    totals={k:sum(r[k] for r in scored) for k in ['n','positives']}
    for method in ['direct','edge8','blocks','tapered']:
        totals[method]={k:sum(r[method][k] for r in scored)
                        for k in ['exact','fill','miss','voxel_fills','voxel_misses']}
    return dict(group=group,z=[128*z0+a,128*z0+b],rows=rows,scored=len(scored),totals=totals)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--group',choices=[*groups,'all'],default='original')
    p.add_argument('--check',action='store_true',help='Compare with the published results')
    args=p.parse_args()
    for group in (groups if args.group=='all' else [args.group]):
        result=evaluate(group)
        print(json.dumps(result),flush=True)
        if args.check:
            from pathlib import Path
            expected=json.loads(Path(__file__).with_name('depth_expected.json').read_text())[group]
            if result!=expected:
                raise SystemExit('Result mismatch in '+group+' (check missing tiles and input versions)')
