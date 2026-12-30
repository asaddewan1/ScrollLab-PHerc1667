"""Local w011 research checks. No scan or mesh is modified."""
import numpy as np
from scipy.ndimage import maximum_filter
import review_crop as c
import full_depth as f
import json
from pathlib import Path

extra={85:[(320,40,60),(332,39,60),(344,37,60),(374,32,59),(382,31,59),(434,23,59),(446,21,58),(468,18,57),(490,15,55),(502,14,54),(514,13,53)],
       88:[(374,33,59),(382,32,59),(398,30,59),(422,26,59),(434,24,59),(446,22,58),(468,19,57),(490,17,54),(502,15,54),(514,14,53),(526,12,51),(538,12,50),(550,11,48)]}

def rim(m,a,b):
    gate=c.tapered_support(m,a,b)
    if b-a!=128:
        return gate
    def votes(x):
        z,y,w=x.shape
        return (x>0).reshape(2,8,y//8,8,w//8,8).sum((1,3,5))>256
    left=votes(m[a-16:a])
    right=votes(m[b:b+16][::-1])
    def nearby(x):
        return maximum_filter(x,7,mode='constant',cval=0)
    for (outer,near),far,side in [(left,right,gate),(right,left,gate[::-1])]:
        extend=outer & near & nearby(outer & ~near) & nearby(far.all(0))
        side[8:16] |= side[:8] & extend.repeat(8,0).repeat(8,1)
    return gate

def evaluate(extra_only=False):
    mesh=c.lab.mesh('324')
    cases=[('stress',z,keys) for z,keys in extra.items()] if extra_only else [
        (name,z,keys) for name,(z,keys) in f.groups.items()]
    for group,z,keys in cases:
        for key in keys:
            if extra_only:
                center,y,x=key
                # Avoid fetching further tiles for missing references.
                try:
                    c.lab.get(('324',0,z,y,x))
                except c.lab.HTTPError as e:
                    if e.code!=404:
                        raise
                    yield dict(group=group,z0=z,center=center,y=y,x=x,excluded='absent masked reference')
                    continue
            out=f.run(mesh,*key,z,candidate=rim)
            yield dict(group=group,z0=z,**out)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stress',action='store_true',help='Use the additional locations only')
    args=p.parse_args()
    for row in evaluate(args.stress):
        print(json.dumps(row),flush=True)
