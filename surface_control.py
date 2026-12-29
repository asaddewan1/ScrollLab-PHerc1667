"""Replay two artificial gaps on each w011 surface. No VC3D install required."""
import argparse, json
import numpy as np
import review_crop as crop

def evaluate(masked, source, points, start, end):
    if not (16 <= start < end <= len(masked)-16):
        raise ValueError("missing support")
    if not (end+16 <= crop.A or start-16 >= crop.B):
        raise ValueError("control or its context overlaps the real gap")
    target = crop.sample(masked, points)
    valid = (points[...,2] >= start) & (points[...,2] < end-1)
    if not valid.any():
        raise ValueError("no complete interpolation footprints")
    blank = masked.copy()
    blank[start:end] = 0
    if crop.sample(blank, points)[valid].any():
        raise ValueError("reference leak")
    support = crop.lab.support(blank, start, end)
    edge = crop.edge_support(blank,start,end)
    truth = target[valid]
    result = dict(samples=int(valid.sum()), positives=int((truth>0).sum()))
    for name,gate in [('direct',True), ('guarded',support), ('edge8',edge)]:
        blank[start:end] = source[start:end]*gate
        estimate = crop.sample(blank,points)[valid]
        result[name] = dict(exact_positive=int(((truth>0)&(truth==estimate)).sum()),
            missed=int(((truth>0)&(estimate==0)).sum()),
            filled_zero=int(((truth==0)&(estimate>0)).sum()),
            changed_positive=int(((truth>0)&(estimate>0)&(truth!=estimate)).sum()),
            mae=round(float(np.abs(truth-estimate).mean(dtype=np.float64)),5))
    return result

def run(inner):
    masked, source = [], []
    for y in ((31,32,33) if inner else (31,32)):
        tiles=[crop.lab.blocks('324',y,x) for x in ((21,22) if inner else (59,))]
        m,v=[np.concatenate(pair,axis=2) for pair in zip(*tiles)]
        masked.append(m)
        source.append(crop.lab.convert('324',v))
    m,v=np.concatenate(masked,axis=1),np.concatenate(source,axis=1)
    p,n=crop.surface(inner)
    for a,b in [(60,108),(268,316)]:
        for offset in [0,-4,4]:
            stats=evaluate(m,v,p+offset*n,a,b)
            print(json.dumps(dict(crop='inner' if inner else 'outer',offset=offset,
                z=[a+11008,b+11008],**stats),sort_keys=True))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outer-only',action='store_true',help='Fetch just the outer crop')
    args=parser.parse_args()
    for inner in ([False] if args.outer_only else [False,True]):
        run(inner)
