"""Verify benchmark totals and pixel invariants using fresh local outputs."""
from pathlib import Path
from PIL import Image
import numpy as np
import json,sys

expected={'324':(2356294,3935162,2291219,27937,902647,1882789,649,648,464,82),
          '791':(160317,25005507,0,0,40462,0,2096,2094,2071,2094)}
def scores(folder):
    result=json.loads((folder/'scores.json').read_text())
    rows=result['rows']
    def total(key,sub=None):
        return sum(r[key][sub] if sub else r[key] for r in rows)
    values=(total('zeros'),total('positives'),total('direct','fills'),total('guard','fills'),
            total('guard','missed'),total('refined','missed'),
            *(total('gap',name) for name in ('vertices','direct','guard','refined')))
    if (values!=expected[result['scan']] or total('refined','fills') or total('direct','missed')
        or any(total(n,'wrong_positive') for n in ['guard','direct','refined'])):
        raise ValueError(f'Unexpected results in {folder}: {values}')
    print(folder,'matches reference',values)

def layers(folder):
    base=folder/'native'
    log=base/'run.txt'
    expected_runs=[name+' exited' for name in ('published','direct','guarded')]
    if not log.is_file() or log.read_text().splitlines()!=expected_runs:
        raise ValueError(f'{folder}: clean exit required for all three renders. Inspect native/run.txt')
    def read(sub,i):
        with Image.open(base/sub/f'{i:02d}.tif') as im:
            return np.array(im)
    totals=np.zeros(3,dtype='i8')
    for i in range(9):
        m,d,g,p,added=[read(n,i) for n in ('published','direct','guarded','preview','added')]
        if any(a.shape!=m.shape or a.dtype!=np.uint8 for a in (m,d,g,p,added)):
            raise ValueError('inconsistent TIFFs')
        want=(m==0)&(g>0)
        if (np.any(d<g) or np.any(g<m) or not np.array_equal(added,want*255)
            or not np.array_equal(p,np.where(want,g,m))):
            raise ValueError(f'pixel check failed for layer {i}')
        totals+=[(m>0).sum(),((m==0)&(d>0)).sum(),want.sum()]
    print(folder,'original positives, direct additions, guarded additions',totals.tolist())
if __name__=='__main__':
    if len(sys.argv)<2:raise SystemExit('Pass one or more benchmark or rendered directories')
    for item in sys.argv[1:]:
        f=Path(item)
        if (f/'scores.json').is_file():scores(f)
        else:layers(f)
