"""Read-only sample fallback with two-sided support and explicit abstention."""
from w013 import grid,np,concurrent
from recover26 import get,fit_transfer
import csv
columns=[(9,11),(8,15),(17,16),(9,10)]
def map8(r,c):
    return np.rint(np.polyval(c,r)).clip(0,255).astype('u1')
def guarded_map(r,c):
    v=map8(r,c)
    return np.where(v>1,v,0)
def anchor(m,reverse=False):
    ids=np.flatnonzero((m>0).mean((1,2))>=.5)
    if not len(ids):raise ValueError('insufficient slice support')
    return m[ids[-1 if reverse else 0]]>0
def controls(m,r,c):
    ids=np.argwhere(m[1:-1:5,1:-1:5,1:-1:5]>0)*5+1
    if len(ids)<1000:raise ValueError('insufficient alignment evidence')
    scores=[np.abs(map8(r[tuple((ids+off-1).T)],c).astype(float)-m[tuple(ids.T)]).mean() for off in np.ndindex(3,3,3)]
    if np.argmin(scores)!=13 or scores[13]>1:raise ValueError('alignment')
    # Hide 64 slices. Only bordering observed slices may gate the prediction.
    gate=(m[31]>0)&(m[96]>0)
    truth=m[32:96]
    est=map8(r[32:96],c)
    bad=(truth==0)&(est>0)
    good=(truth>0)&(est>0)
    return [int(k.sum()) for k in (truth==0,bad,bad&gate&(est>1),good,good&gate&(est>1))],scores[13]
def sample_surface(a,y,x,start,c,raw,before,after):
    """Return eligibility, converted intensity and acceptance. Discard unaccepted values."""
    if raw.shape!=(256,128,128) or before.shape!=after.shape or before.shape!=(128,128,128):
        raise ValueError('expected two consecutive level-zero blocks and two flanks')
    # Limit to trilinear stencils wholly in confirmed missing chunks.
    b=a-[128*x,128*y,128*start]
    keep=((b>=0)&(b<[127,127,255])).all(2)
    q=b[keep][:,::-1]
    idx=np.floor(q).astype(int)
    t=q-idx
    gate=anchor(before,True)&anchor(after)
    vals=np.zeros(len(q))
    direct=np.zeros_like(vals)
    safe=np.ones(len(q),bool)
    for d in np.ndindex(2,2,2):
        z,i,j=(idx+d).T
        weights=np.where(d,t,1-t).prod(1)
        safe&=((gate[i,j]&(raw[z,i,j]>0))|(weights==0))
        direct+=weights*map8(raw[z,i,j],c)
        vals+=weights*guarded_map(raw[z,i,j],c)
    return keep,vals,safe,direct

def evaluate(a,y,x,c):
    keys=[(s,z,y,x) for z in range(32,37) for s in (0,1) if s==0 or z!=35]
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        data=dict(zip(keys,pool.map(get,keys)))
    m=[data[0,z,y,x] for z in range(32,37)]
    if m[1] is not None or m[2] is not None or any(m[k] is None for k in (0,3,4)):
        raise ValueError('masked coverage changed; inspect before proceeding')
    ct=[controls(m[z-32],data[1,z,y,x],c) for z in (32,36)]
    print(y,x,'alignment',np.round([v for _,v in ct],4),'zero,leaks before/after,positive before/after',np.sum([n for n,_ in ct],0),flush=True)
    raw=np.concatenate([data[1,z,y,x] for z in (33,34)])
    keep,vals,safe,direct=sample_surface(a,y,x,33,c,raw,m[0],m[4])
    print('eligible, positive, guarded positive',len(vals),(vals>0).sum(),(safe&(vals>0)).sum(),flush=True)
    return list(zip(*np.where(keep),[y]*len(vals),[x]*len(vals),[v if accepted else None for v,accepted in zip(vals,safe)],safe,direct))
if __name__=='__main__':
    from recover26 import verify_metadata
    verify_metadata()
    a=grid().astype(float)
    c=fit_transfer(get((0,32,13,13)),get((1,32,13,13)))
    records=[]
    for y,x in columns:records.extend(evaluate(a,y,x,c))
    with open('samples28.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('row col chunk_y chunk_x preview accepted original_for_review'.split())
        writer.writerows(records)
