"""Two new 256-slice gaps in w013. Score published samples after prediction."""
from reader28 import grid,fit_transfer,get,controls,sample_surface,concurrent,np,map8
def test(a,y,x,c):
    keys=[(s,z,y,x) for z in (37,38,39,41) for s in (0,1)]
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        d=dict(zip(keys,pool.map(get,keys)))
    if any(v is None for v in d.values()):raise ValueError('control missing')
    flank=[controls(d[0,z,y,x],d[1,z,y,x],c)[1] for z in (37,41)]
    raw=np.concatenate([d[1,z,y,x] for z in (38,39)])
    keep,v,ok,review=sample_surface(a,y,x,38,c,raw,d[0,37,y,x],d[0,41,y,x])
    truth=np.concatenate([d[0,z,y,x] for z in (38,39)])
    q=(a[keep]-[128*x,128*y,128*38])[:,::-1]
    idx=np.floor(q).astype(int)
    t=q-idx
    def interp(data):
        return sum(data[tuple((idx+delta).T)]*np.where(delta,t,1-t).prod(1) for delta in np.ndindex(2,2,2))
    target=interp(truth)
    direct=interp(map8(raw,c))
    np.testing.assert_allclose(direct,review)
    print(y,x,'flank',np.round(flank,4),'accepted',ok.sum(),len(v),'positive withheld',((~ok)&(target>0)).sum())
    for name,est in [('blank',np.zeros_like(v)),('direct',direct),('guarded',np.where(ok,v,0))]:
        err=abs(est-target)
        print(name,'MAE all, accepted, p95 accepted',np.round([err.mean(),err[ok].mean(),np.percentile(err[ok],95)],5),'spurious',((est>0)&(target==0)).sum(),flush=True)
if __name__=='__main__':
    from recover26 import verify_metadata
    verify_metadata()
    a=grid().astype(float)
    c=fit_transfer(get((0,32,13,13)),get((1,32,13,13)))
    for y,x in [(18,12),(9,12)]:test(a,y,x,c)
