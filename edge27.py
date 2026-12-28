from reader28 import *
def run():
    c=fit_transfer(get((0,32,13,13)),get((1,32,13,13)))
    for y in [3,4]:
        m,r=[get((s,36,y,13)) for s in (0,1)]
        if m is None or r is None:raise ValueError('control unavailable')
        truth=m[32:96]
        pred=map8(r[32:96],c)
        gate=(m[31]>0)&(m[96]>0)
        print('Y',y,'highest slice coverage',round((m>0).mean((1,2)).max(),4))
        for label,v in [('direct',pred),('gate',np.where(gate&(pred>1),pred,0))]:
            print(label,'published zero, predicted positive there, published positive, retained positive',
                  (truth==0).sum(),((truth==0)&(v>0)).sum(),(truth>0).sum(),((truth>0)&(v>0)).sum())
        try:anchor(m)
        except ValueError:print('production coverage veto')
        try:print('alignment',controls(m,r,c)[1])
        except ValueError as e:print('production veto',e)
if __name__=='__main__':
    from recover26 import verify_metadata
    verify_metadata()
    run()
