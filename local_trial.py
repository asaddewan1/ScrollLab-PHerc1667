"""Reproduce a local w011 redraw hypothesis. No mesh edits or export."""
from pathlib import Path
import argparse,json
import numpy as np
import review_crop as c
from PIL import ImageDraw

def redraw(p):
    # Smooth compact window in global Z. Only X changes.
    z=p[...,2]+c.INNER[2]
    w=np.clip((z-11196)/48,-1,1)
    trial=p.copy()
    trial[...,0]+=14*(1-w*w)**2
    return trial

def compare(out):
    out.mkdir(exist_ok=False)
    p,_=c.surface(True)
    trial=redraw(p)
    m,d,g=c.volumes(True,taper=True)
    if not np.all((trial>=0)&(trial<np.array(d.shape[::-1])-1)):
        raise ValueError('outside volume')
    maps=[c.sample(v,q) for v,q in [(m,p),(d,p),(d,trial),(g,trial)]]
    c.panel(out/'paired_surface.png',[[ (name,c.gray(a)) for name,a in zip(
        ['Published on mesh','Direct on mesh','Direct on trial','Taper on trial'],maps)]],242,452)
    rows=[]
    stats={}
    for global_z in [11131,11132,11172,11196,11220,11259,11260]:
        z=global_z-int(c.INNER[2])
        def trace(q):
            if not np.all(np.diff(q[...,2],axis=0)<0):
                raise ValueError('nonmonotone')
            return np.array([[np.interp(z,col[::-1,2],col[::-1,k]) for k in (0,1)]
                             for col in q.transpose(1,0,2)])
        lines=[trace(q) for q in (p,trial)]
        def section(a,line=None,color='orange'):
            im=c.gray(a[z])
            if line is not None:
                ImageDraw.Draw(im).line([tuple(pt) for pt in line],fill=color,width=1)
            return im
        rows.append([(f'Published {global_z}',section(m)),('Direct CT',section(d)),
                     ('Mesh',section(d,lines[0])),('Local trial',section(d,lines[1],'cyan'))])
        def signal(line,dx=0):
            xy=line+[dx,0]
            xyz=np.column_stack([xy,np.full(len(line),z)])
            return c.sample(d,xyz[None])[0]
        base,alt=map(signal,lines)
        stats[global_z]=dict(mesh=float(base.mean()),trial=float(alt.mean()),
            brighter=int((alt>base).sum()),dimmer=int((alt<base).sum()),
            anchors=[round(float(signal(lines[0],dx).mean()),2) for dx in [-14,0,14]])
    c.panel(out/'paired_xy.png',rows,256,384)
    c.dump(out/'trial.json',stats)
    return stats

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    print(json.dumps(compare(parser.parse_args().output)))
