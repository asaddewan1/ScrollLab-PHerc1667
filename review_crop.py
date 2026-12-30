"""Build a local w011 3C review crop. No writes to any input volume or store."""
from pathlib import Path
import argparse, json
import numpy as np
from PIL import Image,ImageDraw
from scipy.ndimage import map_coordinates
import mesh_overlay as lab

ORIGIN=np.array([7552,3968,11008])
INNER=np.array([2688,3968,11008])
A,B=124,252
NAMES=['Published','Direct gap preview','Guarded gap preview','Review only','Mesh location']
def dump(path,data):
    path.write_text(json.dumps(data,indent=2),encoding='utf8')

def edge_support(masked, start, end):
    """Keep bilateral support and extend each stable flank by at most eight planes."""
    if masked.ndim != 3 or not (16 <= start < end <= len(masked)-16):
        raise ValueError("need a nonempty slab with two full flanks")
    both = lab.support(masked,start,end)
    accept = np.broadcast_to(both,(end-start,*both.shape)).copy()
    depth = min(8,(end-start)//2)
    if depth:
        accept[:depth] |= (masked[start-16:start]>0).sum(0)>=12
        accept[-depth:] |= (masked[end:end+16]>0).sum(0)>=12
    return accept

def block_support(masked,start,end,*,taper=False):
    """Predict w011 support from four exterior slabs, never from target values."""
    from scipy.ndimage import maximum_filter, minimum_filter
    if masked.ndim!=3 or not 16<=start<end<=len(masked)-16:
        raise ValueError('need two complete flanks')
    height,width=masked.shape[1:]
    if height%8 or width%8 or (end-start)%8:
        raise ValueError('use complete eight-voxel cells')
    def votes(slab):
        cells=slab.reshape(2,8,height//8,8,width//8,8)
        return np.count_nonzero(cells>0,axis=(1,3,5))>256
    left=votes(masked[start-16:start])
    right=votes(masked[end:end+16])[::-1]
    # Index 1 is the cell immediately next to the missing band on either side.
    inside=left.all(0)&right.all(0)
    out=np.broadcast_to(inside,((end-start)//8,*inside.shape)).copy()
    if len(out)>1:
        for near,far,border in [(left,right,out[0]),(right,left,out[-1])]:
            stable=near.all(0)
            # Shift the centered window inward at a crop edge. Never
            # count an edge cell twice or wrap to the other side.
            straight=np.zeros_like(stable)
            for axis in (0,1):
                line=np.moveaxis(stable,axis,0)
                if len(line)>=3:
                    runs=line[:-2]&line[1:-1]&line[2:]
                    dest=np.moveaxis(straight,axis,0)
                    dest[1:-1] |= runs
                    dest[0] |= runs[0]
                    dest[-1] |= runs[-1]
            across=maximum_filter(far[1],3,mode='constant',cval=0)
            border |= stable & (straight | across)
    if taper and end-start==128:
        for near,far,side in [(left,right,out),(right,left,out[::-1])]:
            # A broad stable patch may extend into the next two depth cells.
            # Clip neighborhoods at the crop boundary. No wraparound.
            interior=minimum_filter(near.all(0),7,mode='nearest')
            for depth,radius in [(1,6),(2,4)]:
                opposite=maximum_filter(far.all(0),2*radius+1,mode='constant',cval=0)
                side[depth] |= interior & opposite & side[depth-1]
    return out.repeat(8,0).repeat(8,1).repeat(8,2)

def tapered_support(masked,start,end):
    return block_support(masked,start,end,taper=True)

def volumes(inner=False, legacy=False, edge8=False, taper=False):
    pairs=[]
    for y in ((31,32,33) if inner else (31,32)):
        tiles=[lab.blocks('324',y,x) for x in ((21,22) if inner else (59,))]
        pairs.append([np.concatenate(col,axis=2) for col in zip(*tiles)])
    m,raw=[np.concatenate(pair,axis=1) for pair in zip(*pairs)]
    v=lab.convert('324',raw)
    lab.check(m,v,A,B)
    if m[A:B].any():raise ValueError('expected a blank slab')
    d=m.copy()
    d[A:B]=v[A:B]
    g=d.copy()
    rule=lab.support if legacy else edge_support if edge8 else tapered_support if taper else block_support
    g[A:B]*=rule(m,A,B)
    return m,d,g

def surface(inner=False):
    # Original full mesh rows 856..868 inclusive. Columns 378..386.
    mesh=lab.mesh('324')
    patch=(mesh[23:39,20948:20957] if inner else mesh[6:19,378:387]).astype(float)-(INNER if inner else ORIGIN)
    for axis in [0,1]:
        lengths=np.linalg.norm(np.diff(patch,axis=axis),axis=-1)
        if not np.all((lengths>10)&(lengths<26)):raise ValueError('mesh discontinuity')
    uv=np.indices(((len(patch)-1)*20+1,161))/20
    p=np.stack([map_coordinates(a,uv,order=1) for a in patch.transpose(2,0,1)],-1)
    n=np.cross(np.gradient(p,axis=0),np.gradient(p,axis=1))
    n/=np.linalg.norm(n,axis=-1,keepdims=True)
    if not np.all((p>=5)&(p<([251,379,379] if inner else [123,251,379]))):raise ValueError('outside crop')
    return p,n

def sample(vol,p):
    return map_coordinates(vol,p[...,::-1].transpose(2,0,1),order=1,output=np.float32)

def seam(p,d,bound):
    # Compare the closest same-column samples with complete interpolation
    # support on opposite sides, skipping mixed stencils at the boundary.
    z=p[...,2]
    if not np.all(np.diff(z,axis=0)<0):raise ValueError('nonmonotone')
    j=np.arange(z.shape[1])
    top=(z>=bound).sum(axis=0)-1
    bottom=(z>bound-1).sum(axis=0)
    if top.min()<1 or bottom.max()>=len(z)-1:raise ValueError('incomplete seam')
    a,b=d[top,j],d[bottom,j]
    valid=(a>0)&(b>0)
    def corr(shift):
        k=valid&np.roll(valid,shift)
        if k.sum()<25:return None
        x,y=a[k],np.roll(b,shift)[k]
        if min(x.std(),y.std())==0:return None
        return round(float(np.corrcoef(x,y)[0,1]),4)
    controls=[corr(i) for i in range(20,len(j)-19)]
    controls=[x for x in controls if x is not None]
    return dict(pairs=int(valid.sum()),corr=corr(0),shift_median=float(np.median(controls)) if controls else None)

def panel(path,groups,w,h):
    canvas=Image.new('RGB',(len(groups[0])*(w+10)+10,len(groups)*(h+34)+10),'#112237')
    draw=ImageDraw.Draw(canvas)
    for i,row in enumerate(groups):
        for j,(name,im) in enumerate(row):
            x,y=10+j*(w+10),10+i*(h+34)
            draw.text((x,y),name,fill='white',font_size=14)
            canvas.paste(im.resize((w,h),Image.Resampling.NEAREST),(x,y+22))
    canvas.save(path)

def gray(a):
    return Image.fromarray(np.clip((a.astype(float)-20)*3,0,255).astype('u1')).convert('RGB')

def render(out,m,d,g,p,n):
    mask=np.zeros_like(m)
    mask[tuple(np.rint(p).astype(int)[...,::-1].transpose(2,0,1))]=255
    rows=[]
    metrics={}
    flags=[]
    samples={}
    for offset in (-4,0,4):
        q=p+offset*n
        maps=[sample(vol,q) for vol in (m,d,g)]
        direct,filtered=maps[1:]
        # Never silently turn withheld CT signal into a measured surface zero.
        samples[f'direct_{offset}']=direct
        samples[f'filtered_{offset}']=np.where(direct>filtered,np.nan,filtered)
        rgb=np.array(gray(filtered))
        rgb[(direct>filtered)&(filtered>0)]=[255,175,40]
        rgb[(direct>0)&(filtered==0)]=[195,75,205]
        flags.append((f'Offset {offset}',Image.fromarray(rgb)))
        metrics[offset]={int(z+ORIGIN[2]):seam(q,maps[1],z) for z in (A,B)}
        edge=np.abs(q[...,2,None]-[A,B]).min(-1)<.6
        marks=gray(maps[1])
        marks_arr=np.array(marks)
        marks_arr[edge]=[255,144,0]
        rows.append([(f'{name}  offset {offset}',gray(a)) for name,a in zip(NAMES,maps)]+[('Gap limits',Image.fromarray(marks_arr))])
    panel(out/'uncertainty.png',[flags],242,round(len(p)*1.5))
    np.savez_compressed(out/'samples.npz',**samples)
    panel(out/'surfaces.png',rows,242,round(len(p)*1.5))
    xy=[]
    for z in (A-1,A,A+64,B-1,B):
        marked=np.array(gray(d[z]))
        marked[mask[z]>0]=[255,120,0]
        xy.append([(f'{label}  Z {z+ORIGIN[2]}',gray(a[z])) for label,a in zip(NAMES,(m,d,g))]+[('Mesh samples',Image.fromarray(marked))])
    panel(out/'sections.png',xy,208,round(208*d.shape[1]/d.shape[2]))
    dump(out/'checks.json',metrics)
    return mask

def export(out,arrays,store=None):
    import zarr
    root=out/'w011.zarr'
    group=zarr.open_group(str(root),mode='w-',zarr_format=2)
    data=group.create_array('0',shape=(len(arrays),*arrays[0].shape),dtype='u1',
                            chunks=(1,128,128,128),compressors=None)
    group.attrs['multiscales']=[dict(version='0.4',axes=[dict(name='c',type='channel')]+
        [dict(name=i,type='space',unit='micrometer') for i in 'zyx'],
        datasets=[dict(path='0',coordinateTransformations=[dict(type='scale',scale=[1,3.24,3.24,3.24])])])]
    group.attrs['omero']=dict(channels=[dict(label=name) for name in NAMES])
    for k,a in enumerate(arrays):
        data[k]=a
    check=zarr.open_array(str(root/'0'),mode='r')
    for k,a in enumerate(arrays):
        if not np.array_equal(check[k],a):raise IOError('channel mismatch')
    entry=dict(location=root.name,tags=[],channels=NAMES)
    dump(out/'volume-entry.json',entry)
    if store:
        store=store.resolve(strict=True)
        if store.suffix!='.vcobj' or not store.is_file():raise ValueError('supply a local VC3D store')
        with store.open('rb') as f:
            if f.read(16)!=b'SQLite format 3\x00':raise ValueError('expected SQLite header')
        routes={k:None for k in ('surface','fiber','point_collection','umbilicus','volume_transform')}
        dump(out/'review.vcproj',dict(format='vcproj',version=1,name='w011 local coordinates',
             stores=[dict(id='review',location=store.as_posix(),read_only=True)],
             selections=routes,volumes=[entry],normal_grids=[],lasagna_datasets=[],view={}))
    dump(out/'origin.json',dict(xyz=(INNER if arrays[0].shape[2]==256 else ORIGIN).tolist(),scan='20231107190228',mesh=lab.root+lab.paths['324'],
         volumes=lab.urls('324'),gap=[11132,11260],channels=NAMES))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--store',type=Path,help='Existing empty VC3D store dedicated to this local crop')
    p.add_argument('--images-only',action='store_true')
    p.add_argument('--inner',action='store_true')
    modes=p.add_mutually_exclusive_group()
    modes.add_argument('--legacy',action='store_true',help='Use the original bilateral filter')
    modes.add_argument('--edge8',action='store_true',help='Use the prior voxel-wise edge rule')
    modes.add_argument('--taper',action='store_true',help='Extend stable mask regions for a 128-plane gap')
    args=p.parse_args()
    if args.store and args.images_only:p.error('store requires volume export')
    args.out.mkdir(exist_ok=False)
    m,d,g=volumes(args.inner,args.legacy,args.edge8,args.taper)
    dump(args.out/'filter.json',dict(mode='bilateral' if args.legacy else 'edge8' if args.edge8 else 'taper' if args.taper else 'blocks'))
    mask=render(args.out,m,d,g,*surface(args.inner))
    if not args.images_only:export(args.out,[m,d,g,np.uint8(d!=g)*255,mask],args.store)
if __name__=='__main__':main()
