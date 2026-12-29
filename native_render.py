"""Export scalar volumes and a crop-local tifxyz patch for vc_render_tifxyz."""
from pathlib import Path
import argparse,json,subprocess
import zarr
import numpy as np
from PIL import Image
from review_crop import dump,surface,INNER,ORIGIN

def build(folder,exe,timeout):
    src=zarr.open_array(str(folder/'w011.zarr'/'0'),mode='r')
    origin=np.array(json.loads((folder/'origin.json').read_text())['xyz'])
    if not any(np.array_equal(origin,item) for item in (INNER,ORIGIN)):
        raise ValueError('unknown crop')
    p,_=surface(np.array_equal(origin,INNER))
    dst=folder/'native'
    dst.mkdir()
    seg=dst/'w011.tifxyz'
    seg.mkdir()
    xyz=p[::20,::20].astype('<f4')
    for name,a in zip('xyz',xyz.transpose(2,0,1)):
        Image.fromarray(a).save(seg/(name+'.tif'))
    dump(seg/'meta.json',dict(format='tifxyz',type='seg',scale=[.05,.05],uuid='w011-local',
                              bbox=[xyz.min((0,1)).tolist(),xyz.max((0,1)).tolist()]))
    for k,name in enumerate(['published','direct','guarded']):
        vol=dst/(name+'.zarr')
        group=zarr.open_group(str(vol),mode='w-',zarr_format=2)
        a=group.create_array('0',shape=src.shape[1:],dtype='u1',chunks=(128,)*3,compressors=None,
                             chunk_key_encoding={'name':'v2','separator':'/'})
        a[:]=src[k]
        group.attrs['multiscales']=[dict(version='0.4',axes=[dict(name=i,type='space',unit='micrometer') for i in 'zyx'],
            datasets=[dict(path='0',coordinateTransformations=[dict(type='scale',scale=[3.24]*3)])])]
        if not np.array_equal(a[:],src[k]):raise IOError('scalar copy mismatch')
        if exe:
            status='exited'
            log=dst/(name+'.log')
            try:
                subprocess.run([str(exe.resolve()),'-v',str(vol.resolve()),'-s',str(seg.resolve()),
                    '--scale','1','-g','0','-n','9','--cache-gb','1','--voxel-size','3.24',
                    '--voxel-unit','micrometer','--log-path',str(log.resolve()),
                    '--tif-output',str((dst/name).resolve())],check=True,timeout=timeout)
            except subprocess.TimeoutExpired:
                if not log.is_file() or '(100%)' not in log.read_text(errors='replace'):raise
                status='timeout after 100 percent, inspect manually'
                print(name,status)
            with (dst/'run.txt').open('a') as f:f.write(name+' '+status+'\n')
    if exe:verify(dst,xyz.shape[:2])

def verify(dst,grid):
    # Offsets are aligned by the native renderer, not by the Python UV sampler.
    shape=tuple(i*20 for i in grid)
    for label in ('preview','added'):
        (dst/label).mkdir()
    rows=[]
    for i in range(9):
        filename=f'{i:02d}.tif'
        def read(name):
            with Image.open(dst/name/filename) as im:
                a=np.array(im)
            if a.shape!=shape or a.dtype!=np.uint8 or not np.any(a):
                raise ValueError('incomplete native TIFF '+name+'/'+filename)
            return a
        m,d,g=map(read,['published','direct','guarded'])
        if np.any(g<m) or np.any(d<g):raise ValueError('unexpected decrease')
        add=(m==0)&(g>0)
        preview=np.where(add,g,m)
        Image.fromarray(preview).save(dst/'preview'/filename)
        Image.fromarray(add.astype('u1')*255).save(dst/'added'/filename)
        copy=read('preview')
        if not np.array_equal(copy,preview) or not np.array_equal(copy!=m,add):
            raise ValueError('preview round trip mismatch')
        rows.append(dict(layer=i,original_positive=int((m>0).sum()),direct_added=int(((m==0)&(d>0)).sum()),
                         guarded_added=int(add.sum()),preserved_nonzero=int(((m>0)&(copy==m)).sum())))
    dump(dst/'counts.json',rows)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--renderer',type=Path,help='Path to your trusted vc_render_tifxyz executable')
    p.add_argument('--timeout',type=int,default=60,help='Seconds per render, including process shutdown')
    a=p.parse_args()
    if a.timeout<1:p.error('timeout must be positive')
    build(a.folder,a.renderer,a.timeout)

