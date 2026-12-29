"""Export scalar volumes and a crop-local tifxyz patch for vc_render_tifxyz."""
from pathlib import Path
import argparse, hashlib, json, os, subprocess, tempfile, zipfile
from contextlib import contextmanager
import zarr
import numpy as np
from PIL import Image
from review_crop import dump,surface,INNER,ORIGIN

# Only unpack known official portable builds into a new temporary directory.
BUNDLES = {
    'b2b153b64ec7933d4ec78cdc605c6b100be9a9fc55be09e1a6d6b0e1a32ce8f1': 'fef8429',
    '79002a7342ddea6a4a4109cd740a8db8afe1373eaed2cae121e0a8f862c67943': 'c1a4e2c',
}

@contextmanager
def portable(archive):
    with tempfile.TemporaryDirectory(prefix='scrolllab-vc-') as tmp:
        with archive.open('rb') as f:
            revision = BUNDLES.get(hashlib.file_digest(f, 'sha256').hexdigest())
            if not revision:
                raise ValueError('Unknown ZIP digest. Use the exact Win64 portable ZIP in README.')
            if os.name != 'nt':
                raise OSError('--windows-zip requires Windows')
            f.seek(0)
            with zipfile.ZipFile(f) as z:
                z.extractall(tmp)
        exe = Path(tmp)/f'VC3D-{revision}-2026-11-28-win64'/'bin'/'vc_render_tifxyz.exe'
        if not exe.is_file():
            raise FileNotFoundError(exe)
        yield exe

def launch(cmd,dst,name,timeout):
    def record(status):
        with (dst/'run.txt').open('a',encoding='utf8') as f:
            print(name,status,file=f)
    try:
        subprocess.run(cmd,check=True,timeout=timeout)
    except subprocess.TimeoutExpired as exc:
        record('timeout')
        raise RuntimeError(f'{name} exceeded {timeout}s. No preview accepted. '
                           'On Windows try the verified portable ZIP in a new crop folder.') from exc
    except subprocess.CalledProcessError as exc:
        record(f'failed {exc.returncode}')
        raise
    except OSError:
        record('launch failed')
        raise
    record('exited')

def build(folder,exe,timeout):
    src=zarr.open_array(str(folder/'w011.zarr'/'0'),mode='r')
    origin=np.array(json.loads((folder/'origin.json').read_text())['xyz'])
    if not any(np.array_equal(origin,item) for item in (INNER,ORIGIN)):
        raise ValueError('unknown crop')
    p,_=surface(np.array_equal(origin,INNER))
    dst=folder/'native'
    dst.mkdir()
    if exe:
        with exe.open('rb') as f:
            digest=hashlib.file_digest(f,'sha256').hexdigest()
        dump(dst/'renderer.json',dict(executable=exe.name,sha256=digest,timeout_seconds=timeout))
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
            log=dst/(name+'.log')
            launch([str(exe.resolve()),'-v',str(vol.resolve()),'-s',str(seg.resolve()),
                    '--scale','1','-g','0','-n','9','--cache-gb','1','--voxel-size','3.24',
                    '--voxel-unit','micrometer','--log-path',str(log.resolve()),
                    '--tif-output',str((dst/name).resolve())],dst,name,timeout)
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
    source=p.add_mutually_exclusive_group()
    source.add_argument('--windows-zip',type=Path,help='Run the hash-verified Win64 portable build from README')
    source.add_argument('--renderer',type=Path,help='Path to your trusted vc_render_tifxyz executable')
    p.add_argument('--timeout',type=int,default=60,help='Seconds per render, including process shutdown')
    a=p.parse_args()
    if a.timeout<1:p.error('timeout must be positive')
    if a.windows_zip:
        with portable(a.windows_zip) as exe:
            build(a.folder,exe,a.timeout)
    else:
        build(a.folder,a.renderer,a.timeout)

