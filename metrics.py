"""Small read-only OME-Zarr v2 sampler and local consistency tests."""
import numpy as np
import numcodecs
import json
from pathlib import Path
from functools import lru_cache
from scipy.ndimage import binary_dilation
numcodecs.blosc.set_nthreads(1)

class Field:
    def __init__(self,path):
        self.path=Path(path)
        s=json.loads((self.path/'.zattrs').read_text())['multiscales'][0]
        meta=json.loads((self.path/'0/.zarray').read_text())
        if [a['name'] for a in s['axes']]!=['z','y','x'] or s['datasets'][0]['path']!='0':
            raise ValueError('Expected level 0 in z,y,x order')
        if s['datasets'][0].get('coordinateTransformations')!=[{'scale':[1,1,1],'type':'scale'}]:
            raise ValueError('Only unit level-zero voxel coordinates are supported')
        if (meta['dtype']!='|u1' or meta['zarr_format']!=2 or meta['order']!='C'
            or meta.get('dimension_separator')!='/' or meta['filters'] is not None):
            raise ValueError('Expected C-order uint8, slash-separated Zarr v2 with no filters')
        self.dims=meta['shape']
        self.chunk=tuple(meta['chunks'])
        self.comp=meta.get('compressor')
        if self.chunk not in ((128,)*3,(192,)*3) or (self.comp and self.comp['id']!='blosc'):
            raise ValueError('Unsupported chunk size or compressor')

    @lru_cache(maxsize=12)
    def read(self,key):
        f=self.path/'0'/str(key[0])/str(key[1])/str(key[2])
        if f.stat().st_size>10_000_000: raise ValueError('Unexpected block')
        data=f.read_bytes()
        if self.comp:
            if int.from_bytes(data[4:8],'little')!=np.prod(self.chunk): raise ValueError('Bad block size')
            data=numcodecs.blosc.decompress(data)
        return np.frombuffer(data,dtype=np.uint8).reshape(self.chunk)

    def sample(self,xyz):
        p=xyz.reshape(-1,3)[:,::-1]
        if not np.isfinite(p).all() or np.any(p<0) or np.any(p>=np.array(self.dims)-1):
            raise ValueError('Outside volume')
        base=np.floor(p).astype(np.int32)
        frac=p-base
        offset=np.array(list(np.ndindex((2,2,2))),np.int32)
        loc=(base[:,None,:]+offset).reshape(-1,3)
        w=np.prod(np.where(offset,frac[:,None,:],1-frac[:,None,:]),axis=2)
        chunks,ids=np.unique(loc//self.chunk,axis=0,return_inverse=True)
        ids=ids.ravel()
        order=np.argsort(ids)
        boundaries=np.r_[0,np.bincount(ids).cumsum()]
        values=np.empty(len(loc),float)
        for i,key in enumerate(chunks):
            idx=order[boundaries[i]:boundaries[i+1]]
            values[idx]=self.read(tuple(key))[tuple((loc[idx]%self.chunk).T)]
        return (values.reshape(-1,8)*w).sum(1).reshape(xyz.shape[:-1])

def normals(g):
    dy,dx=np.gradient(g.astype(float),axis=(0,1))
    n=np.cross(dx,dy)
    norm=np.linalg.norm(n,axis=-1,keepdims=True)
    if (norm<1e-6).any(): raise ValueError('Degenerate normal')
    return n/norm
def points(g,m,origin):
    area=binary_dilation(m,np.ones((3,3)),iterations=2)
    u=g[area][:,None,:]+normals(g)[area][:,None,:]*np.arange(-13,14)[None,:,None]
    even=(np.indices(m.shape).sum(0)+sum(origin))%2==0
    return u,m[area],even[area]
def normalize(a):
    a=a-a.mean(-1,keepdims=True)
    return a/np.maximum(1e-10,np.linalg.norm(a,axis=-1,keepdims=True))

def screen(ct,surf,m,even):
    if not np.isfinite(ct).all() or not np.isfinite(surf).all(): raise ValueError('Missing data')
    ref=normalize(normalize(ct[~m&even,8:19]).mean(0))
    def adv(idx):
        a,b,c=[(normalize(ct[idx,t:t+11])@ref).mean() for t in [0,8,16]]
        return b-(a+c)/2
    rim=adv(~m&~even)
    mid=adv(m)
    near=surf[:,11:16].max(1)
    far=surf[:,[4,5,6,7,8,18,19,20,21,22]].max(1)
    supported=(near>=51)&(near>=far)
    r=supported[~m].mean()
    c=supported[m].mean()
    flag_ct=rim>.10 and mid>=.5*rim
    flag_m7=r>=.70 and c>=.70
    return dict(rim_adv=rim,proposal_adv=mid,rim_m7=r,proposal_m7=c,ct=int(flag_ct),m7=int(flag_m7),both=int(flag_ct and flag_m7))
