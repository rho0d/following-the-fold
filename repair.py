"""Local tifxyz repair. Only XYZ surface positions are estimated. Never fills CT values."""
from pathlib import Path
import json
from functools import lru_cache
import numpy as np
from PIL import Image
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.ndimage import binary_dilation

def read_grid(path):
    path=Path(path)
    meta=json.loads((path/'meta.json').read_text())
    if meta['format']!='tifxyz': raise ValueError("Expected tifxyz")
    data=[]
    for ax in 'xyz':
        with Image.open(path/(ax+'.tif')) as im:
            if im.mode!='F' or im.width*im.height>12_000_000: raise ValueError("Expected small float32 grid")
            data.append(np.asarray(im))
    return np.stack(data,-1),meta

def valid(a):
    return np.isfinite(a).all(axis=-1) & (a>=0).all(axis=-1)

def stencil(metric=(1.,0.,1.)):
    xx,xy,yy=metric
    return np.array([[xy/2,yy,-xy/2],[xx,-2*(xx+yy),xx],[-xy/2,yy,xy/2]])

@lru_cache(maxsize=48)
def system(shape,raw,kind,metric):
    # Centered Laplacian on the interior. For fourth order, minimize its
    # squared norm over ALL stencils that touch the gap (two rings required).
    h,w=shape
    m=np.frombuffer(raw,dtype=bool).reshape(shape)
    b=1 if kind=='harmonic' else 2
    if m[:b].any() or m[-b:].any() or m[:,:b].any() or m[:,-b:].any():
        raise ValueError("Incomplete boundary")
    idx=np.flatnonzero(m)
    centers=idx if b==1 else np.flatnonzero(binary_dilation(m,np.ones((3,3))))
    offsets=np.array([-w-1,-w,-w+1,-1,0,1,w-1,w,w+1])
    L=coo_matrix((np.tile(stencil(metric).ravel(),len(centers)),
                 (np.repeat(np.arange(len(centers)),9),(centers[:,None]+offsets).ravel())),
                 shape=(len(centers),h*w)).tocsr()
    L.eliminate_zeros()
    eq=L if b==1 else L[:,idx].T @ L
    return splu(eq[:,idx].tocsc()),eq

def direction(g,m):
    # Rim-only second differences. The least bent direction receives more
    # weight. A regularized eigengap limits anisotropy in noisy regions.
    a=g[1:-1,2:]+g[1:-1,:-2]-2*g[1:-1,1:-1]
    b=g[2:,1:-1]+g[:-2,1:-1]-2*g[1:-1,1:-1]
    c=(g[2:,2:]-g[:-2,2:]-g[2:,:-2]+g[:-2,:-2])/4
    good=~binary_dilation(m,np.ones((3,3)))[1:-1,1:-1]
    if good.sum()<8: return (1.,0.,1.)
    v=np.stack([np.concatenate([a[good],c[good]]).ravel(),
                np.concatenate([c[good],b[good]]).ravel()])
    lam,V=np.linalg.eigh(v@v.T)
    factor=min(4.,np.sqrt((lam[1]+1e-7)/(lam[0]+1e-7)))
    A=np.eye(2)+(factor-1)*np.outer(V[:,0],V[:,0])
    return (float(A[0,0]),float(A[0,1]),float(A[1,1]))

def predict(grid,mask,kind):
    if kind not in ('harmonic','plate','directional'): raise ValueError(kind)
    if mask.dtype!=bool or grid.shape!=(*mask.shape,3) or not 0<mask.sum()<=2500:
        raise ValueError("Need a local gap of 1–2500 nodes")
    g=np.array(grid,dtype=np.float64,copy=True)
    g[mask]=0
    if not valid(g).all(): raise ValueError('Need an intact rim')
    center=g[~mask].mean(0)
    g[~mask]-=center
    metric=direction(g,mask) if kind=='directional' else (1.,0.,1.)
    lu,eq=system(mask.shape,mask.tobytes(),kind,metric)
    out=lu.solve(-(eq@g.reshape(-1,3)))+center
    if not valid(out).all(): raise ValueError('Out-of-bounds prediction')
    return out
