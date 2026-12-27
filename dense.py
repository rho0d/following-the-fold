"""Stress-test the intervening patch. This is a veto only, not a sheet classifier."""
import numpy as np
from scipy.ndimage import map_coordinates,label
from metrics import normals

def between(v,m):
    u,w=np.mgrid[:4*(len(v)-1)+1,:4*(v.shape[1]-1)+1]
    rc=[u*.25,w*.25]
    interpolated=np.stack([map_coordinates(x,rc,order=1) for x in v.astype(float).transpose(2,0,1)],-1)
    inside=(map_coordinates(m.astype(float),rc,order=1)>0)&((u%4!=0)|(w%4!=0))
    pts=interpolated[inside][:,None]+normals(interpolated)[inside][:,None]*np.arange(-9,10)[None,:,None]
    return pts,inside

def veto(scores,inside):
    if not np.isfinite(scores).all() or not inside.any(): raise ValueError('Missing intermediate profile')
    near=scores[:,7:12].max(1).astype(float)
    far=scores[:,[0,1,2,3,4,14,15,16,17,18]].max(1).astype(float)
    rate=float(np.mean((near>=51)&(near>=far)))
    conflict=np.zeros_like(inside)
    conflict[inside]=(far>=51)&(far-near>=51)
    tags,n=label(conflict,np.ones((3,3)))
    largest=int(np.bincount(tags.ravel())[1:].max()) if n else 0
    return dict(between_n=int(inside.sum()),between_support=rate,largest_conflict=largest,
                dense_pass=int(rate>=.7 and largest<4))
