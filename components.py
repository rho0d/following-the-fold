from scipy.ndimage import label, find_objects
import numpy as np
from repair import valid

def holes(a):
    labels,n=label(~valid(a),np.ones((3,3)))
    for uid,box in enumerate(find_objects(labels),1):
        if any(s.start==0 or s.stop==mx for s,mx in zip(box,labels.shape)): continue
        if any(s.stop-s.start>15 or s.start<4 or s.stop+4>mx for s,mx in zip(box,labels.shape)):
            yield uid,box,None
            continue
        j=tuple(slice(t.start-4,t.stop+4) for t in box)
        ids=labels[j]
        yield uid,j,(ids==uid) if ((ids==0)|(ids==uid)).all() else None

def plausible(g,m,xyz):
    p=g.copy()
    p[m]=xyz
    known,changed=[],[]
    for axis in [0,1]:
        links=np.linalg.norm(np.diff(p,axis=axis),axis=-1)
        a=m.swapaxes(0,axis)
        touch=(a[:-1]|a[1:]).swapaxes(0,axis)
        known.extend(links[~touch])
        changed.extend(links[touch])
    ratio=np.asarray(changed)/max(np.median(known),1e-8)
    return bool((ratio>=.5).all() and (ratio<=1.5).all())
