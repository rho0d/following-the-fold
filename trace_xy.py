"""Trace an alternative XY path on raw CT. Exports review coordinates only."""
import numpy as np
from metrics import Field
from repair import read_grid
from components import holes
from pathlib import Path
import csv,argparse

def section(g,m,z):
    seg=[]
    for y,x in np.ndindex(tuple(np.array(m.shape)-1)):
        for tri in [[(y,x),(y+1,x),(y+1,x+1)],[(y,x),(y,x+1),(y+1,x+1)]]:
            pts=[g[i].astype(float) for i in tri]
            cuts=[]
            for a,b in zip(pts,pts[1:]+pts[:1]):
                if min(a[2],b[2])<=z<max(a[2],b[2]):
                    cuts.append(a[:2]+(b[:2]-a[:2])*((z-a[2])/(b[2]-a[2])))
            if len(cuts)==2 and np.linalg.norm(cuts[1]-cuts[0])>1e-7:
                seg.append((np.array(cuts),any(m[i] for i in tri)))
    changed=[v for v,k in seg if k]
    if not changed:raise ValueError('No intersection')
    v=np.concatenate(changed)
    axis=int(np.argmax(np.ptp(v,axis=0)))
    lo,hi=int(np.ceil(v[:,axis].min())),int(np.ceil(v[:,axis].max()))-1
    if not 10<=hi-lo<=600:raise ValueError('Span outside limits')
    x=np.arange(lo-8,hi+9)
    y=np.full(len(x),np.nan)
    mask=(x>=lo)&(x<=hi)
    seen=np.zeros(len(x),bool)
    for s,k in seg:
        a,b=s[np.argsort(s[:,axis])]
        idx=(a[axis]<=x)&(x<b[axis])
        if not idx.any():continue
        if np.isfinite(y[idx]).any(): raise ValueError('Multiple crossings')
        y[idx]=a[1-axis]+(x[idx]-a[axis])*(b[1-axis]-a[1-axis])/(b[axis]-a[axis])
        seen[idx]=k
    if not np.isfinite(y).all() or np.max(abs(np.diff(y)))>2 or not np.array_equal(seen,mask):
        raise ValueError('Missing rim, steep or disconnected')
    p=np.empty((len(x),3))
    p[:,axis],p[:,1-axis],p[:,2]=x,y,z
    return p,1-axis,mask

def scores(strip,mask):
    profiles=np.lib.stride_tricks.sliding_window_view(np.clip(strip,20,180).astype(float),13,axis=1)
    def unit(v):
        v=v-v.mean(-1,keepdims=True)
        return v/np.maximum(1e-7,np.linalg.norm(v,axis=-1,keepdims=True))
    t=unit(profiles)
    ref=t[~mask,12].mean(0)
    if np.linalg.norm(ref)<.12: raise ValueError('Incoherent rim')
    return t@unit(ref)

def path(cost,mask):
    # States are displacement and last step. Include a final fixed rim.
    n,d=cost.shape
    s=np.arange(-1,2)
    offsets=np.arange(d)-12
    unary=cost+.001*offsets**2
    unary[~mask[:,None]&(offsets!=0)]=np.inf
    dp=np.full((d,3),np.inf)
    dp[12,1]=0
    history=[]
    for i in range(1,n):
        nxt=np.empty_like(dp)
        parent=np.empty_like(dp,dtype=int)
        for j,step in enumerate(s):
            c=np.roll(dp,step,axis=0)+.24*(s-step)**2
            if step:c[0 if step>0 else -1]=np.inf
            nxt[:,j]=unary[i]+.09*step**2+c.min(1)
            parent[:,j]=c.argmin(1)
        history.append(parent)
        dp=nxt
    if not np.isfinite(dp[12,1]):raise ValueError('No path')
    k,j=12,1
    shift=np.zeros(n,int)
    for i in range(n-1,0,-1):
        shift[i]=k-12
        k,j=k-s[j],history[i-1][k,j]
    return shift

def strip(p,axis):
    u=np.repeat(p[:,None],37,axis=1)
    u[:,:,axis]+=np.arange(-18,19)
    return u

def trace(p,axis,mask,sample):
    a=sample(strip(p,axis))
    if not np.isfinite(a).all(): raise ValueError('Missing CT')
    sc=scores(a,mask)
    shift=path(-sc,mask)
    q=p.copy()
    q[:,axis]+=shift
    return q,shift

def main(source,proposal,ct,uid,planes,out):
    src,_=read_grid(source)
    grid,_=read_grid(proposal)
    if src.shape!=grid.shape:raise ValueError('Grid mismatch')
    field=Field(ct)
    from repair import valid
    if not np.array_equal(src[valid(src)],grid[valid(src)]):raise ValueError('Changed source')
    boxes={i:(j,m) for i,j,m in holes(src) if m is not None}
    j,m=boxes[uid]
    if not valid(grid[j]).all(): raise ValueError('Component not filled')
    rows=[]
    for z in planes:
        p,axis,mask=section(grid[j],m,z)
        q,dx=trace(p,axis,mask,field.sample)
        rows.extend([z,*a[:2],*b[:2],int(k),int(v)] for a,b,k,v in zip(p,q,mask,dx))
    with Path(out).open('x',newline='') as dst:
        w=csv.writer(dst)
        w.writerow(['z','base_x','base_y','trace_x','trace_y','interior','shift_vox'])
        w.writerows(rows)
    print('Review only.',len(rows),'coordinates including fixed rim.')
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    for f in ['source','proposal','ct','output']:cli.add_argument(f)
    cli.add_argument('--only',type=int,required=True)
    cli.add_argument('--z',type=int,nargs='+',required=True)
    a=cli.parse_args()
    main(a.source,a.proposal,a.ct,a.only,a.z,a.output)
