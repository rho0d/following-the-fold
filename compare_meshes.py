"""Replay natural gap selection and all three methods. Requires compiled native solver."""
from components import holes
from repair import valid,predict,read_grid
from scipy.ndimage import label,binary_dilation
from scipy.spatial import cKDTree
from reference import checked
import numpy as np, csv,sys
from pathlib import Path
METHODS=('native','plate','directional')
OUT=Path(__file__).resolve().parent/'benchmark'
def cohort():
    for p in sorted((Path(sys.argv[1])/'alternate').glob('*.tifxyz'),key=lambda p:p.stem):
        yield p.stem,read_grid(p)[0]
def triangles(t):
    grid=t.astype('float64')
    ok=valid(grid)
    yy,xx=np.nonzero(ok)
    tree=cKDTree(grid[ok])
    def distances(pts):
        # Search the one-ring of the six closest mesh vertices. Only interior
        # projections qualify. No extrapolation across boundaries or missing nodes.
        _,ids=tree.query(pts,k=6)
        v,u=yy[ids],xx[ids]
        r=(v[:,:,None]+np.array([0,-1,0,-1])).clip(0,len(t)-2).reshape(len(pts),-1)
        c=(u[:,:,None]+np.array([0,0,-1,-1])).clip(0,t.shape[1]-2).reshape(len(pts),-1)
        a,b,d,e=grid[r,c],grid[r+1,c],grid[r,c+1],grid[r+1,c+1]
        def dot(x,y): return (x*y).sum(-1)
        def one(a,b,c):
            p,q,h=b-a,c-a,pts[:,None]-a
            pp,pq,qq=dot(p,p),dot(p,q),dot(q,q)
            det=pp*qq-pq*pq
            safe=np.maximum(det,1e-12)
            i=(dot(h,p)*qq-dot(h,q)*pq)/safe
            j=(dot(h,q)*pp-dot(h,p)*pq)/safe
            keep=valid(a)&valid(b)&valid(c)&(det>1e-9)&(i>=-1e-6)&(j>=-1e-6)&(i+j<=1.000001)
            dist=np.linalg.norm(h-i[:,:,None]*p-j[:,:,None]*q,axis=-1)
            return np.where(keep,dist,np.inf)
        both=np.minimum(one(a,b,e),one(a,d,e))
        best=both.argmin(1)
        it=np.arange(len(pts))
        return both[it,best],np.column_stack([r[it,best],c[it,best]])
    return distances

def pick(g,rng):
    options=[(uid,j,m) for uid,j,m in holes(g) if m is not None]
    n=len(options)
    if n>12: options=[options[i] for i in sorted(rng.choice(n,12,replace=False))]
    return n,options

def match(rim,probe,alt):
    v,project,lo,hi=alt
    if np.mean(((rim>=lo-3)&(rim<=hi+3)).all(1))<.90: return
    dist,ij=project(rim)
    close=dist<=3
    frac=close.mean()
    if frac<.90: return
    q=ij[close]
    low=np.maximum(q.min(0)-3,0)
    high=np.minimum(q.max(0)+5,v.shape)
    if (high-low>100).any(): return
    labs,_=label(v[low[0]:high[0],low[1]:high[1]])
    ids=labs[tuple((q-low).T)]
    if len(np.unique(ids))!=1 or not ids[0]: return
    def score(grid):
        delta,xy=project(grid)
        inside=((xy>=low)&(xy<high)).all(1)&np.isfinite(delta)
        inside[inside]=labs[tuple((xy[inside]-low).T)]==ids[0]
        return np.where(inside,delta,np.nan)
    if np.isfinite(score(probe)).mean()<.9: return
    return frac,float(np.median(dist)),score

def compare(donor,g,uid,j,m,models):
    a=g[j]
    rim=a[binary_dilation(m,np.ones((3,3)),iterations=2)&~m].astype(float)
    probe=predict(a,m,'harmonic')
    matches=[]
    for k,d in models.items():
        if k==donor: continue
        result=match(rim,probe,d)
        if result:
            f,med,score=result
            matches.append((-f,med,k,score))
    out=dict(donor=donor,component=uid,row=j[0].start,col=j[1].start,n=m.sum(),alternates=len(matches),
             reference='',rim_fraction='',rim_median='',common=0,status='no_match')
    for k in METHODS: out[k+'_um']=''
    if not matches: return out
    f,med,k,score=min(matches,key=lambda z:z[:3])
    ds=np.stack([score(checked(a,m,kind)[0]) for kind in METHODS])
    ok=np.isfinite(ds).all(0)
    out.update(reference=k,rim_fraction=-f,rim_median=med,common=int(ok.sum()),status='partial')
    if ok.mean()<.90: return out
    for kind,val in zip(METHODS,ds[:,ok].mean(1)): out[kind+'_um']=val*9.362
    out.update(status='matched')
    return out

def summarize(log):
    for name,select in [('all',lambda x:True),('larger',lambda x:int(x['n'])>4),('no_inp_name',lambda x:'inp' not in x['donor'])]:
        b=[x for x in log if x['status']=='matched' and select(x)]
        if not b: continue
        ds=sorted(set(x['donor'] for x in b))
        vals=np.array([[float(x[k+'_um']) for k in METHODS] for x in b])
        avg=np.stack([vals[[x['donor']==d for x in b]].mean(0) for d in ds])
        print(name,len(b),len(ds),'point-to-surface mean by hole',vals.mean(0),'by donor',avg.mean(0),
              'wins',int((vals[:,2]<vals[:,0]).sum()),'max penalty',float((vals[:,2]-vals[:,0]).max()))

def main():
    library=dict(cohort())
    models={}
    for k,t in library.items():
        v=valid(t)
        models[k]=(v,triangles(t),t[v].min(0),t[v].max(0))
    rng=np.random.default_rng(7911)
    log=[]
    total=0
    for d,g in library.items():
        n,cases=pick(g,rng)
        total+=n
        for uid,j,m in cases:

            log.append(compare(d,g,uid,j,m,models))
    print('eligible',total,'sampled',len(log),'donors',len(library))
    summarize(log)
    path=OUT/'genuine.csv'
    if path.exists():
        with path.open() as f: orig=list(csv.DictReader(f))
        assert len(log)==len(orig)
        for a,b in zip(log,orig):
            for k,v in a.items():
                if isinstance(v,str): assert v==b[k]
                else: np.testing.assert_allclose(float(v),float(b[k]),atol=1.e-3)
        print('Matched',len(log))

if __name__=='__main__':main()
