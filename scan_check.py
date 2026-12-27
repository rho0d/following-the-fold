"""Re-evaluate directional and traced sections with the second acquisition."""
from trace_xy import section,trace,strip,scores
from components import holes
from repair import predict,read_grid
from metrics import Field,normalize
from scipy.spatial.distance import cdist
from pathlib import Path
import numpy as np,csv,json,sys
from reference import checked
def registration(folder):
    reg=json.loads((Path(folder)/'transform.json').read_text())
    A=np.vstack([reg['transformation_matrix'],[0,0,0,1]])
    T=reg['deformation']
    assert T['kernel']=='-r'
    def warp(p,inverse=True):
        x=p.reshape(-1,3)
        out=[]
        B=np.linalg.inv(A) if inverse else A
        t=T['inverse'] if inverse else T
        for i in range(0,len(x),1500):
            y=x[i:i+1500]
            q=(y-t['centre'])/t['scale']
            dr=np.c_[np.ones(len(y)),q]@np.array(t['affine'])-cdist(y,t['control_points'])@np.array(t['weights'])/t['scale']
            out.append(y@B[:3,:3].T+B[:3,-1]+dr)
        return np.vstack(out).reshape(p.shape)

    return warp
def evaluate(g,m,v,z,coarse,fine,transform):
    p,axis,mask=section(g,m,z)
    q,dx=trace(p,axis,mask,coarse)
    coords=transform(strip(p,axis))
    raw=fine(coords)
    if not np.isfinite(raw).all():raise ValueError('Unavailable CT')
    f=scores(raw,mask)
    base=f[mask,12].mean()
    after=f[mask,12+dx[mask]].mean()
    r=dict(n=int(mask.sum()),peak=max(abs(dx)),base=base,traced=after,gain=after-base)
    if v is not None:
        try:
            u,s,_=section(v,m,z)
            if s!=axis:raise ValueError('axis')
            cut=u[np.isin(u[:,1-axis],p[mask,1-axis])]
            if len(cut)!=mask.sum():raise ValueError('coverage')
            short=fine(transform(strip(cut,s)[:,12:25]))
            t=normalize(np.clip(raw[~mask,12:25],20,180).astype(float)).mean(0)
            r['native']=float((normalize(np.clip(short,20,180).astype(float))@normalize(t)).mean())
        except ValueError:pass
    return r


def main(folder):
    base=Path(folder)
    a,_=read_grid(base/'mesh.tifxyz')
    c=Field(base/'ct.zarr')
    fine=Field(base/'fine.zarr')
    warp=registration(base)
    regions={uid:(j,m) for uid,j,m in holes(a) if m is not None}
    for fn in ['tracing','extension']:
        ok=0
        with (Path(__file__).resolve().parent/'benchmark'/(fn+'.csv')).open() as f:
            records=list(csv.DictReader(f))
        for r in records:
            uid=int(r.get('component',56))
            j,m=regions[uid]
            g=a[j].copy()
            g[m]=predict(g,m,'directional')
            v=None
            if len(sys.argv)>2 and fn=='extension':
                v=a[j].copy()
                v[m]=checked(v,m,'native')[0]
            try:
                a1=evaluate(g,m,v,int(r['z']),c.sample,fine.sample,warp)
            except ValueError as e:
                if r['status']!=str(e):raise
                continue
            assert r['status']=='ok'
            if v is not None and r['native']: assert 'native' in a1
            for k,val in a1.items():np.testing.assert_allclose(val,float(r[k]),atol=1.e-5)
            ok+=1
        print(fn,ok,'recomputed,',len(records)-ok,'exclusions reproduced')
if __name__=='__main__':main(sys.argv[1])
