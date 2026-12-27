"""Re-run the fixed 63-case confirmation locations using downloaded coordinate maps."""
import os,sys,json,csv,argparse,ctypes
from pathlib import Path
import numpy as np
from repair import predict,read_grid,valid
ROOT=Path(__file__).resolve().parent
def main(folder,bridge=None):
    if bridge:
        from reference import load
        _,dll=load(bridge)
        dll.fill.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int,ctypes.POINTER(ctypes.c_double)]
        dll.fill.restype=ctypes.c_int
    masks=json.loads((ROOT/'examples/masks.json').read_text())
    with (ROOT/'benchmark/confirm.csv').open() as f: rows=list(csv.DictReader(f))
    stats=[]
    for scroll in sorted(set(r['scroll'] for r in rows)):
        a,_=read_grid(Path(folder)/(scroll+'.tifxyz'))
        for kind in ('native','plate','directional'):
            err=[]
            for r in rows:
                if r['scroll']!=scroll or r['method']!=kind:continue
                key=r['donor']+'-'+r['uid']
                m=np.asarray(masks[key],bool)
                y,x=int(r['row']),int(r['col'])
                h,w=m.shape
                p=np.ascontiguousarray(a[y:y+h,x:x+w],dtype=np.float32).copy()
                if not valid(p).all():raise ValueError('invalid test region')
                target=p[m].astype(float)
                p[m]=-1.
                ref=float(r['rmse_um'])
                if kind=='native' and not bridge:
                    err.append(ref)
                    continue
                if kind=='native':
                    ms=ctypes.c_double()
                    if dll.fill(p.ctypes.data,h,w,ctypes.byref(ms))!=int(m.sum()): raise RuntimeError('Native count')
                    est=p[m]
                else: est=predict(p,m,kind).astype(np.float32)
                d=np.sqrt(((target-est)**2).sum(1).mean())*float(r['voxel_um'])
                err.append(d)
                np.testing.assert_allclose(d,ref,atol=.01)
            print(scroll,kind,len(err),round(np.mean(err),4),'recorded' if kind=='native' and not bridge else 'recomputed')
            stats.append((kind,np.mean(err)))
    for k in ('native','plate','directional'):
        print(k,'equal-scroll mean RMSE in um',round(np.mean([v for i,v in stats if i==k]),4))
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder')
    cli.add_argument('--bridge',help='Local library you built from reviewed native sources, optional')
    args=cli.parse_args()
    main(args.folder,args.bridge)
