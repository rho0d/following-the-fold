"""Propose conservative small-hole repairs for a community tifxyz surface."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from PIL import Image
from repair import predict,valid,read_grid
from metrics import Field,points,screen
from components import holes,plausible
from dense import between,veto

def process(a,ct=None,surface=None,method='directional',only=None,proposal_only=False):
    if not proposal_only and (ct is None or surface is None):
        raise ValueError('Supply CT and m7, or select unscreened proposals explicitly')
    if (not proposal_only) and ct.dims!=surface.dims: raise ValueError('Volume shape mismatch')
    out=a.copy()
    changes=np.zeros(a.shape[:2],dtype='uint8')
    report=[]
    for uid,j,m in holes(a):
        origin=[s.start for s in j]
        record=dict(component=uid,origin=origin,status='extent_or_rim',changed=0)
        report.append(record)
        if only is not None and uid not in only:
            record.update(status='not_requested')
            continue
        if m is None: continue
        record['vertices']=int(m.sum())
        box=a[j].copy()
        try:
            xyz=predict(box,m,method).astype(np.float32)
            if not plausible(box,m,xyz):
                record.update(status='stretch')
                continue
            box[m]=xyz
            if not proposal_only:
                p,missing,even=points(box,m,origin)
                metrics=screen(ct.sample(p),surface.sample(p),missing,even)
                record.update(metrics)
                if not metrics['both']:
                    record.update(status='profile_hold')
                    continue
                p,interior=between(box,m)
                checks=veto(surface.sample(p),interior)
                record.update(checks)
                if not checks['dense_pass']:
                    record.update(status='between_hold')
                    continue
        except (FileNotFoundError,ValueError) as e:
            record.update(status='insufficient_data',reason=type(e).__name__ if isinstance(e,FileNotFoundError) else str(e))
            continue
        changes[j][m]=255
        out[j][m]=xyz
        record.update(status='unscreened' if proposal_only else 'review_required',changed=int(m.sum()))
    if (valid(a)&(changes>0)).any(): raise RuntimeError('Overwrote an original point')
    np.testing.assert_array_equal(out[changes==0],a[changes==0])
    return out,changes,report

def export(src,dst,ct=None,surface=None,method='directional',only=None,proposal_only=False):
    src,dst=Path(src),Path(dst)
    if dst.exists() or dst.suffix!='.tifxyz' or dst.resolve().is_relative_to(src.resolve()):
        raise ValueError('Supply a new sibling .tifxyz directory')
    a,meta=read_grid(src)
    if not valid(a).any(): raise ValueError('Empty source')
    if not proposal_only:
        ct,surface=Field(ct),Field(surface)
    result,changes,records=process(a,ct,surface,method,only,proposal_only)
    if only and set(only)-{r['component'] for r in records}: raise ValueError('Unknown interior component')
    dst.mkdir(parents=True)
    for i,axis in enumerate('xyz'):
        Image.fromarray(result[:,:,i]).save(dst/(axis+'.tif'))
    xyz=result[valid(result)]
    meta.update(uuid=dst.stem,bbox=[xyz.min(0).tolist(),xyz.max(0).tolist()])
    for name in ('area_vx2','area_cm2','area_mm2'): meta.pop(name,None)
    (dst/'meta.json').write_text(json.dumps(meta,indent=2))
    Image.fromarray(changes).save(dst/'proposed.png')
    info=dict(status='Candidate only. Trace the physical sheet in CT before accepting any change.',
       source=src.name,sha256={f:hashlib.sha256((src/f).read_bytes()).hexdigest() for f in ['meta.json','x.tif','y.tif','z.tif']},
       method=method,geometry_only=proposal_only,components=records)
    (dst/'review.json').write_text(json.dumps(info,indent=2,default=float,allow_nan=False))
    check,_=read_grid(dst)
    np.testing.assert_array_equal(result,check)
    print(f"{len(records)} interior components, {np.count_nonzero(changes)} proposed vertices. See review.json.")
    return records

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('destination',type=Path)
    parser.add_argument('--ct',type=Path,help='Local full-resolution CT Zarr root')
    parser.add_argument('--m7',type=Path,help='Matching L0 surface-m7 Zarr root')
    parser.add_argument('--method',default='directional',choices=['plate','directional','harmonic'])
    parser.add_argument('--only',type=int,nargs='+',help='Component IDs, as in review.json')
    parser.add_argument('--geometry-only',action='store_true',help='Propose geometry without any layer checks')
    a=parser.parse_args()
    if a.geometry_only and (a.ct or a.m7): parser.error('Omit volumes for geometry-only proposals')
    if not a.geometry_only and not (a.ct and a.m7): parser.error('Both --ct and --m7 required for screened proposals')
    export(a.source,a.destination,a.ct,a.m7,a.method,a.only,a.geometry_only)
