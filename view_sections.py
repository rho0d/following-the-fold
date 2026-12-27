"""Render raw CT and each alternative at identical coordinates. No edits to input."""
import argparse,csv
import numpy as np
from pathlib import Path
from PIL import Image,ImageFont,ImageDraw
from metrics import Field
from scan_check import registration

def draw(folder,table,output,fine=False,um=9.362):
    with Path(table).open() as f: rows=list(csv.DictReader(f))
    planes=sorted({int(r['z']) for r in rows})
    if not 1<=len(planes)<=20 or not np.isfinite(um) or um<=0: raise ValueError('Need 1–20 planes and positive pitch')
    volume=Field(Path(folder)/('fine.zarr' if fine else 'ct.zarr'))
    warp=registration(folder) if fine else lambda p:p
    im=Image.new('RGB',(1512,164+len(planes)*260),'#f6f6f1')
    pen=ImageDraw.Draw(im)
    def label(d,x,y,s,n=20,color='#1b323d'):
        d.text((x,y),s,font=ImageFont.load_default(size=n),fill=color)
    label(pen,22,13,'Axial review    /    '+('registered fine acquisition' if fine else 'input CT')+'    /    '+f'{um:g} um per input voxel',25)
    for i,title in enumerate(['CT with no overlay','Mesh proposal','CT-guided path']):
        label(pen,22+i*498,62,title,21)
    for i,z in enumerate(planes):
        r=[row for row in rows if int(row['z'])==z]
        p,q=[np.array([[float(v[k+'_x']),float(v[k+'_y'])] for v in r]) for k in ('base','trace')]
        mask=np.array([bool(int(v['interior'])) for v in r])
        center=np.rint(p.mean(0))
        size=max(100,int(np.ceil(np.max(abs(np.vstack([p,q])-center)*[2,4])+18)))
        if size>1350:raise ValueError('Large extent')
        scale=480/size
        y,x=np.mgrid[:240,:480]
        xy=(np.stack([x,y],axis=-1)-[239.5,119.5])/scale+center
        coords=np.dstack((xy,np.full_like(x,z)))
        raw=volume.sample(warp(coords))
        img=Image.fromarray(np.clip((raw-20)*255/180,0,255).astype(np.uint8)).convert('RGB')
        for j,points in enumerate([None,p,q]):
            v=img.copy()
            d=ImageDraw.Draw(v)
            if j:
                u=(points-center)*scale+[239.5,119.5]
                d.line(list(map(tuple,u)),width=2,fill='#61eaff')
                d.line(list(map(tuple,u[mask])),width=2,fill='#ffcf42' if j==1 else '#68ff9f')
            else:
                d.rectangle((0,0,125,27),fill='#132b31')
                label(d,8,3,'z = '+str(z),17,'white')
                d.rectangle((0,193,155,239),fill='#132b31')
                d.line([10,205,130,205],fill='white',width=3)
                label(d,10,212,f'{120*um/scale:.1f} um',17,'white')
            im.paste(v,(22+j*498,100+260*i))
    label(pen,22,im.height-55,'Cyan marks fixed anchors. Inspect both paths across adjacent planes. No layer is certified.    |    Vesuvius Challenge, Angelotti et al.    |    CC BY-NC 4.0',17)
    with Path(output).open('xb') as f:im.save(f,'PNG')

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    for name in ('folder','table','output'):cli.add_argument(name)
    cli.add_argument('--fine',action='store_true',help='500P2 r2 registration with the scans example')
    cli.add_argument('--um',type=float,default=9.362,help='Input voxel size in micrometers')
    a=cli.parse_args()
    draw(a.folder,a.table,a.output,a.fine,a.um)
