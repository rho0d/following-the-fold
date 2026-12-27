"""Summarize original rows. Aggregate per scroll first when specified."""
from pathlib import Path
import csv,numpy as np
B=Path(__file__).resolve().parent/'benchmark'
def read(n):
    with (B/(n+'.csv')).open() as f:return list(csv.DictReader(f))
def group(rows,k):
    for key in sorted({x[k] for x in rows}):yield key,[x for x in rows if x[k]==key]
def data(rows,*cols):
    return np.array([[float(r[k]) for k in cols] for r in rows])
def tables():
    lines=[]
    for name,r in [('E07-'+s,a) for s,a in group(read('native'),'stage')]+[('E10',read('fresh')),('E12',read('confirm'))]:
        scores=[]
        for scroll,rows in group(r,'scroll'):
            local=[]
            for method in ['native','plate','directional']:
                records=[x for x in rows if x['method']==method]
                a=data(records,'rmse_um','normal_mae_um','over_pitch','ms')
                if method=='native':
                    base=a[:,0]
                    ids=[tuple(x.get(k) for k in ('row','col','r','c','shape','donor','uid')) for x in records]
                assert ids==[tuple(x.get(k) for k in ('row','col','r','c','shape','donor','uid')) for x in records]
                mean,normal,severe,ms=a.mean(0)
                lines.append(dict(series=name,scroll=scroll,method=method,n=len(a),mean_rmse_um=mean,median_um=np.median(a[:,0]),
                    normal_mae_um=normal,over_pitch_fraction=severe,mean_ms=ms,beats_native=int(sum(a[:,0]<base)),
                    max_difference_um=max(a[:,0]-base)))
                local.append(a[:,0])
            scores.append(np.stack(local,axis=1))
        means=np.stack([a.mean(0) for a in scores])
        avg=means.mean(0)
        x=np.vstack(scores)
        print(name,len(x),avg.round(5),'gain',round(1-avg[2]/avg[0],5),'wins',sum(x[:,2]<x[:,0]),'vs plate',sum(x[:,2]<x[:,1]),'max loss',max(x[:,2]-x[:,0]))
        if name=='E12':
            for i in range(len(means)):
                v=np.delete(means,i,axis=0).mean(0)
                print('drop',i,1-v[2]/v[0])
    return lines
def main():
    tables()
    for name in ['genuine','tracing','trace_controls','extension']:
        rows=[r for r in read(name) if r['status'] in ('ok','matched')]
        if name=='genuine':x=data(rows,'native_um','plate_um','directional_um')
        elif name=='extension':
            x=np.stack([data(a,'base','traced').mean(0) for _,a in group(rows,'component') if len(a)>=2])
            for k,r in group(rows,'component'):print(k,len(r),data(r,'base','traced').mean(0))
            subset=[r for r in rows if r['native']]
            if subset:print('same slices with native',len(subset),data(subset,'native','base','traced').mean(0))
        elif name=='trace_controls':x=data(rows,'intact_mae','shift_mae','trace_mae')
        else:x=data(rows,'base','traced')
        print(name,len(x),x.mean(0),'lower' if x.shape[1]==3 else 'higher',sum(x[:,-1]<x[:,0 if name=='genuine' else 1]) if x.shape[1]==3 else sum(x[:,1]>x[:,0]))
if __name__=='__main__':main()
