import json,csv,numpy as np,scipy.sparse as sp,collections
from pathlib import Path
R=Path('local/data'); b=Path('local/methods/phikon_dev/phikon/combined'); m=json.load(open(b/'manifest.json'))
print([k for k in m], [k for k in m['folds'][0]]); G=np.load(R/'ZEN45'/'genes.npy').astype(str)
st={r['slide_id']:r['study_id'] for r in csv.DictReader(open('results/data/cohort.csv',encoding='utf-8'))}
from streams.methods import bowel_stage2 as b2
U=np.array(b2.prepare()[3]); rec=collections.defaultdict(dict); sl={}
def pc(p,y):
    p=p-p.mean(0); q=np.linalg.norm(p,axis=0)*np.linalg.norm(y,axis=0); return np.where(q>1e-11,(p*y).sum(0)/np.where(q>0,q,1),0)
for f in m['folds']:
    for s in f['test_ids']:
        c=sp.load_npz(R/s/'counts.npz').tocsr().astype('f8'); t=np.asarray(c.sum(1)).ravel(); c=sp.diags(1e4/np.maximum(t,1))@c; c.data=np.log1p(c.data)
        ix=U[np.asarray(f['panel_index'])]; y=c.tocsc()[:,ix].toarray(); y=y-y.mean(0); d=np.log1p(t); d=(d-d.mean())/d.std(); yr=y-np.outer(d,d@y/len(d))
        r={}
        for k in ('C','NEST','E'):
            p=np.load(b/'pred'/k/f'{s}.npy'); p=p-p.mean(0); r[k]=pc(p,y); pr=p-np.outer(d,d@p/len(d)); r[k+'r']=pc(pr,yr)
        sl[s]=(st[s][4:16],len(t),*[r[k].mean() for k in ('C','NEST','E','Cr','NESTr','Er')],(r['NEST']>r['C']).mean())
        for g,a,e in zip(G[ix],r['C'],r['NEST']): rec[g].setdefault(st[s],[]).append((a,e))
print('slide study n | C NEST E | depth-partialled C NEST E | share genes up')
for s,v in sl.items(): print(s,v[0],v[1],*[f'{x:.3f}' for x in v[2:]])
rows=[(g,len(d),np.mean([np.mean([x[0] for x in v]) for v in d.values()]),np.mean([np.mean([x[1] for x in v]) for v in d.values()])) for g,d in rec.items()]
rows=[r for r in rows if r[1]>=5]; rows.sort(key=lambda r:r[2]-r[3]); print(len(rows),'genes in >=5 studies; share up',np.mean([r[3]>r[2] for r in rows]))
for t,q in (('TOP',rows[:30]),('BOTTOM',rows[-12:])): print(t,'; '.join(f'{g}({n}) {a:.2f}->{e:.2f}' for g,n,a,e in q))
