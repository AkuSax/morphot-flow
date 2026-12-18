"""Design arithmetic for EXP-003. Uses cohort metadata and the eight frozen Phikon study deltas only."""
import csv,json,numpy as np,collections
rows=[r for r in csv.DictReader(open('results/data/cohort.csv',encoding='utf-8')) if r['eligible']=='1']
dev={r['study_id'] for r in rows if r['organ']=='Bowel' and r['role']=='development' and r['slide_id'] in set('MEND33 MEND36 MEND91 MEND92 MISC42 MISC52 TENX152 TENX29 TENX49 TENX70 ZEN38 ZEN45'.split())}
by=collections.defaultdict(lambda:[0,0,0])
for r in rows:
    k=(r['organ'],r['study_id'],'dev study' if r['study_id'] in dev else 'unopened study'); n=r['n_spots']; by[k][0]+=1; by[k][1]+=int(float(n)) if n else 0; by[k][2]+=(not n)
for k,v in sorted(by.items()): print(*k,'slides',v[0],'spots',v[1],'missing_n',v[2])
d=np.array(list(json.load(open('results/methods/phikon_dev/phikon/primary_summaries.json'))['combined']['NEST']['per_study_delta'].values())); print('dev mean',d.mean().round(4),'sd',d.std(ddof=1).round(4))
def p(x): 
    n=x.shape[1]; b=((np.arange(2**n)[:,None]>>np.arange(n))&1)*2-1; return (np.abs(x@b.T/n)>=np.abs(x.mean(1))[:,None]-1e-12).mean(1)
rng=np.random.default_rng(48317)
for n in (4,5,6,8,9,10,12):
    o=[]
    for mu,sd in ((.03,.03),(.03,.07),(.064,.07)): o.append(f'mu{mu}/sd{sd}: {(p(rng.normal(mu,sd,(3000,n)))<=.05).mean():.2f}')
    o.append(f"resampled dev deltas: {(p(rng.choice(d,(3000,n)))<=.05).mean():.2f}")
    print('studies',n,'min p',2/2**n,*o)
