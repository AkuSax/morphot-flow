"""Independent recompute of NEST minus C from raw arrays. No project evaluator code.
Scores come from per-slide second moments, not from saved or materialised predictions."""
import numpy as np, scipy.sparse as sp, csv, json
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.linalg import cho_factor, cho_solve
R=Path('local/data'); V=Path('local/vision')
co={r['slide_id']:r for r in csv.DictReader(open('results/data/cohort.csv',encoding='utf-8'))}
S=[s for s in co if (R/s).is_dir()]; st={s:co[s]['study_id'] for s in S}; folds=sorted(set(st.values()))
UC=np.linspace(-4,2,25); UE=list(np.arange(-2,4.01,.5))+[np.inf]
def z(x):
    x=np.asarray(x,'f8'); x=x-x.mean(0); q=x.std(0); return x/np.where(q<1e-10,1,q)
def smooth(xy,f,radii=(150.,300.,450.)):
    t=cKDTree(xy); o=[]
    for r in radii:
        A=t.sparse_distance_matrix(t,r,output_type='coo_matrix'); n=len(xy)
        M=sp.csr_matrix((np.ones(len(A.row)),(A.row,A.col)),(n,n)); M.setdiag(1); o.append((M@f)/np.asarray(M.sum(1)))
    return np.hstack(o)
raw={}; cells={}; xy={}; depth={}; var={}; ids={}
genes=np.load(R/S[0]/'genes.npy').astype(str)
for s in S:
    c=sp.load_npz(R/s/'counts.npz').tocsr().astype('f8'); t=np.asarray(c.sum(1)).ravel(); depth[s]=np.log1p(t)
    c=sp.diags(1e4/np.maximum(t,1))@c; c.data=np.log1p(c.data); c=c.tocsc(); n=c.shape[0]; m=np.asarray(c.mean(0)).ravel()
    var[s]=(np.asarray(c.multiply(c).mean(0)).ravel()-m*m)*n/(n-1); raw[s]=c
    cells[s]=np.load(R/s/'cells.npy').astype('f8'); xy[s]=np.load(R/s/'xy_um.npy'); ids[s]=np.load(R/s/'spot_ids.npy').astype(str)
def panel(tr):
    v=np.mean([var[s] for s in tr],0); return np.lexsort((genes,-v))[:100]
need=set()
for f in folds:
    a=[s for s in S if st[s]!=f]; need|=set(panel(a))
    for g in folds:
        if g!=f: need|=set(panel([s for s in a if st[s]!=g]))
U=np.array(sorted(need)); pos={g:i for i,g in enumerate(U)}
Y={s:raw[s][:,U].toarray() for s in S}; Y={s:y-y.mean(0) for s,y in Y.items()}; del raw
fr=[5,6,7,8,9,19,20,21,22,23]; ct=[0,1,2,3,4,14,15,16,17,18]; dn=[10,24]
sm={s:smooth(xy[s],cells[s][:,fr]) for s in S}
C={'combined':{s:np.hstack([cells[s][:,fr],cells[s][:,ct],cells[s][:,dn],sm[s]]) for s in S},
   'fractions':{s:cells[s][:,fr] for s in S},'all28':{s:cells[s] for s in S}}
def emb(enc):
    o={}
    for s in S:
        e=np.load(V/enc/s/'embeddings.npy'); i=np.load(V/enc/s/'spot_ids.npy').astype(str); d={b:k for k,b in enumerate(i)}
        o[s]=e[[d[b] for b in ids[s]]].astype('f8')
    return o
def score(W,G,H,yy):   # mean within-slide Pearson per gene, from moments
    num=(W*H).sum(0); den=np.sqrt(np.maximum((W*(G@W)).sum(0),0)*yy); return np.where(den>1e-11,num/np.where(den>0,den,1),0)
def solve(G,H,pen): return cho_solve(cho_factor(G+np.diag(pen)),H)
def nest(Cb,Eb,Yb=None,per_gene=False,alone=False):
    Yb=Yb or Y; G={};H={};yy={};n={s:len(Yb[s]) for s in S}; p=Cb[S[0]].shape[1]; k=p+Eb[S[0]].shape[1]
    for s in S:
        X=np.hstack([z(Cb[s]),z(Eb[s])]); G[s]=X.T@X; H[s]=X.T@Yb[s]; yy[s]=(Yb[s]**2).sum(0)
    def fit(tr,ix,uc,ue):
        g=sum(G[s] for s in tr); h=sum(H[s][:,ix] for s in tr); N=sum(n[s] for s in tr); W=np.zeros((k,len(ix)))
        if ue==np.inf: W[:p]=solve(g[:p,:p],h[:p],np.full(p,N*10**uc))
        elif uc is None: W[p:]=solve(g[p:,p:],h[p:],np.full(k-p,N*10**ue))
        else: W[:]=solve(g,h,np.r_[np.full(p,N*10**uc),np.full(k-p,N*10**ue)])
        return W
    def ev(W,te,ix): return np.mean([score(W,G[s],H[s][:,ix],yy[s][ix]).mean() for s in te])
    out={}
    for f in folds:
        tr=[s for s in S if st[s]!=f]; te=[s for s in S if st[s]==f]; inner=[]
        for g in folds:
            if g!=f:
                a=[s for s in tr if st[s]!=g]; inner.append((a,[s for s in tr if st[s]==g],[pos[i] for i in panel(a)]))
        uc=UC[np.argmax([np.mean([ev(fit(a,ix,u,np.inf),b,ix) for a,b,ix in inner]) for u in UC])]
        q=np.array([np.mean([ev(fit(a,ix,uc,u),b,ix) for a,b,ix in inner]) for u in UE]); ue=UE[max(np.flatnonzero(q==q.max()))]
        ix=[pos[i] for i in panel(tr)]; WC=fit(tr,ix,uc,np.inf); WN=fit(tr,ix,uc,ue)
        r=dict(C=ev(WC,te,ix),N=ev(WN,te,ix),uc=uc,ue=ue)
        if alone:
            qe=[np.mean([ev(fit(a,ix2,None,u),b,ix2) for a,b,ix2 in inner]) for u in UE[:-1]]; r['E']=ev(fit(tr,ix,None,UE[int(np.argmax(qe))]),te,ix)
        if per_gene:
            r['genes']=genes[U[ix]]; r['gc']=np.mean([score(WC,G[s],H[s][:,ix],yy[s][ix]) for s in te],0); r['gn']=np.mean([score(WN,G[s],H[s][:,ix],yy[s][ix]) for s in te],0)
        out[f]=r
    return out
def signflip(d):
    d=np.asarray(d); n=len(d); b=((np.arange(2**n)[:,None]>>np.arange(n))&1)*2-1; m=abs((b*d).mean(1)); return float((m>=abs(d.mean())-1e-12).mean())
def show(name,o):
    d=np.array([o[f]['N']-o[f]['C'] for f in folds]); c=np.mean([o[f]['C'] for f in folds]); e=f" E={np.mean([o[f]['E'] for f in folds]):.4f}" if 'E' in o[folds[0]] else ''
    loo=[np.delete(d,i).mean() for i in range(len(d))]
    print(f"{name:34s} C={c:.4f} NEST={c+d.mean():.4f}{e} gain={d.mean():+.4f} pos={int((d>0).sum())}/8 p={signflip(d):.4f} LOO[{min(loo):+.3f},{max(loo):+.3f}] "+' '.join(f'{x:+.3f}' for x in d),flush=True)
    return d
