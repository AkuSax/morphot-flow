# Post hoc attacks on the Phikon gain. Markers fixed below from general knowledge of gut cell types before running.
import sys,time; sys.path.insert(0,sys.argv[1]); import indep as I; from indep import *; import pickle
ph=emb('phikon'); cb=C['combined']; rng=np.random.default_rng(7); res={}
d=lambda o:np.array([o[f]['N']-o[f]['C'] for f in folds])
def go(n,*a,**k): res[n]=nest(*a,**k); show(n,res[n])
# 4 finer composition from measured RNA markers; markers never scored. Circular in favour of composition.
M={'plasma':'JCHAIN IGHA1 IGHA2 IGKC IGHM IGHG1 IGHG2 IGHG3 IGHG4 IGLC1 IGLC2 IGLC3 MZB1 DERL3','goblet':'ZG16 MUC2 FCGBP TFF3 CLCA1 SPINK4 AGR2 REP15 ITLN1','macroph':'SELENOP APOE CD74 CD68 CD14 C1QA C1QB C1QC CTSD LYZ HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1',
'enterocyte':'KRT20 ANPEP FABP1 FABP2 APOA1 APOA4 CA1 CA2 AQP8 SLC26A3 CEACAM7 GUCA2A','epithelium':'EPCAM KRT8 KRT18 KRT19 CDH1 PIGR','fibro':'COL1A1 COL1A2 COL3A1 DCN LUM COL6A1 COL6A2 COL6A3','muscle':'ACTA2 MYH11 DES TAGLN ACTG2 CNN1 SYNM SYNPO2','endoth':'PECAM1 VWF PLVAP CLDN5 ENG','tcell':'CD3D CD3E CD2 TRAC IL7R','bcell':'MS4A1 CD79A CD19 CR2'}
allm={g for v in M.values() for g in v.split()}; gi={g:i for i,g in enumerate(genes)}; sig={}
for s in S:
    c=sp.load_npz(R/s/'counts.npz').tocsr().astype('f8'); t=np.asarray(c.sum(1)).ravel(); c=sp.diags(1e4/np.maximum(t,1))@c; c.data=np.log1p(c.data); c=c.tocsc()
    sig[s]=np.stack([z(c[:,[gi[g] for g in v.split() if g in gi]].toarray()).mean(1) for v in M.values()],1)
for s in S: var[s][[gi[g] for g in allm if g in gi]]=0   # markers cannot enter any panel
need=set()
for f in folds:
    a=[s for s in S if st[s]!=f]; need|=set(panel(a))
    for g in folds:
        if g!=f: need|=set(panel([s for s in a if st[s]!=g]))
U2=np.array(sorted(need)); YY={}
for s in S:
    c=sp.load_npz(R/s/'counts.npz').tocsr().astype('f8'); t=np.asarray(c.sum(1)).ravel(); c=sp.diags(1e4/np.maximum(t,1))@c; c.data=np.log1p(c.data); y=c.tocsc()[:,U2].toarray(); YY[s]=y-y.mean(0)
I.U=U2; I.pos={g:i for i,g in enumerate(U2)}

CM={s:np.hstack([cb[s],sig[s]]) for s in S}; un=emb('untrained_vitb16')
go('untrained, C=combined+RNA markers',CM,un,Yb=YY)
r2=np.random.default_rng(11); go('phikon shuffled, C+RNA markers',CM,{s:ph[s][r2.permutation(len(ph[s]))] for s in S},Yb=YY)
# markers only as composition, and neighbourhood-averaged markers added (denoises the signatures)
CS={s:np.hstack([CM[s],smooth(xy[s],sig[s])]) for s in S}
go('phikon, C+RNA markers+smoothed',CS,ph,Yb=YY)
go('phikon, same, depth removed',CS,ph,Yb={s:YY[s]-np.outer(z(depth[s][:,None])[:,0],z(depth[s][:,None])[:,0]@YY[s]/len(YY[s])) for s in S})
# how well does each image block predict the marker signatures across studies? ridge, fixed penalty 10**1.5
for nm,b in (('combined',cb),('phikon',ph),('untrained',un)):
    G={s:z(b[s]).T@z(b[s]) for s in S}; H={s:z(b[s]).T@z(sig[s]) for s in S}; o=[]
    for f in folds:
        tr=[s for s in S if st[s]!=f]; N=sum(len(sig[s]) for s in tr); g=sum(G[s] for s in tr)
        w=np.linalg.solve(g+N*10**1.5*np.eye(len(g)),sum(H[s] for s in tr)); o.append(np.mean([score(w,G[s],H[s],(z(sig[s])**2).sum(0)) for s in S if st[s]==f],0))
    print('signature r',nm,dict(zip(M,np.mean(o,0).round(3))),flush=True)
