# Post hoc attacks on the Phikon gain. Markers fixed below from general knowledge of gut cell types before running.
import sys,time; sys.path.insert(0,sys.argv[1]); import indep as I; from indep import *; import pickle
ph=emb('phikon'); cb=C['combined']; rng=np.random.default_rng(7); res={}
d=lambda o:np.array([o[f]['N']-o[f]['C'] for f in folds])
def go(n,*a,**k): res[n]=nest(*a,**k); show(n,res[n])
# 1 controls
go('control full shuffle',cb,{s:ph[s][rng.permutation(len(ph[s]))] for s in S})
def torus(s):
    lo=xy[s].min(0); w=xy[s].max(0)-lo; return ph[s][cKDTree(xy[s]).query(lo+np.mod(xy[s]-lo+.5*w,w))[1]]
go('control torus half shift',cb,{s:torus(s) for s in S})
# 2 richer image-derived composition + nuclear morphology with neighbourhoods
big={s:np.hstack([cb[s],cells[s],smooth(xy[s],cells[s])]) for s in S}
go('C = combined+all28+smoothed all28',big,ph)
q={s:np.hstack([z(cb[s]),np.stack([a*b for i,a in enumerate(z(cells[s][:,fr+dn]).T) for b in z(cells[s][:,fr+dn]).T[i:]],1)]) for s in S}
go('C = combined + pairwise products',q,ph)
# 3 depth removed from RNA in train and test
D={s:z(depth[s][:,None])[:,0] for s in S}; go('depth regressed out of RNA',cb,ph,Yb={s:Y[s]-np.outer(D[s],D[s]@Y[s]/len(D[s])) for s in S})
pickle.dump(res,open('local/pi/check2.pkl','wb'))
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
go('non-marker genes, C=combined',cb,ph,Yb=YY)
go('non-marker, C=combined+RNA markers',{s:np.hstack([cb[s],sig[s]]) for s in S},ph,Yb=YY)
pickle.dump(res,open('local/pi/check2.pkl','wb'))
