"""Post hoc, answers review H-1 and M-1. Do random RNA gene sets absorb the Phikon gain as well as cell-type markers do?
Random sets have the marker sets' sizes and come from the 300 most variable non-marker genes. Every gene used as a
signature is barred from panels in both arms of that draw. Also repeats the marker test with the reviewer's wider exclusion list."""
import sys; sys.path.insert(0,sys.argv[1]); import indep as I; from indep import *
src=open(sys.argv[1]+'/stress.py',encoding='utf-8').read(); exec(src[src.index("M={'plasma'"):src.index("allm=")])
gi={g:i for i,g in enumerate(genes)}; mk=[[gi[g] for g in v.split() if g in gi] for v in M.values()]; allm=sorted({i for m in mk for i in m})
ph=emb('phikon'); cb=C['combined']; var0={s:var[s].copy() for s in S}
def lognorm(s):
    c=sp.load_npz(R/s/'counts.npz').tocsr().astype('f8'); t=np.asarray(c.sum(1)).ravel(); c=sp.diags(1e4/np.maximum(t,1))@c; c.data=np.log1p(c.data); return c.tocsc()
def setup(sets,barred):
    for s in S: var[s][:]=var0[s]; var[s][barred]=0
    need=set()
    for f in folds:
        a=[s for s in S if st[s]!=f]; need|=set(panel(a))
        for g in folds:
            if g!=f: need|=set(panel([s for s in a if st[s]!=g]))
    I.U=np.array(sorted(need)); I.pos={g:i for i,g in enumerate(I.U)}; assert not set(I.U)&set(barred)
    sig={};Yb={}
    for s in S:
        c=lognorm(s); sig[s]=np.stack([z(c[:,m].toarray()).mean(1) for m in sets],1); y=c[:,I.U].toarray(); Yb[s]=y-y.mean(0)
    return sig,Yb
def arms(name,sets,barred):
    sig,Yb=setup(sets,barred); show(name+' | C=combined',nest(cb,ph,Yb=Yb)); show(name+' | C=combined+signatures',nest({s:np.hstack([cb[s],sig[s]]) for s in S},ph,Yb=Yb))
order=[i for i in np.argsort(-np.mean([var0[s] for s in S],0)) if i not in set(allm)][:300]
for k in range(3):
    r=np.random.default_rng(100+k); pick=r.permutation(order); o=0; sets=[]
    for m in mk: sets.append(list(pick[o:o+len(m)])); o+=len(m)
    arms(f'random sets {k+1}',sets,sorted({i for m in sets for i in m}|set(allm)))
wide='FN1 SPARC BGN TIMP1 TIMP2 TIMP3 IGFBP3 IGFBP4 IGFBP5 IGFBP7 CLDN3 CLDN4 CLDN7 ELF3 PHGR1 OLFM4 CEACAM5 CEACAM6 IL32 CCL21 C1R C1S C3 LAPTM5 FOS IER3 ZFP36 MYC MT2A MT1G MT1E MT1X TSPAN8 LGALS4 LGALS3 FXYD3 TFF1 KRT20 AHNAK GSN TPM1 TPM2 MYL9 MYLK FLNA VIM B2M HLA-A HLA-B HLA-C HLA-E TMSB10 IGLC1 IGLL5 JUN EGR1 DUSP1'.split()
arms('markers, wider exclusion',mk,sorted(set(allm)|{gi[g] for g in wide if g in gi}|{i for g,i in gi.items() if g.startswith(('MT1','MT2','COX','ATP5','NDUF','UQCR','HLA-','IGH','IGK','IGL'))}))
