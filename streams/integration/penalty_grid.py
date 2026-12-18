# Is the composition baseline handicapped by its penalty grid edge? Also: best-case C chosen on test folds.
import sys; sys.path.insert(0,sys.argv[1]); import indep as I; from indep import *
ph=emb('phikon'); small={s:np.zeros((len(Y[s]),1)) for s in S}
for s in S: small[s][0]=1
for v in C:
    for hi,n in ((2,25),(6,41)):
        I.UC=np.linspace(-4,hi,n); o=nest(C[v],small); print(v,'C only, grid to',hi,round(np.mean([o[f]['C'] for f in folds]),4),[round(float(o[f]['uc']),2) for f in folds],flush=True)
    for u in (0,1,2,3,4,6):
        I.UC=np.array([float(u)]); o=nest(C[v],small); print('   fixed u',u,round(np.mean([o[f]['C'] for f in folds]),4),flush=True)
I.UC=np.linspace(-4,6,41); show('phikon | combined, wide C grid',nest(C['combined'],ph))
