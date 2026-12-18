import sys,time; sys.path.insert(0,sys.argv[1]); from indep import *; import pickle
t=time.time(); print('folds',[f[4:16] for f in folds],'universe',len(U)); ph=emb('phikon'); un=emb('untrained_vitb16'); res={}
for v in C: res['ph',v]=nest(C[v],ph,alone=(v=='combined'),per_gene=True); show('phikon | '+v,res['ph',v])
print('penalties',[(round(float(r['uc']),2),float(r['ue'])) for r in res['ph','combined'].values()],round(time.time()-t),'s')
for v in C: res['un',v]=nest(C[v],un,alone=(v=='combined')); show('untrained | '+v,res['un',v])
d=lambda a:np.array([a[f]['N']-a[f]['C'] for f in folds]); x=d(res['ph','combined'])-d(res['un','combined']); print('phikon-untrained',x.mean().round(4),int((x>0).sum()),signflip(x),x.round(3))
pickle.dump(res,open('local/pi/check1.pkl','wb')); print(round(time.time()-t),'s')
