"""Reanalyse the HEST bowel pilot from the local cache, without network access."""
import sys
from pathlib import Path
import numpy as np,pandas as pd,h5py,pyarrow.parquet as pq,os
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
out=Path('morph_a_review_68793860');out.mkdir(exist_ok=True)
src=Path(sys.argv[1])
d=src/'gatekeeper_option_a'
m=pd.read_csv(src/'HEST_v1_3_0.csv').set_index('id')
ids=['MEND33','MEND36','MEND91','MEND92','MISC42','MISC52','TENX152','TENX29','TENX49','ZEN38','ZEN45','TENX70']
def getbars(i):
 with h5py.File(d/f'patches/{i}.h5') as h:return h['barcode'][:].ravel().astype(str)
def varnames(h):
 v=h['var']['_index'][:].astype(str); assert len(set(v))==len(v);return v
genes={}
for i in ids:
 with h5py.File(d/f'st/{i}.h5ad') as h:genes[i]=varnames(h)
common=sorted(set.intersection(*map(set,[genes[i] for i in ids[:-1]])))
print('common',len(common),'missing on TENX70',len(set(common)-set(genes[ids[-1]])))
np.save(out/'genes.npy',np.array(common))
for i in ids:
 if (out/(i+'.npz')).exists():continue
 px=m.at[i,'pixel_size_um_estimated']
 b=getbars(i)
 with h5py.File(d/f'st/{i}.h5ad') as h:
  g=h['X']; ix=pd.Index(h['obs']['_index'][:].astype(str)).get_indexer(b);assert min(ix)>=0
  xy=h['obsm']['spatial'][:][ix]
  A=csr_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=g.attrs['shape'])
  cols=pd.Index(genes[i]).get_indexer(common);assert min(cols)>=0
  Y=A[ix][:,cols].toarray().astype('f')
  count=Y.sum(1)
  Y=np.log1p(Y/np.maximum(1,count[:,None])*1e4)
  v=Y.var(0)
  np.save(out/(i+'Y.npy'),Y);del A,Y
 cls=['Neoplastic','Inflammatory','Connective','Epithelial','Dead']
 pc=[];cc=[]
 for batch in pq.ParquetFile(d/f'cellvit_seg/{i}_cellvit_seg.parquet').iter_batches(30000,columns=['geometry','class']):
  gb=batch.column(0).to_pylist();codes=pd.Categorical(batch.column(1).to_pylist(),categories=cls).codes
  lens=np.array(list(map(len,gb)))
  ar=np.empty((len(gb),4))
  for length in np.unique(lens):
   which=np.flatnonzero(lens==length);n=(length-13)//16
   buf=b''.join(gb[j] for j in which)
   a=np.ndarray((len(which),n,2),buffer=buf,offset=13,strides=(length,16,8),dtype='<f8')
   x,y=a.transpose(2,0,1)
   ar[which,:2]=a.mean(axis=1)
   ar[which,2]=abs((x[:,:-1]*y[:,1:]-x[:,1:]*y[:,:-1]).sum(1))*0.5*px**2
   ar[which,3]=np.hypot(np.diff(x),np.diff(y)).sum(1)*px
  pc.append(ar);cc.append(codes)
 pts=np.vstack(pc);codes=np.concatenate(cc)
 tr=cKDTree(pts[:,:2]);area=pts[:,2];circ=np.clip(4*np.pi*area/(pts[:,3]**2+1e-6),0,1.5)
 X=np.zeros((len(b),28),'f')
 for off,r in [(0,35),(14,150)]:
  for j,idx in enumerate(tr.query_ball_point(xy,r/px)):
   if len(idx)==0:continue
   c=np.bincount(codes[idx],minlength=5);k=len(idx)
   X[j,off:off+14]=[*np.log1p(c),*(c/k),np.log1p(k),area[idx].mean(),area[idx].std(),circ[idx].mean()]
 np.savez(out/(i+'.npz'),v=v,X=X,xy=xy,count=count)
 print(i,len(b),px,X[:,10].mean(),np.median(count))

# Adapted from the pilot patch extractor, in 100-patch chunks.
import pathlib
def extract_patch_features(h5_path: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
    """Extract fast multi-scale color/optical-density/gradient/texture features from 224x224 H&E patches."""
    with h5py.File(h5_path, "r") as f:
        barcodes = np.array([b[0].decode("utf-8") if isinstance(b[0], bytes) else str(b[0]) for b in f["barcode"][lo:lo+100]])
        imgs = f["img"][lo:lo+100]  # (N, 224, 224, 3) uint8

    n = imgs.shape[0]
    feats = np.zeros((n, 42), dtype=np.float32)
    # Process in chunks to keep RAM low
    for start in range(0, n, 256):
        end = min(n, start + 256)
        chunk = np.ascontiguousarray(imgs[start:end].transpose(0,3,1,2)).astype(np.float32).transpose(0,2,3,1) / 255.0  # (B, 224, 224, 3)
        # Optical density (H&E stain proxy)
        od = -np.log(np.clip(chunk, 1e-3, 1.0))
        # Center crop (112x112) vs full patch (224x224)
        center = chunk[:, 56:168, 56:168, :]
        od_c = od[:, 56:168, 56:168, :]

        # RGB mean, std, q10, q90 on full (12) + center mean/std (6)
        f_list = [
            chunk.mean(axis=(1, 2)),
            chunk.std(axis=(1, 2)),
            np.quantile(chunk, 0.1, axis=(1, 2)),
            np.quantile(chunk, 0.9, axis=(1, 2)),
            center.mean(axis=(1, 2)),
            center.std(axis=(1, 2)),
            # Optical density mean/std full + center (12)
            od.mean(axis=(1, 2)),
            od.std(axis=(1, 2)),
            od_c.mean(axis=(1, 2)),
            od_c.std(axis=(1, 2)),
        ]
        # Grayscale gradient / texture energy (full + center) + tissue fraction (white < 0.85)
        gray = 0.299 * chunk[..., 0] + 0.587 * chunk[..., 1] + 0.114 * chunk[..., 2]
        gx = np.abs(np.diff(gray, axis=2)).mean(axis=(1, 2), keepdims=False)[:, None]
        gy = np.abs(np.diff(gray, axis=1)).mean(axis=(1, 2), keepdims=False)[:, None]
        g_std = np.abs(np.diff(gray, axis=2)).std(axis=(1, 2))[:, None]
        lap = np.abs(gray[:, 2:, 1:-1] + gray[:, :-2, 1:-1] + gray[:, 1:-1, 2:] + gray[:, 1:-1, :-2] - 4 * gray[:, 1:-1, 1:-1])
        lap_m = lap.mean(axis=(1, 2))[:, None]
        lap_s = lap.std(axis=(1, 2))[:, None]
        tissue_frac = (gray < 0.85).mean(axis=(1, 2))[:, None]
        # Hematoxylin (purple/nuclei) vs Eosin (pink/cytoplasm) color ratios
        r_m = chunk[..., 0].mean(axis=(1, 2))[:, None]
        g_m = chunk[..., 1].mean(axis=(1, 2))[:, None]
        b_m = chunk[..., 2].mean(axis=(1, 2))[:, None]
        rb_ratio = r_m / (b_m + 1e-3)
        gb_ratio = g_m / (b_m + 1e-3)
        rg_ratio = r_m / (g_m + 1e-3)
        # Nuclear dark-pixel fraction (proxy for cell density)
        dark_frac = (gray < 0.45).mean(axis=(1, 2))[:, None]
        dark_c_frac = (gray[:, 56:168, 56:168] < 0.45).mean(axis=(1, 2))[:, None]
        # Contrast (q90 - q10 of gray)
        contrast = (np.quantile(gray, 0.9, axis=(1, 2)) - np.quantile(gray, 0.1, axis=(1, 2)))[:, None]

        f_list.extend([gx, gy, g_std, lap_m, lap_s, tissue_frac, rb_ratio, gb_ratio, rg_ratio, dark_frac, dark_c_frac, contrast])
        feats[start:end] = np.concatenate(f_list, axis=1)
    return barcodes, feats


for i in ids[:-1]:
 dst=out/(i+'P.npy')
 if dst.exists():continue
 pp=d/f'patches/{i}.h5'
 with h5py.File(pp) as h:n=len(h['img'])
 rows=[]
 for lo in range(0,n,100):rows.append(extract_patch_features(pp)[1])
 np.save(dst,np.vstack(rows));print(i,n)

orig=ids[:-1]
groups={i:m.at[i,'dataset_title'] for i in ids}
data={i:dict(np.load(out/(i+'.npz'))) for i in ids if (out/(i+'.npz')).exists()}
genes=np.load(out/"genes.npy")
a={i:np.load(out/(i+'Y.npy'),mmap_mode='r') for i in data}
patch=all((out/(i+'P.npy')).exists() for i in orig)
print('patch',patch)
if patch:
 for i in orig:
  data[i]['P']=np.load(out/(i+'P.npy')).astype('d')
  data[i]['B']=np.hstack([data[i]['X'],data[i]['P']])
for i in data:
 d1=data[i]
 d1['X']=d1['X'].astype('d')
 d1['D']=d1['X'][:,[10,24]]
 d1['C']=d1['X'][:,[0,1,2,3,4,14,15,16,17,18]]
 d1['F']=d1['X'][:,[5,6,7,8,9,19,20,21,22,23]]
 d1['S']=d1['X'][:,[11,12,13,25,26,27]]
 if patch and i in orig:d1['FP']=np.hstack([d1['F'],d1['P']])
def center(x):return x-x.mean(0)
def sd(x):
 s=x.std(0);return np.where(s<1e-10,1,s)
def cor(y,p):
 y=center(y);p=center(p)
 return ((p*y).sum(0)/np.maximum(np.sqrt((y*y).sum(0)*(p*p).sum(0)),1e-11)).mean()
def run(train,test,allgenes=False,reference=None):
 top=np.argsort(np.mean([data[i]['v'] for i in (orig if allgenes else (reference or train))],0))[-100:]
 y={i:a[i][:,top].astype('d') for i in train+test}
 results={i:{} for i in test}
 def fit(feat,mode,tgt,name,pen=100):
  x={i:data[i][feat] for i in train+test}
  if mode=='z':x={i:center(z)/sd(z) for i,z in x.items()}
  if mode=='c':x={i:center(z) for i,z in x.items()}
  xt=np.vstack([x[i] for i in train]);scale=sd(xt) if mode!='z' else 1.
  Z=center(xt)/scale
  Y=np.vstack([center(y[i]) if tgt else y[i] for i in train])
  w=np.linalg.solve(Z.T@Z+np.eye(Z.shape[1])*pen,Z.T@center(Y))
  for i in test:results[i][name]=cor(y[i],(x[i]/scale)@w)
 fit('X','r',False,'raw')
 fit('X','r',True,'ycenter')
 fit('X','c',True,'xcenter')
 fit('X','z',True,'z')
 fit('F','r',False,'fraction_raw')
 fit('F','c',True,'fraction_center')
 fit('F','z',True,'fraction_alpha10',10)
 fit('F','z',True,'fraction_alpha1000',1000)
 for k in ['D','C','F','S']:fit(k,'z',True,k)
 if patch and 'TENX70' not in test:
  fit('P','z',True,'patch')
  fit('B','z',True,'both')
  fit('FP','z',True,'frac_patch')
  fit('B','r',False,'bothraw')
 return results
def bench(allgenes=False,within=False):
 res={}
 for g in sorted(set(groups[i] for i in orig)):
  tr=[i for i in orig if groups[i]!=g];te=[i for i in orig if groups[i]==g]
  if within:
   if len(te)<2:continue
   for t in te:res.update(run([i for i in te if i!=t],[t],allgenes,reference=tr))
  else:res.update(run(tr,te,allgenes))
 z=pd.DataFrame(res).T
 z['dz']=z.z-z.raw
 if 'both' in z:z['db']=z.both-z.z
 return z
pd.options.display.width=300;pd.options.display.max_columns=24;pd.options.display.float_format='{:.4f}'.format
old=bench(True);print('replication',old.mean().to_dict())
new=bench();print('new',new[['raw','z','F']])
study=new.groupby([groups[i] for i in new.index]).mean();study.index=[','.join(i for i in orig if groups[i]==g) for g in study.index]
print('study',study);print('macro',study.mean().round(5).to_dict(),'drop one',((study.sum()-study)/6).agg(['min','max']))
for col in ['dz','db']:
 if col not in study:continue
 from itertools import product
 val=study[col].values;print(col,'positive',sum(val>0),'paired sign flip descriptive',np.mean(abs(np.array(list(product([-1,1],repeat=7)))@val)>=abs(val.sum())-1e-9))
wi=bench(False,True)
print("within vs loso matched",pd.concat([wi.mean(),new.loc[wi.index].mean()],axis=1))
print(pd.DataFrame({'wi':wi.z,'new':new.loc[wi.index].z}))
assert 'TENX70' in data
extra=pd.DataFrame(run(orig,['TENX70'])).T
print("extra",extra)
for nm,table in [('global_panel_reproduction',old),('training_panel_by_slide',new),('training_panel_by_study',study),('within_study_matched_panel',wi),('extra_slide',extra)]:
 table.rename(columns={'raw':'all_raw','z':'all_z','D':'density_z','C':'class_counts_z','F':'fractions_z','S':'size_shape_z','dz':'all_z_minus_raw','db':'combined_z_minus_all_z','patch':'patch_z','both':'combined_z','bothraw':'combined_raw','frac_patch':'fractions_patch_z'}).to_csv(out/(nm+'.csv'),float_format='%.7f',index_label='slide_ids')

for section in [wi.index, [k for k in wi.index if k not in ['MEND33','MEND36']]]:
 print('Matched slides',len(section))
 print(pd.DataFrame({'within':wi.loc[section].mean(),'loso':new.loc[section].mean()}))
print('study composition vs all',study.F-study.z)
print("mean fraction with patch minus fraction alone",(study.frac_patch-study.F).mean())
print("study mean for patch fusion",study[['patch','z','both','F','frac_patch']])
print("slide means",new.mean().to_dict())
