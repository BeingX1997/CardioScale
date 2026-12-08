from pathlib import Path
import os,sys,json,time,hashlib,contextlib,ast,itertools,warnings
R=Path(__file__).resolve().parents[1];P=R.parent/'Phase1_v01';A=R.parent/'Phase2A_v01'
# Dependencies are supplied by the active environment.
for name in ['TEMP','TMP','MPLCONFIGDIR','NUMBA_CACHE_DIR']:os.environ[name]=str(R/'10_cache'/('mpl' if name=='MPLCONFIGDIR' else 'numba' if name=='NUMBA_CACHE_DIR' else ''))
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[name]='1'
import numpy as np,pandas as pd,shapely,psutil
from scipy import sparse,stats
from scipy.stats import rankdata
from PIL import Image,ImageDraw
CFG=json.loads((P/'00_protocol/config.json').read_text(encoding='utf-8-sig'));SRC=(P/'00_protocol'/CFG['source']).resolve()
K,L,M,N,O=[R/'05_results'/k for k in ['TaskK_risk_decomposition','TaskL_depth_matching','TaskM_loss_matched_predictors','TaskN_external_validation','TaskO_composition_estimands']]
MTA=pd.read_csv(P/'01_manifest/sample_manifest_v02.tsv',sep='\t').set_index('sample');S=list(MTA.index);ORIG=S[:3];EXT=['GSM9526112','GSM9526123','GSM9526127'];OFF=[0,3,12,15];SEED=20261205;AI=A/'05_results/TaskI_full_transcript'
def subset(path,names):
 t=ast.parse(path.read_text(encoding='utf-8-sig'));ds=[v for v in t.body if getattr(v,'name','') in names];assert len(ds)==len(names);exec(compile(ast.Module(ds,[]),str(path),'exec'),globals())
subset(P/'02_scripts/spatial_core.py',['Grid','aggregate','aggregate_tx','tissue_area','polygon_weights'])
subset(P/'02_scripts/geometry_composition.py',['raster'])
subset(A/'02_scripts/base.py',['assign','geofix','profile','vec','div'])
def d1(g):return P/'04_processed'/g
def d2(g):return A/'04_processed'/g
def out(g):
 p=R/'04_processed'/g;p.mkdir(exist_ok=True,parents=True);return p
def gridkey(o):return f'visium_o{o:02d}'
def od(g,o):return (d2(g) if g in S else out(g))/'spatial'/gridkey(o)
def grid(g,o):return Grid('visium',55,np.load((d2(g) if g in S else out(g))/'bounds.npy'),o)
def phase(g):return 'original' if g in ORIG else 'later' if g in S else 'human'
def wr(df,p):p=Path(p);p.parent.mkdir(exist_ok=True,parents=True);pd.DataFrame(df).to_csv(p,index=False,float_format='%.15g',na_rep='NA',compression='infer')
def rd(p):return pd.read_csv(p,sep='\t' if '.tsv' in Path(p).name else ',',keep_default_na=False,na_values=['NA','nan','NaN',''])
def mtx(p):return sparse.load_npz(p).tocsr()
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4<<20),b''):h.update(b)
 return h.hexdigest()
def writej(obj,p):p.write_text(json.dumps(obj,ensure_ascii=False,indent=2,default=lambda x:x.item() if hasattr(x,'item') else str(x)),encoding='utf8')
@contextlib.contextmanager
def timer(task,g='all',o=-1):
 t=time.perf_counter();ok=False
 try:yield;ok=True
 finally:
  row=dict(task=task,sample=g,offset=o,seconds=time.perf_counter()-t,peak_process_bytes=getattr(psutil.Process().memory_info(),'peak_wset',psutil.Process().memory_info().rss),success=ok)
  with (R/'08_logs'/(task+'.jsonl')).open('a',encoding='utf8') as f:f.write(json.dumps(row)+'\n')
  print(task,g,o,round(row['seconds'],2),ok,flush=True)
def cells(g):
 if g not in S:return pd.read_pickle(out(g)/'cells.pkl'),rd(out(g)/'geom.csv.gz'),pd.read_pickle(out(g)/'features.pkl')
 return pd.read_pickle(d1(g)/'cells.pkl'),rd(d2(g)/'geom.tsv.gz'),pd.read_pickle(d1(g)/'features.pkl')
def cellbasis(g):
 c,ge,f=cells(g);n=mtx((d2(g) if g in S else out(g))/'N.npz');known=c.broad_type.ne('Unknown').to_numpy() if g in S else np.ones(len(c),bool)
 use=known&ge.usable.to_numpy()&(vec(n.sum(1))>0); n=n.multiply(use[:,None]).tocsr();n.eliminate_zeros();n.sort_indices()
 return c,ge,f,n,use
def spots(g,o):
 d=od(g,o);p=d/'spots.tsv.gz' if g in S else d/'spots.csv.gz';t=rd(p);ok=t.overlap_fraction.to_numpy()>=.5;return t,ok
def calc(Y,A0,C,V,axis=None):
 y=Y.astype(np.float64);a=A0.astype(np.float64);c=C.astype(np.float64);e=y-a;q=a-c;e2=e.multiply(e);q2=q.multiply(q);prod=e.multiply(q);ec=y-c
 def su(k):
  if axis is None:return float(k.sum())
  return vec(k.sum(axis))
 se=su(e2);dn=su(q2);sc=su(ec.multiply(ec));cross=2*su(prod);ab=2*su(abs(prod));v=su(V);dv=sc-se;cos=div(cross,2*np.sqrt(np.maximum(0,se*dn)));eta=div(cross,dn)
 return dict(observed_area_SSE=se,expected_area_SSE=v,excess_area_SSE=se-v,area_OE=div(se,v),observed_centroid_SSE=sc,expected_centroid_SSE=v+dn,excess_centroid_SSE=sc-v-dn,centroid_OE=div(sc,v+dn),D_obs=dv,D_null=dn,cross_term=cross,eta=np.where(dn>1e-10,eta,np.nan),eta_raw=eta,near_zero_D_null=dn<=1e-10,positive_cross_sum=(ab+cross)/2,negative_cross_sum=(cross-ab)/2,absolute_cross_sum=ab,cosine=cos,parallel_energy_fraction=cos**2,cancellation=1-div(abs(cross),ab),identity_difference=dv-dn-cross)
def nameset(x):
 edges=[0,20,100,500,1000,5000,np.inf];return np.array(['<20','20-99','100-499','500-999','1000-4999','5000+'])[np.searchsorted(edges[1:],x,side='right')]
def matset(g,o):
 p=od(g,o); t,ok=spots(g,o);return t,ok,*[mtx(p/(name+'.npz'))[ok] for name in ['transcript_matched','polygon_matched','centroid_matched','polygon_weights']]
def seed(g,o,rep):return np.random.default_rng([SEED,S.index(g),o,rep])

