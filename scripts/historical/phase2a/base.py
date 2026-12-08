from pathlib import Path
import sys,os,time,json,itertools,hashlib,contextlib,warnings,ast
R=Path(__file__).resolve().parents[1];P=R.parent/'Phase1_v01'
# Dependencies are supplied by the active environment.
os.environ.update(MPLCONFIGDIR=str(R/'10_cache/mpl'),TEMP=str(R/'10_cache'),TMP=str(R/'10_cache'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
import numpy as np,pandas as pd,shapely,psutil
from scipy import sparse,stats
from scipy.stats import rankdata
CFG=json.loads((P/'00_protocol/config.json').read_text(encoding='utf-8-sig'));SRC=(P/'00_protocol'/CFG['source']).resolve()
F,G,H,I,J=[R/'05_results'/p for p in ['TaskF_provenance','TaskG_error_metrics','TaskH_null_model','TaskI_full_transcript','TaskJ_replication']]
M=pd.read_csv(P/'01_manifest/sample_manifest_v02.tsv',sep='\t').set_index('sample');S=list(M.index);O=S[:3];L=S[3:];OFF=[0,3,12,15];SEED=20261205
def inherit(src,names):
 tree=ast.parse((P/'02_scripts'/src).read_text(encoding='utf-8-sig'));nodes=[v for v in tree.body if getattr(v,'name','') in names];assert len(nodes)==len(names)
 exec(compile(ast.Module(nodes,[]),str(P/'02_scripts'/src),'exec'),globals())
inherit('core.py',['broad','shapley','area_model','library_model','sha'])
inherit('spatial_core.py',['Grid','aggregate','aggregate_tx','tissue_area','polygon_weights','correlation_matrix','summarize'])
def d1(g):return P/'04_processed'/g
def d2(g):
 d=R/'04_processed'/g;d.mkdir(exist_ok=True);return d
def dat(g):
 p=d1(g);return pd.read_pickle(p/'cells.pkl'),sparse.load_npz(p/'counts.npz').tocsr(),pd.read_pickle(p/'features.pkl')
def wr(df,path):
 path=Path(path);path.parent.mkdir(exist_ok=True,parents=True);pd.DataFrame(df).to_csv(path,sep='\t',index=False,na_rep='NA',float_format='%.12g')
def rd(p):return pd.read_csv(p,sep='\t',keep_default_na=False,na_values=['NA','','nan','NaN'])
def vec(x):return np.asarray(x).ravel()
def div(x,y):
 x,y=np.broadcast_arrays(np.asarray(x,dtype=float),np.asarray(y,dtype=float));z=np.divide(x,y,out=np.full(x.shape,np.nan),where=y!=0);return z[()] if z.ndim==0 else z
def sym(a,b):return div(2*(a-b),a+b)
def group(g):return M.loc[g,'condition']
def co(g):return 'original' if g in O else 'later'
def src(g,pattern):return next((SRC/g).glob(pattern))
@contextlib.contextmanager
def timer(task,g='all'):
 t=time.perf_counter();status='FAILED'
 try:yield;status='COMPLETED'
 finally:
  row=dict(task=task,sample=g,seconds=time.perf_counter()-t,status=status,peak_working_set_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
  with (R/'08_logs'/f'{task}_{g}.jsonl').open('a',encoding='utf8') as f:f.write(json.dumps(row)+'\n')
  print(row,flush=True)
def assign(grid,xy):
 x=xy[:,0].astype(float);y=xy[:,1].astype(float)
 if grid.kind=='bin':
  i=np.floor(x/grid.scale).astype(np.int32);j=np.floor(y/grid.scale).astype(np.int32);ok=np.ones(len(x),bool)
 else:
  ox,oy=grid.origin;j=np.rint((y-oy)/grid.basis[1,1]).astype(np.int32);i=np.rint((x-ox-50.*j)/100.).astype(np.int32)
  ok=(x-ox-100.*i-50.*j)**2+(y-oy-grid.basis[1,1]*j)**2<=27.5**2
 i-=grid.lo[0];j-=grid.lo[1];ok&=(i>=0)&(j>=0)&(i<grid.shape[0])&(j<grid.shape[1]);return np.where(ok,i*int(grid.shape[1])+j,-1).astype(np.int32)
def geofix(p):
 if p is None or p.is_empty:return shapely.Polygon()
 if p.geom_type=='Polygon' and p.is_valid and p.area>0:return p
 v=shapely.make_valid(p) if not p.is_valid else p
 def parts(z):
  if z.geom_type=='Polygon':return [z] if not z.is_empty and z.area>0 else []
  return [k for c in getattr(z,'geoms',[]) for k in parts(c)]
 q=parts(v);return shapely.union_all(q) if q else shapely.Polygon()
def profile(X,Y,spatial=True):
 X=X.astype(float).tocsr();Y=Y.astype(float).tocsr();e=Y-X;l=vec(abs(e).sum(0));s=vec(e.multiply(e).sum(0));r=vec(X.sum(0));r2=vec(X.multiply(X).sum(0));pr=vec(Y.sum(0))
 def coll(z):return np.r_[z,z.sum()]
 l,s,r,r2,pr=map(coll,(l,s,r,r2,pr));n=np.r_[np.repeat(X.shape[0],X.shape[1]),np.prod(X.shape)]
 out=pd.DataFrame(dict(ref=r,pred=pr,n=n,L1=l,relL1=div(l,r),MAE=div(l,n),SSE=s,RMSE=np.sqrt(div(s,n)),relL2=np.sqrt(div(s,r2)),bias=pr-r,relative_bias=div(pr-r,r),reference_ss=r2))
 if spatial:
  a=X.toarray();b=Y.toarray();a=rankdata(a,axis=0);b=rankdata(b,axis=0);a-=a.mean(0);b-=b.mean(0)
  out['spatial_spearman']=np.r_[div((a*b).sum(0),np.sqrt((a*a).sum(0)*(b*b).sum(0))),stats.spearmanr(vec(X.sum(1)),vec(Y.sum(1))).statistic]
 return out
def bins(r):
 for lo,hi in [(0,20),(20,100),(100,500),(500,1000),(1000,5000),(5000,np.inf)]:
  yield 'exclusive',lo,hi,(r>=lo)&(r<hi)
 for lo in [20,100,500,1000,5000]:yield 'cumulative',lo,np.inf,r>=lo
def grid_for(g,key):
 p=d2(g)/'bounds.npy'
 if p.exists():b=np.load(p)
 else:
  b=shapely.total_bounds(pd.read_pickle(d1(g)/'polygons.pkl'));tb=np.load(d1(g)/'transcript_bounds.npy');b=np.r_[np.minimum(b[:2],tb[:2]),np.maximum(b[2:],tb[2:])]
 return Grid('bin',int(key[4:]),b) if key.startswith('bin_') else Grid('visium',55,b,int(key[-2:]))
def pathgr(g,key):return (d1(g) if g in O else d2(g))/'spatial'/key
def fast_weights(grid,polys):
 w=polygon_weights(grid,polys);w.eliminate_zeros();return w



