from core_b import *
from median_math import solve,halfup
from concurrent.futures import ProcessPoolExecutor
METHODS=['centroid','area_mean','rounded_mean','exact_median','all_zero']
def chosen(g,o,f,ref,pilot=False):
 labels=nameset(ref);human=g not in S;ids=[]
 for k in ['20-99','100-499','500-999','high_control']:
  ix=np.flatnonzero((ref>=5000)&(ref<10000) if k=='high_control' else labels==k)
  order=sorted(ix,key=lambda i:hashlib.sha256(('CardioScale-V1.1|'+str(f.iloc[i].feature_id)).encode()).hexdigest())
  if pilot:order=order[:2]
  elif human:order=order[:1 if k=='high_control' else 3]
  elif k=='high_control':order=order[:3]
  ids.extend(order)
 return np.array(ids,int)
def metr(yy,pp,l1null,l2null):
 n=len(yy)
 if not n:return dict(n=0,ref=0)
 er=pp-yy;sse=er@er;l1=abs(er).sum();tp=np.sum((pp>0)&(yy>0));nz=(yy>0).sum();pz=(pp>0).sum()
 return dict(n=n,ref=yy.sum(),pred=pp.sum(),L1=l1,relL1=div(l1,yy.sum()),MAE=l1/n,SSE=sse,RMSE=np.sqrt(sse/n),relL2=np.sqrt(div(sse,yy@yy)),bias=er.sum(),relative_bias=div(er.sum(),yy.sum()),spatial_rho=stats.spearmanr(yy,pp).statistic if n>1 and np.ptp(yy)>0 and np.ptp(pp)>0 else np.nan,predicted_zero_fraction=1-pz/n,observed_zero_fraction=1-nz/n,nonzero_precision=div(tp,pz),nonzero_recall=div(tp,nz),null_L1=l1null.sum(),null_SSE=l2null.sum(),observed_minus_null_L1=l1-l1null.sum(),observed_minus_null_SSE=sse-l2null.sum())
def run(g,o,pilot=False):
 d=out(g)/(gridkey(o)+('_pilot' if pilot else '_M'));d.mkdir(exist_ok=True);done=d/'done.json'
 if done.exists():return json.loads(done.read_text())
 with timer('M_pilot' if pilot else 'M_exact',g,o):
  start=time.perf_counter();c,ge,ft,n,use=cellbasis(g);t,ok,y,aa,ce,w=matset(g,o);ref=vec(y.sum(0));sel=chosen(g,o,ft,ref,pilot);f=ft.iloc[sel].reset_index(drop=True);nc=n[:,sel].tocsr();Y=y[:,sel].toarray().astype(float);C=ce[:,sel].toarray().astype(float);ns,ng=Y.shape;me=aa[:,sel].toarray();med=np.zeros(Y.shape,np.int32);rnd=med.copy();cdf=np.ones(Y.shape);tie=np.zeros(Y.shape,bool);hp=tie.copy();unc=tie.copy();null1=np.zeros((5,ns,ng));null2=np.zeros_like(null1);null1[0]=C;null2[0]=C**2;ref_spots=np.flatnonzero(ok);active=0;clip=0
  for s in range(ns):
   ix=w.indices[w.indptr[s]:w.indptr[s+1]];pv=w.data[w.indptr[s]:w.indptr[s+1]];clip+=np.sum((pv<0)|(pv>1));assert pv.min(initial=0)>-1e-8 and pv.max(initial=0)<1+1e-8;pv=np.clip(pv,0,1)
   ent=nc[ix].tocoo()
   if not len(ent.data):continue
   order=np.argsort(ent.col,kind='stable');col=ent.col[order];values=ent.data[order];prob=pv[ent.row[order]];cuts=np.r_[0,np.flatnonzero(np.diff(col))+1,len(col)]
   for lo,hi in zip(cuts[:-1],cuts[1:]):
    j=col[lo];avg,md,cd,tt,high,uu,ro,a,b=solve(values[lo:hi],prob[lo:hi],C[s,j]);assert abs(avg-me[s,j])<1e-7
    med[s,j]=md;rnd[s,j]=ro;cdf[s,j]=cd;tie[s,j]=tt;hp[s,j]=high;unc[s,j]=uu;null1[:,s,j]=a;null2[:,s,j]=b;active+=1
  sec=time.perf_counter()-start;pred=[C,me,rnd,med,np.zeros_like(me)];met=[];spars=[];diag=[];lab=nameset(ref[sel]);lab=np.where(ref[sel]>=5000,'high_control',lab)
  for j in range(ng):
   k=dict(sample=g,offset=o,gene=f.gene.iloc[j],feature_id=f.feature_id.iloc[j],stratum=lab[j],reference_gene_count=ref[sel[j]])
   diag.append({**k,'qualified_spots':ns,'solved':ns-unc[:,j].sum(),'near_half_higher_precision':hp[:,j].sum(),'exact_half_ties':tie[:,j].sum(),'unresolved':unc[:,j].sum(),'min_distance_half':np.min(abs(cdf[:,j]-.5)),'median_differs_rounded':np.sum(med[:,j]!=rnd[:,j])})
   for scope,ms in [('all_qualified',~unc[:,j]),('observed_positive',(Y[:,j]>0)&~unc[:,j])]:
    for mi,name in enumerate(METHODS):
     pp=pred[mi][:,j];z=metr(Y[:,j][ms],pp[ms].astype(float),null1[mi,:,j][ms],null2[mi,:,j][ms]);met.append({**k,'scope':scope,'method':name,**z})
     if scope=='all_qualified':
      for th in ([0,.5,1] if mi==1 else [0]):
       hit=(pp[ms]>0 if th==0 else pp[ms]>=th);positive=Y[:,j][ms]>0;tp=(hit&positive).sum();spars.append({**k,'method':name,'threshold':th,'rule':'strict positive' if th==0 else 'at least threshold','n_units':ms.sum(),'predicted_zero_fraction':1-hit.mean(),'observed_zero_fraction':1-positive.mean(),'nonzero_precision':div(tp,hit.sum()),'nonzero_recall':div(tp,positive.sum()),'n_predicted_nonzero':hit.sum(),'true_positive_locations':tp})
  pres=pd.DataFrame(dict(spot_id=np.repeat(ref_spots,ng),feature_id=np.tile(f.feature_id,ns),observed=Y.ravel().astype(np.int32),centroid=C.ravel().astype(np.int32),mean=me.ravel(),rounded=rnd.ravel(),smallest_median=med.ravel().astype(float),all_zero=0,cdf_at_floor=cdf.ravel(),half_tie=tie.ravel(),high_precision=hp.ravel(),uncertain=unc.ravel()));pres.loc[pres.uncertain,'smallest_median']=np.nan;pres.insert(0,'offset',o);pres.insert(0,'sample',g)
  wr(pres,d/'pred.csv.gz');wr(met,d/'metrics.csv.gz');wr(diag,d/'diagnostics.csv');wr(spars,d/'sparsity.csv.gz')
  z=dict(sample=g,offset=o,pilot=pilot,selected_genes=ng,total_panel=len(ft),qualified_spots=ns,selected_units=ns*ng,active_spot_genes=active,exact_decisions=ns*ng-int(unc.sum()),uncertain=int(unc.sum()),ties=int(tie.sum()),near_half=int(hp.sum()),clipped_weight_edges=int(clip),solve_seconds=sec,seconds_per_gene=sec/ng,seconds_per_spot_gene=sec/(ns*ng),seconds_with_output=time.perf_counter()-start,peak_bytes=getattr(psutil.Process().memory_info(),'peak_wset',0));writej(z,done);return z
def merge(gs,dest,ext=False):
 dirs=[out(g)/(gridkey(o)+'_M') for g in gs for o in OFF];prefix='external_' if ext else ''
 for name,final in [('metrics.csv.gz','loss_matched_predictor_metrics.csv'),('sparsity.csv.gz','prediction_sparsity_diagnostics.csv'),('diagnostics.csv','median_cdf_diagnostics.csv')]:
  z=pd.concat([rd(d/name) for d in dirs]);wr(z,dest/(prefix+final))
  if name.startswith('metrics'):
   wr(z[['sample','offset','feature_id','gene','scope','method','stratum','L1','null_L1','SSE','null_SSE','observed_minus_null_L1','observed_minus_null_SSE']],dest/(prefix+'observed_null_risk_comparison.csv'))
   q=z.pivot(index=['sample','offset','feature_id','gene','scope','stratum'],columns='method',values=['L1','SSE','pred','ref','spatial_rho','nonzero_precision','nonzero_recall','bias','null_L1','null_SSE']);q.columns=['_'.join(t) for t in q.columns]
   for name0 in METHODS[:-1]:q[name0+'_gain_over_zero_L1']=q.L1_all_zero-q['L1_'+name0]
   wr(q.reset_index(),dest/(prefix+'zero_baseline_comparison.csv'))
 import gzip,shutil
 with gzip.open(dest/(prefix+'conditional_median_predictions.csv.gz'),'wb',compresslevel=5) as final:
  for j,d in enumerate(dirs):
   with gzip.open(d/'pred.csv.gz','rb') as f:
    if j:f.readline()
    shutil.copyfileobj(f,final)
 runtime=[json.loads((d/'done.json').read_text()) for d in dirs]
 if not ext:runtime=[json.loads((out(ORIG[0])/'visium_o00_pilot/done.json').read_text())]+runtime
 wr(runtime,dest/(prefix+'median_solver_runtime.csv'));wr([dict(**z,selection='stable public-feature hash within observed reference-count stratum; see frozen design',all_spots_including_zero=True,uncomputed_panel_genes=z['total_panel']-z['selected_genes']) for z in runtime if not z['pilot']],dest/(prefix+'median_analysis_manifest.csv'))
def start(arg='mouse'):
 gs=ORIG if arg=='mouse' else EXT
 if arg=='mouse':
  t=run(gs[0],0,True);print('pilot seconds',t['solve_seconds'],'units',t['selected_units'],flush=True)
 else:
  for g in EXT:
   for o in OFF:
    if not (od(g,o)/'done.json').exists():raise FileNotFoundError((od(g,o)/'done.json'))
 with ProcessPoolExecutor(max_workers=3) as ex:res=list(ex.map(run,[g for g in gs for o in OFF],[o for g in gs for o in OFF]))
 merge(gs,M if arg=='mouse' else N,arg!='mouse')
if __name__=='__main__':start(sys.argv[1] if len(sys.argv)>1 else 'mouse')

