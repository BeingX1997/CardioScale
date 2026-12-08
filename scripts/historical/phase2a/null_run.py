from base import *
from project import coord_arrays
from null_engine import *
def runone(g,o,univ,only_shape=False):
 key=f'visium_o{o:02d}';od=d2(g)/'spatial'/key;cp=d2(g)/('shape_adjust' if only_shape else 'null')/f'{key}_{univ}';cp.mkdir(parents=True,exist_ok=True)
 if (cp/'done.json').exists():return
 c,X,f=dat(g);geom=rd(d2(g)/'geom.tsv.gz');eligible=(geom.usable&(c.broad_type!='Unknown')).to_numpy();W=sparse.load_npz(od/'polygon_weights.npz');W.eliminate_zeros()
 N=sparse.load_npz(d2(g)/('N.npz' if univ=='matched' else 'Ninside.npz')).multiply(eligible[:,None]).tocsr();N.eliminate_zeros();N.sort_indices();u=N.tocoo();cc=u.row;gg=u.col;counts=u.data.astype(np.int32);ng=len(f);flat=cc.astype(np.int64)*ng+gg
 gr=grid_for(g,key);sp=rd(od/'spots.tsv.gz');ok=sp.overlap_fraction.to_numpy()>=.5;sid=np.where(ok,ok.cumsum()-1,-1).astype(np.int32);ns=ok.sum();K=ns*ng;cen=assign(gr,c[['x_centroid','y_centroid']].to_numpy());cent=np.where(cen>=0,sid[cen],-1)[cc]
 xy,ci,gi,ins=coord_arrays(g);dr=sparse.csr_matrix((ns,len(cc)),dtype=np.int32)
 for l in range(0,len(ci),250000):
  s=slice(l,l+250000);idx=assign(gr,xy[s]);loc=np.where(idx>=0,sid[idx],-1);m=(loc>=0)&(ci[s]>=0)&eligible[ci[s]]
  if univ!='matched':m&=ins[s]
  keys=ci[s][m].astype(np.int64)*ng+gi[s][m];nn=np.searchsorted(flat,keys);assert np.array_equal(flat[nn],keys)
  dr+=aggregate_tx(loc[m],nn,ns,len(cc))
 tr=dr.tocoo();dk=tr.row*ng+gg[tr.col]
 alloc=Alloc(W,cc,counts);node=alloc.node;prob=alloc.prob;sedge=sid[alloc.spot];real=sedge>=0;ae=sedge*ng+gg[node]
 from shape_adjustment import adjusted
 groups,attrs=(adjusted if only_shape else lists)(c,geom,N,W,cc,gg,counts,eligible);objs=[];gs=[]
 cellpos=vec(N.sum(1))>0
 for axis,label,m,cmask in groups:
  ix=np.flatnonzero(real&m[node]);ki=ae[ix];ci0=np.flatnonzero((cent>=0)&m);tid=m[tr.col]
  a=binarr(ki,counts[node[ix]]*prob[ix],K).reshape(ns,ng);v=binarr(ki,counts[node[ix]]*prob[ix]*(1-prob[ix]),K).reshape(ns,ng)
  c0=binarr(cent[ci0]*ng+gg[ci0],counts[ci0],K).reshape(ns,ng);d=binarr(dk[tid],tr.data[tid],K).reshape(ns,ng)
  if axis=='all':
   AA,CC,XX,V=a,c0,d,v
   if univ=='matched':
    for k,mm in [('polygon_matched',AA),('centroid_matched',CC),('transcript_matched',XX)]:assert np.allclose(mm,sparse.load_npz(od/(k+'.npz'))[ok].toarray(),atol=1e-7),(k,g,o)
  obs=metrics(d,a,c0);er=v.sum(0);extra=((c0-a)**2).sum(0)
  cmask=cmask&eligible&cellpos
  row=dict(axis=axis,stratum=label,cells=int(cmask.sum()),cell_gene_pairs=int(m.sum()),library=int(counts[m].sum()),reference_captured=int(d.sum()),observed_L1_area=obs[0].sum(),observed_L1_centroid=obs[1].sum(),observed_D_L1=obs[2].sum(),expected_SSE_area=er.sum(),expected_SSE_centroid=(er+extra).sum(),expected_D_SSE=extra.sum(),observed_SSE_area=obs[3].sum(),observed_SSE_centroid=obs[4].sum(),observed_D_SSE=obs[5].sum(),residual_SSE_area=(obs[3]-er).sum(),residual_SSE_centroid=(obs[4]-er-extra).sum(),excess_D_SSE=(obs[5]-extra).sum())
  for field,ar0 in attrs.items():
   val=ar0[cmask];row[field+'_min']=np.nanmin(val) if len(val) else np.nan;row[field+'_max']=np.nanmax(val) if len(val) else np.nan;row[field+'_median']=np.nanmedian(val) if len(val) else np.nan
  row['cell_gene_min']=counts[m].min() if np.any(m) else np.nan;row['cell_gene_max']=counts[m].max() if np.any(m) else np.nan
  gs.append(row)
  # All strata use independent projected subsets. At all four offsets, obtain 20 draws per stratum.
  objs.append((ix,ki,a,c0))
 seed=[SEED,S.index(g),o,int(univ=='inside')];rng=np.random.default_rng(seed);rep=[];grp_mc=[];acc=np.zeros_like(AA);acc2=acc.copy()
 for repno in range(50):
  edge,left=alloc.draw(rng,verify=repno in [0,19,49]);vals=[]
  for j,(ix,k,a,c0) in enumerate(objs if repno<20 else objs[:1]):
   sim=binarr(k,edge[ix],K).reshape(ns,ng)
   if j==0:
    acc+=sim;acc2+=sim**2;met=metrics(sim,a,c0);rep.append(np.c_[met,met.sum(1)])
   if repno<20:vals.append([np.abs(sim-a).sum(),np.abs(sim-c0).sum()])
  if repno<20:grp_mc.append(vals)
 rep=np.stack(rep);grp_mc=np.stack(grp_mc);rs=[];con=[];null=[];qc=[];arows=[];ab=[]
 eA=V.sum(0);eD=((CC-AA)**2).sum(0);truth=np.stack([eA,eA+eD,eD]);truth=np.c_[truth,truth.sum(1)];ob=metrics(XX,AA,CC);ob=np.c_[ob,ob.sum(1)];ref=vec(XX.sum(0));em=rep.mean(0);es=rep.std(0,ddof=1);gen=list(f.gene)+['__matrix__']
 for j,gene in enumerate(gen):
  arows.append(dict(gene=gene,reference=ref[j] if j<ng else ref.sum(),analytic_area_SSE=truth[0,j],analytic_centroid_SSE=truth[1,j],analytic_D_SSE=truth[2,j]))
  for k,name in enumerate(MET):
   avg=em[k,j];mcse=es[k,j]/np.sqrt(50);expected=avg if k<3 else truth[k-3,j]
   null.append(dict(gene=gene,metric=name,B=50,mc_mean=avg,mc_sd=es[k,j],mcse=mcse));rs.append(dict(gene=gene,metric=name,observed=ob[k,j],expected=expected,residual=ob[k,j]-expected,null_source='MC50' if k<3 else 'analytic',observed_reference=ref[j] if j<ng else ref.sum()))
   if k>=3:qc.append(dict(gene=gene,metric=name,analytic=expected,empirical=avg,mcse=mcse,z_mc=div(avg-expected,mcse),relative_difference=div(avg-expected,expected)))
   if gene=='__matrix__':con.append(dict(metric=name,mean20=rep[:20,k,j].mean(),sd20=rep[:20,k,j].std(ddof=1),mcse20=rep[:20,k,j].std(ddof=1)/np.sqrt(20),mean50=avg,sd50=es[k,j],mcse50=mcse,relative_shift=div(avg-rep[:20,k,j].mean(),avg)))
 for kind,lo,hi,m in bins(ref):
  for metric,k in [('L1',2),('SSE',5)]:
   d=(em[k,:ng] if k==2 else truth[2,:ng])[m];b=ob[k,:ng][m];ab.append(dict(kind=kind,lower=lo,upper=hi,metric=metric,genes=m.sum(),ref=ref[m].sum(),null_area_win=np.mean(d>1e-9) if len(d) else np.nan,observed_area_win=np.mean(b>1e-9) if len(d) else np.nan,null_D=d.sum(),observed_D=b.sum(),excess_D=(b-d).sum(),null_median_D=np.median(d) if len(d) else np.nan,observed_median_D=np.median(b) if len(b) else np.nan))
 for j,row in enumerate(gs):
  sim=grp_mc[:,j];row['B_L1']=20
  for i,k in enumerate(['area','centroid']):
   row['expected_L1_'+k]=sim[:,i].mean();row['mcse_L1_'+k]=sim[:,i].std(ddof=1)/np.sqrt(20);row['residual_L1_'+k]=row['observed_L1_'+k]-sim[:,i].mean()
  row['excess_D_L1']=row['observed_D_L1']-(sim[:,1]-sim[:,0]).mean();row['mcse_D_L1']=(sim[:,1]-sim[:,0]).std(ddof=1)/np.sqrt(20)
 for name,ar in [('analytic',arows),('qc',qc),('mc',null),('resid',rs),('convergence',con),('abundance',ab),('morph',gs)]:
  tab=pd.DataFrame(ar);tab.insert(0,'population',univ);tab.insert(0,'offset',o);tab.insert(0,'sample',g);wr(tab,cp/(name+'.tsv.gz'))
 pop=dict(sample=g,offset=o,population=univ,B=50,B_stratum_L1=20,seed=seed,source_counts=int(N.sum()),cell_gene_pairs=len(cc),n_units=int(ns),n_features=ng,max_weight=float(vec(W.sum(0)).max()),unsampled_expected=float(np.dot(vec(N.sum(1)),1-vec(W.sum(0)))),unsampled_cell_count=int((vec(W.sum(0))==0).sum()),eligible_mean_cellwise_RMSE=float(np.sqrt(np.mean((acc/50-AA)**2))),eligible_mean_theory_MC_RMSE=float(np.sqrt(V.mean()/50)),empirical_sum_marginal_variance=float(np.sum((acc2-acc**2/50)/49)),analytic_sum_marginal_variance=float(V.sum()))
 (cp/'done.json').write_text(json.dumps(pop));print(g,o,univ,flush=True)
def combine():
 cp=[d2(g)/'null'/f'visium_o{o:02d}_{u}' for g in O for o in OFF for u in ['matched','inside']]
 for name,path in [('analytic','analytic_l2_expectation'),('qc','analytic_vs_monte_carlo_qc'),('mc','uniform_null_model_results'),('resid','observed_null_error_residuals'),('convergence','monte_carlo_convergence'),('abundance','null_model_abundance_dependence'),('morph','morphology_stratified_residuals')]:
  z=pd.concat([rd(p/(name+'.tsv.gz')) for p in cp]);wr(z,H/(path+'.tsv'))
  if name=='morph':wr(z[z.axis.isin(['type','matched_type','all'])],H/'celltype_null_residuals.tsv')
 wr([json.loads((p/'done.json').read_text()) for p in cp],H/'uniform_null_model_manifest.tsv')
if __name__=='__main__':
 for g in O:
  for o in OFF:
   for u in ['matched','inside']:
    with timer(f'H_{o}_{u}',g):runone(g,o,u)
 combine()



