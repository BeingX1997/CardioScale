from core_b import *
def design():
 rows=[]
 for g in S:
  c,ge,f,n,use=cellbasis(g);lib=vec(n.sum(1));rows.append(dict(sample=g,qualified_nonzero_cells=use.sum(),sample_depth=np.median(lib[use]),sample_total=lib.sum(),cohort=phase(g)))
 d=pd.DataFrame(rows);d['target']=d.sample_depth.min();d['q']=np.minimum(1,d.target/d.sample_depth);d['denominator']='nonzero cell libraries among assigned annotated cells with positive repaired geometry; same target and q across nested supports';wr(d,L/'depth_matching_design.csv');return d.set_index('sample')
def countmatrix(v,cc,gg,shape):return sparse.coo_matrix((v,(cc,gg)),shape=shape).tocsr()
def one(g,o,ds,first,last):
 d=out(g);path=d/(gridkey(o)+f'_thin_{first}_{last}');path.mkdir(exist_ok=True)
 if (path/'complete.json').exists():return
 c,ge,f,n,use=cellbasis(g);nn=np.load(d/'nodes.npz');cc=nn['cell'];gg=nn['gene'];z=np.load(d/(gridkey(o)+'_map.npz'));node=z['node'];sp=z['spot'];inside=z['inside'];src=z['count'];state=z['spot_state'];t,ok=spots(g,o);idx=assign(grid(g,o),c[['x_centroid','y_centroid']].to_numpy());w=mtx(od(g,o)/'polygon_weights.npz')[ok];wv=w-w.multiply(w);ng=len(f);ns=ok.sum();loc=np.where(ok,ok.cumsum()-1,-1);sc=np.where(sp<0,-1,loc[sp]);ki=sc.astype(np.int64)*ng+gg[node];rawvalid=ge.raw_valid.to_numpy();types=c.broad_type.to_numpy();q=float(ds.loc[g,'q']);rr=[];ret=[];libq=[];gd=[]
 for rep in range(first,last+1):
  val=src if rep==0 or q==1 else seed(g,o,rep).binomial(src,q).astype(np.int32)
  for support,mask,cm in [('matched',None,use),('inside',inside,use),('raw_valid',rawvalid[cc[node]],use&rawvalid)]:
   cv=val if mask is None else np.where(mask,val,0)
   cnt=np.bincount(node,weights=cv,minlength=len(cc)).astype(np.int64);nx=countmatrix(cnt,cc,gg,n.shape);nx.eliminate_zeros();take=sc>=0;Y=sparse.csr_matrix(np.bincount(ki[take],weights=cv[take],minlength=ns*ng).reshape(ns,ng));ar=w@nx;cen=aggregate(idx,nx,len(t))[ok];v=wv@nx;r=calc(Y,ar,cen,v);lib=vec(nx.sum(1));srcsum=int(cv.sum());assert int(nx.sum())==srcsum and Y.sum()==cv[state==2].sum();assert np.isclose(r['D_obs'],r['D_null']+r['cross_term'],rtol=1e-9,atol=1e-4)
   keys=dict(sample=g,cohort=phase(g),offset=o,replicate=rep,stage='before' if rep==0 else 'thinned',support=support,q=1 if rep==0 else q,target=ds.loc[g,'target'])
   rr.append({**keys,**r});ret.append({**keys,'eligible_cells':cm.sum(),'nonzero_cells':(lib[cm]>0).sum(),'median_including_zero':np.median(lib[cm]),'median_nonzero':np.median(lib[cm&(lib>0)]),'residual_median_depth':np.median(lib[cm&(lib>0)])-ds.loc[g,'target'],'source_after_thinning':srcsum,'eligible_spot_counts':cv[state==2].sum(),'ineligible_spot_counts':cv[state==1].sum(),'unsampled_counts':cv[state==0].sum()})
   for ty in np.unique(types[cm]):
    x=lib[cm&(types==ty)];qq=np.quantile(x,[.1,.25,.5,.75,.9]);libq.append({**keys,'cell_type':ty,'n_cells':len(x),'positive_fraction':np.mean(x>0),'mean':x.mean(),'p10':qq[0],'p25':qq[1],'median':qq[2],'p75':qq[3],'p90':qq[4]})
   gd.append(pd.DataFrame(dict(feature_id=f.feature_id,gene=f.gene,counts=vec(nx.sum(0)),detected_cells=vec((nx>0).sum(0)),detection_fraction=vec((nx>0).sum(0))/cm.sum())).assign(**keys))
 for k,dta in [('risk',rr),('retained',ret),('type_dist',libq),('gene_det',pd.concat(gd))]:wr(dta,path/(k+'.csv.gz'))
 writej(dict(rep_range=[first,last],shared_within_offset=True),path/'complete.json')
def comb():
 files=[p.parent for g in S for p in out(g).glob('visium_o*_thin_*/complete.json')];res={}
 for src,fn in [('risk','depth_matched_risk_results.csv'),('retained','depth_matching_retained_counts.csv'),('type_dist','depth_celltype_library_distributions.csv.gz'),('gene_det','depth_gene_detection.csv.gz')]:
  z=pd.concat([rd(p/(src+'.csv.gz')) for p in files],ignore_index=True);wr(z,L/fn)
  if src=='risk':res=z
 risk=res;wr(risk[['sample','offset','support','replicate','stage','D_obs','D_null','cross_term','eta','cosine','cancellation','parallel_energy_fraction']],L/'depth_matched_cross_terms.csv')
 d=risk.groupby(['sample','cohort','support','replicate','stage'])[['area_OE','excess_area_SSE','eta','cancellation','cosine']].mean().reset_index();wr(d,L/'depth_gsm_results.csv')
 co=d.groupby(['cohort','support','replicate','stage'])[['area_OE','excess_area_SSE','eta','cancellation','cosine']].mean().reset_index();t=co.pivot(index=['support','replicate','stage'],columns='cohort',values='area_OE').reset_index();t['later_minus_original']=t.later-t.original;b=t[t.stage=='before'].set_index('support').later_minus_original;t['unthinned_gap']=t.support.map(b);t['fraction_gap_closed']=1-t.later_minus_original/t.unthinned_gap;wr(t,L/'depth_geometry_sensitivity.csv')
 summary=d[d.stage=='thinned'].groupby(['sample','support'])[['area_OE','eta','excess_area_SSE','cancellation']].agg(['mean','std','min','max','count']);summary.columns=['_'.join(k) for k in summary.columns];wr(summary.reset_index(),L/'depth_matching_replicate_stability.csv');return t
if __name__=='__main__':
 ds=design()
 for g in S:
  if not (out(g)/'mapping_manifest.csv').exists():raise FileNotFoundError((out(g)/'mapping_manifest.csv'))
  for o in OFF:
   with timer('L_thinning',g,o):one(g,o,ds,0,5)
 t=comb();m=t[(t.support=='matched')&(t.stage=='thinned')].later_minus_original;extend=(m.max()-m.min()>.10 or m.min()<0<m.max())
 if extend:
  for g in S:
   for o in OFF:
    with timer('L_extension',g,o):one(g,o,ds,6,10)
  comb()
 writej(dict(initial_B=5,final_B=10 if extend else 5,criterion='initial 5 sample-equal cohort gap realizations span >0.10 O/E units or straddle zero',initial_range=[m.min(),m.max()],offsets_independent_physical_draws=True),L/'replicate_decision.json')

