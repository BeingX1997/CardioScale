from core_b import *
from scipy.optimize import nnls
def splitfrac(a,b):return div(a,a+b)
def fitrows(X,S0):
 S0=np.ascontiguousarray(S0,float);a=np.zeros((len(X),S0.shape[1]));err=np.zeros(len(X))
 for i,y in enumerate(X):
  if y.sum()>0:a[i],err[i]=nnls(S0,y.astype(float))
 return a,err
def grade(x,y,m):
 m=m&np.isfinite(x)&np.isfinite(y);x=x[m];y=y[m];v=x-y
 return dict(n_spots=len(v),MAE=abs(v).mean() if len(v) else np.nan,RMSE=np.sqrt(np.mean(v*v)) if len(v) else np.nan,signed_bias=v.mean() if len(v) else np.nan,median_absolute_fraction_error=np.median(abs(v)) if len(v) else np.nan,spearman=stats.spearmanr(x,y).statistic if len(v)>1 and np.ptp(x)>0 and np.ptp(y)>0 else np.nan)
def go():
 profiles=[];train=[];base={};rawcounts={}
 for g in S:
  c,ge,f,n,use=cellbasis(g);cm=c.broad_type.eq('CM').to_numpy();tot=np.stack([vec(n[use&k].sum(0)) for k in [cm,~cm]],axis=1);ns=np.array([(use&k).sum() for k in [cm,~cm]]);base[g]=(tot,ns);rawcounts[g]=tot.sum(0)/ns
 for g in S:
  tr=[x for x in S if x!=g];ts=sum(base[h][0] for h in tr);ns=sum(base[h][1] for h in tr);mp=ts/ns[None,:];vol=mp.sum(0);unit=mp/vol;assert g not in tr and len(tr)==7
  c,ge,f,n,use=cellbasis(g);cm=c.broad_type.eq('CM').to_numpy()
  for j,ty in enumerate(['CM','Non-CM']):
   profiles.append(pd.DataFrame(dict(target=g,type=ty,feature_id=f.feature_id,gene=f.gene,mean_per_cell=mp[:,j],unit_library=unit[:,j],training_counts=ts[:,j],training_cells=ns[j],training_mean_volume=vol[j])))
   for cond in ['all','Sham','D7','D28','original','later']:
    tt=tr if cond=='all' else [x for x in tr if (phase(x)==cond if cond in ['original','later'] else MTA.loc[x,'condition']==cond)]
    v=sum(base[h][0][:,j].sum() for h in tt)/sum(base[h][1][j] for h in tt);train.append(dict(target=g,condition=MTA.loc[g,'condition'],training_subset=cond,type=ty,training_gsms='|'.join(tt),n_gsms=len(tt),training_cells=sum(base[h][1][j] for h in tt),training_mean_volume=v,heldout_mean_volume=rawcounts[g][j],heldout_to_training=rawcounts[g][j]/v,cond_unit=np.linalg.cond(unit),cond_cell=np.linalg.cond(mp),training_test_disjoint=g not in tt))
  for o in OFF:
   d=out(g)/(gridkey(o)+'_O');d.mkdir(exist_ok=True)
   if (d/'done.json').exists():continue
   if not (out(g)/'mapping_manifest.csv').exists():raise FileNotFoundError((out(g)/'mapping_manifest.csv'))
   with timer('O_NNLS',g,o):
    t,ok,y,ar,ce,w=matset(g,o);gr=grid(g,o);ids=np.flatnonzero(ok);ci=assign(gr,c[['x_centroid','y_centroid']].to_numpy());nodes=np.load(out(g)/'nodes.npz');z=np.load(out(g)/(gridkey(o)+'_map.npz'));ni=z['node'];sp=z['spot'];count=z['count'];marks=cm[nodes['cell'][ni]];valid=sp>=0
    A0=np.bincount(ci[use&cm&(ci>=0)],minlength=gr.n)[ok];At=np.bincount(ci[use&(ci>=0)],minlength=gr.n)[ok]
    B0=np.asarray(w@(use&cm).astype(float));Bt=np.asarray(w@use.astype(float));area=ge.area_after_um2.to_numpy();C0=w@(area*use*cm);Ct=w@(area*use);D0=np.bincount(sp[valid&marks],weights=count[valid&marks],minlength=gr.n)[ok];Dt=vec(y.sum(1));assert np.array_equal(np.bincount(sp[valid],weights=count[valid],minlength=gr.n)[ok],Dt)
    exc=np.load(out(g)/(gridkey(o)+'_exclusions.npz'));unknown=exc['unknown'][ok];unassigned=exc['unassigned'][ok];invalid=exc['excluded_known'][ok];grand=vec(mtx(od(g,o)/'transcript_all_valid.npz')[ok].sum(1));assert np.array_equal(Dt+unknown+unassigned+invalid,grand)
    frac={k:div(v,b) for k,v,b in [('A_centroid_cell',A0,At),('B_cell_equivalent',B0,Bt),('C_overlap_area',C0,Ct),('D_panel_transcript',D0,Dt)]}
    wpart=w.copy();wpart.data=np.where(wpart.data<1-1e-10,wpart.data,0);cross=div(wpart@use.astype(float),Bt);ref=pd.DataFrame(dict(sample=g,offset=o,spot_id=ids,x_um=t.x_um.to_numpy()[ok],y_um=t.y_um.to_numpy()[ok],A_CM=A0,A_den=At,B_CM=B0,B_den=Bt,C_CM_um2=C0,C_den_um2=Ct,D_CM=D0,D_den=Dt,all_valid_panel=grand,unassigned=unassigned,unknown=unknown,assigned_known_excluded=invalid,unassigned_fraction=div(unassigned,grand),unannotated_fraction=div(unknown,grand),boundary_crossing_cell_equiv_fraction=cross,**frac))
    X=y.toarray();bu,ru=fitrows(X,unit);bm,rm=fitrows(X,mp);pu=div(bu[:,0],bu.sum(1));pm=div(bm[:,0],bm.sum(1));trans=bm*vol;conv=div(trans[:,0],trans.sum(1));cu=bu/vol;cen=div(cu[:,0],cu.sum(1));f1=bu@unit.T;f2=bm@mp.T;diff=float(abs(f1-f2).max());assert np.allclose(f1,f2,atol=1e-7,rtol=1e-9) and np.allclose(conv,pu,equal_nan=True,atol=1e-9)
    pred=pd.DataFrame(dict(sample=g,offset=o,spot_id=ids,unit_beta_CM=bu[:,0],unit_beta_nonCM=bu[:,1],cell_beta_CM=bm[:,0],cell_beta_nonCM=bm[:,1],unit_CM_transcript_fraction=pu,cell_CM_equiv_fraction=pm,unit_converted_to_cell=cen,cell_converted_to_transcript=conv,unit_L2_residual=ru,cell_L2_residual=rm,obs_library=Dt,all_four_defined=np.logical_and.reduce([np.isfinite(v) for v in frac.values()])&(bu.sum(1)>0)))
    metric=[];err=[];sens=[];all4=pred.all_four_defined.to_numpy();rngs=[]
    for k,x in [('all',np.ones(len(ids),bool)),('low_count',Dt<=np.quantile(Dt[all4],1/3)),('high_count',Dt>np.quantile(Dt[all4],2/3)),('low_boundary',cross<=np.quantile(cross[all4],1/3)),('high_boundary',cross>np.quantile(cross[all4],2/3))]:rngs.append((k,x))
    for name,v in [('unit_as_transcript',pu),('mean_cell_as_cell',pm),('mean_cell_to_transcript',conv),('unit_to_cell',cen)]:
     for rk,b in frac.items():
      pred[name+'__abs_error__'+rk]=abs(v-b)
      for label,mask in rngs:
       r=dict(sample=g,offset=o,estimator=name,reference=rk,type='CM',stratum=label,**grade(v,b,mask&all4))
       if label=='all':metric.append(r)
       sens.append(r)
    wr(ref,d/'refs.csv.gz');wr(pred,d/'pred.csv.gz');wr(metric,d/'metrics.csv');wr(sens,d/'strata.csv');wr([dict(sample=g,offset=o,n_spots=len(ids),n_common=all4.sum(),max_abs_fitted_difference=diff,max_abs_beta_scale_difference=np.max(abs(bu-bm*vol)),max_abs_residual_norm_difference=np.max(abs(ru-rm)),condition_unit=np.linalg.cond(unit),condition_cell=np.linalg.cond(mp),all_nonnegative=np.min(bu)>=0 and np.min(bm)>=0)],d/'scale.csv');writej(dict(done=True),d/'done.json')
 wr(pd.concat(profiles),O/'nnls_reference_profiles.csv');wr(train,O/'nnls_training_manifest.csv');dirs=[out(g)/(gridkey(o)+'_O') for g in S for o in OFF]
 for file,name in [('refs.csv.gz','spot_reference_compositions.csv.gz'),('pred.csv.gz','nnls_spot_predictions.csv.gz'),('metrics.csv','nnls_estimand_metrics.csv'),('strata.csv','nnls_depth_geometry_sensitivity.csv'),('scale.csv','nnls_reference_scaling_qc.csv')]:
  a=pd.concat([rd(p/file) for p in dirs]);wr(a,O/name)
  if file=='metrics.csv':
   wr(a[['sample','offset','estimator','reference','n_spots','signed_bias']],O/'nnls_signed_bias.csv');b=a.groupby(['sample','estimator','reference'])[['MAE','RMSE','signed_bias','spearman','n_spots']].mean().reset_index();wr(b,O/'nnls_sample_level_summary.csv')
 wr([dict(reference=k,numerator=numerator,denominator=den,support='QV20 annotated positive-library positive-repaired-geometry cells; unique spot grid, tissue overlap >=50%; denominator=0 -> NA') for k,numerator,den in [('A','number of CM centroids','all eligible cell centroids in spot'),('B','sum CM overlap fractions f','sum all eligible cell overlap fractions f'),('C','sum CM f times cell area','sum all eligible f times cell area in square micrometres'),('D','observed panel transcripts assigned to CM in spot','all observed panel transcripts assigned to eligible cells in spot')]],O/'composition_estimand_dictionary.csv')
if __name__=='__main__':go()

