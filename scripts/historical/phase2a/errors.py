from base import *
def each(g,key,full=False):
 od=(d2(g)/'spatial'/key) if full else pathgr(g,key);f=pd.read_pickle(d1(g)/'features.pkl');sp=rd(od/'spots.tsv.gz');sel=np.asarray(sp.overlap_fraction>=.5);x=sparse.load_npz(od/'transcript_matched.npz')[sel];out=[]
 for meth,file in [('centroid','centroid_matched'),('area','polygon_matched')]:
  if full and meth=='area' and not (od/(file+'.npz')).exists() and (od/'polygon_sensitivity16.npz').exists():file='polygon_sensitivity16'
  if not (od/(file+'.npz')).exists():continue
  a=profile(x,sparse.load_npz(od/(file+'.npz'))[sel]);a['gene']=list(f.gene)+['__matrix__'];a['feature_id']=list(f.feature_id)+['__matrix__'];a['method']=meth;a['grid']=key;a['sample']=g
  for k in ['L1','SSE','relL1','relL2']:a['gene_rank_'+k]=a[k].iloc[:-1].rank()
  out.append(a)
 return pd.concat(out,ignore_index=True)
def analyze(samples,dest,prefix):
 frames=[each(g,f'visium_o{o:02d}',dest==I) for g in samples for o in range(16)];a=pd.concat(frames,ignore_index=True);wr(a,dest/(prefix+'error_metrics.tsv'))
 b=a[a.method=='centroid'].merge(a[a.method=='area'],on=['sample','grid','gene','feature_id'],suffixes=('_c','_a'));b['ref']=b.ref_c
 for k in ['L1','SSE','RMSE','relL2','relL1']:b['D_'+k]=b[k+'_c']-b[k+'_a']
 wr(b[['sample','grid','gene','feature_id','ref']+['D_'+k for k in ['L1','SSE','RMSE','relL2','relL1']]],dest/(prefix+'paired_metric_differences.tsv'))
 rr=[];cont=[];ranks=[]
 for (g,key),z in b[b.gene!='__matrix__'].groupby(['sample','grid']):
  for kind,lo,hi,m in bins(z.ref):
   t=z[m];row=dict(sample=g,grid=key,kind=kind,lower=lo,upper=hi,n_genes=len(t),reference_count=t.ref.sum())
   for k in ['L1','SSE','RMSE','relL2','relL1']:
    d=t['D_'+k];ok=d.notna();row.update({k+'_n_defined':ok.sum(),k+'_area_win':(d[ok]>1e-9).mean(),k+'_tie':(abs(d[ok])<=1e-9).mean(),k+'_median_D':d.median(),k+'_q25_D':d.quantile(.25),k+'_q75_D':d.quantile(.75),k+'_mean_D':d.mean()})
    for s in ['c','a']:row[k+'_mean_'+s]=t[k+'_'+s].mean();row[k+'_median_'+s]=t[k+'_'+s].median()
   for s in ['c','a']:
    row['pooled_L1_'+s]=t['L1_'+s].sum();row['pooled_SSE_'+s]=t['SSE_'+s].sum();row['pooled_relL1_'+s]=div(row['pooled_L1_'+s],t.ref.sum());row['pooled_relL2_'+s]=np.sqrt(div(row['pooled_SSE_'+s],t.reference_ss_c.sum()))
   rr.append(row)
  for k in ['L1','SSE','relL1','relL2']:
   t=z[(z.ref>=20)&z['D_'+k].notna()]
   cont.append(dict(sample=g,grid=key,metric=k,n_genes=len(t),spearman_log_abundance_D=stats.spearmanr(np.log1p(t.ref),t['D_'+k]).statistic))
 for (g,m),df in a[a.gene!='__matrix__'].groupby(['sample','method']):
  for k in ['L1','SSE','relL1','relL2']:
   p=df.pivot(index='gene',columns='grid',values=k)
   for x,y in itertools.combinations(p.columns,2):ranks.append(dict(sample=g,method=m,metric=k,grid_a=x,grid_b=y,spearman=p[x].corr(p[y],method='spearman')))
 strata=pd.DataFrame(rr);wr(strata,dest/(prefix+'abundance_strata.tsv'));wr(cont,dest/(prefix+'abundance_dependence.tsv'));wr(ranks,dest/(prefix+'rank_stability.tsv'))
 if dest==I:
  comp=b[(b.gene=='__matrix__')&b.grid.isin([f'visium_o{o:02d}' for o in OFF])].copy();assert len(comp)==len(samples)*4;wr(comp,I/'common_offset_comparison.tsv')
if __name__=='__main__':
 full='full' in sys.argv
 with timer('I_metrics' if full else 'G_metrics'):analyze(S if full else O,I if full else G,'full_projection_' if full else 'projection_')



