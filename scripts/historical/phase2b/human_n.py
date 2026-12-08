from core_b import *
import h5py,pyarrow as pa,pyarrow.compute as ac,pyarrow.parquet as pq
from scipy import ndimage
def prepare(g):
 p=out(g);root=R/'10_cache/human';inp=lambda key:next(root.glob(g+'*xenium_'+key))
 c=pq.read_table(inp('cells.parquet')).to_pandas();b=pq.read_table(inp('cell_boundaries.parquet')).to_pandas();hfile=inp('cell_feature_matrix.h5')
 with h5py.File(hfile) as h:
  z=h['matrix'];hbar=z['barcodes'].asstr()[:];f0=pd.DataFrame(dict(feature_id=z['features/id'].asstr()[:],gene=z['features/name'].asstr()[:],type=z['features/feature_type'].asstr()[:]));x=sparse.csc_matrix((z['data'][:],z['indices'][:],z['indptr'][:]),shape=z['shape'][:]).T.tocsr()
 assert c.cell_id.is_unique and set(hbar)==set(c.cell_id);c=c.set_index('cell_id').loc[hbar].reset_index();bio=f0.type.eq('Gene Expression').to_numpy();x=x[:,bio].tocsr();f=f0[bio].reset_index(drop=True);assert f.gene.is_unique and f.feature_id.is_unique
 cid=pd.Index(c.cell_id);bi=cid.get_indexer(b.cell_id);assert (bi>=0).all();order=np.argsort(bi,kind='stable');sz=np.bincount(bi,minlength=len(c));cu=np.r_[0,sz.cumsum()];xy=b[['vertex_x','vertex_y']].to_numpy()[order];raw=np.array([shapely.Polygon(xy[cu[i]:cu[i+1]]) if k>=3 else shapely.Polygon() for i,k in enumerate(sz)],object);pre=shapely.is_valid(raw);pp=raw.copy()
 for i in np.flatnonzero(~pre):pp[i]=geofix(raw[i])
 areas=shapely.area(pp);good=areas>0; c.to_pickle(p/'cells.pkl');f.to_pickle(p/'features.pkl');pd.to_pickle(pp,p/'poly.pkl');wr(dict(cell_id=c.cell_id,raw_valid=pre,usable=good,area_after_um2=areas),p/'geom.csv.gz')
 bb=shapely.total_bounds(pp);pix=2.;origin=np.floor((bb[:2]-100)/pix)*pix;shape=np.ceil((bb[2:]+100-origin)[::-1]/pix).astype(int);rawmask=raster(pp,origin,shape,pix);dil=ndimage.distance_transform_edt(~rawmask)<=20/pix;mask=ndimage.distance_transform_edt(dil)>20/pix;np.savez_compressed(p/'mask.npz',mask=mask,origin=origin,pix=pix)
 pf=pq.ParquetFile(inp('transcripts.parquet'));cmap=pa.array(c.cell_id,type=pa.large_string());fmap=pa.array(f.gene,type=pa.large_string());bounds=bb.copy();nn=sparse.csr_matrix(x.shape,dtype=np.int32);nr=valid=un=badq=nonbio=unknown=0;chunk=p/'human_tx';chunk.mkdir(exist_ok=True)
 for i,batch in enumerate(pf.iter_batches(batch_size=250000,columns=['cell_id','feature_name','qv','x_location','y_location'])):
  get=lambda s:batch.column(batch.schema.get_field_index(s));ci=ac.fill_null(ac.index_in(get('cell_id'),value_set=cmap),-1).to_numpy();gi=ac.fill_null(ac.index_in(get('feature_name'),value_set=fmap),-1).to_numpy();q=get('qv').to_numpy();keep=(q>=20)&(gi>=0);nr+=len(q);valid+=keep.sum();badq+=((q<20)&(gi>=0)).sum();nonbio+=(gi<0).sum();un+=(keep&(ci<0)).sum();unknown+=np.sum((ci<0)&np.asarray(ac.not_equal(get('cell_id'),'UNASSIGNED')));xyz=np.c_[get('x_location').to_numpy(),get('y_location').to_numpy()]
  assert np.isfinite(xyz[keep]).all();bounds=np.r_[np.minimum(bounds[:2],xyz[keep].min(0)),np.maximum(bounds[2:],xyz[keep].max(0))];k=keep&(ci>=0);nn+=aggregate_tx(ci[k],gi[k],len(c),len(f)).astype(np.int32);k&=good[ci];np.savez(chunk/(f'{i:04d}.npz'),xy=xyz[k].astype(np.float32),gene=gi[k].astype(np.int16))
 diff=nn-x;diff.eliminate_zeros();np.save(p/'bounds.npy',bounds);sparse.save_npz(p/'N.npz',nn);meta=dict(sample=g,raw_rows=nr,valid=valid,nonpanel=nonbio,bio_below_QV20=badq,unassigned=un,unknown_non_sentinel=unknown,assigned_rebuilt=int(nn.sum()),published=int(x.sum()),differing_entries=diff.nnz,matrix_L1=int(abs(diff).sum()),genes=len(f),n_cells=len(c),invalid_initial=(~pre).sum(),unusable=(~good).sum(),matched=int(nn[good].sum()),coord_unit='micrometre',n_rowgroups=pf.num_row_groups)
 assert nr==valid+badq+nonbio and nn.sum()+un==valid;writej(meta,p/'human_input.json')
def project(g,o):
 p=out(g);d=od(g,o);d.mkdir(exist_ok=True,parents=True);c,ge,f,n,use=cellbasis(g);pp=pd.read_pickle(p/'poly.pkl');m=np.load(p/'mask.npz');gr=grid(g,o);areas=tissue_area(gr,m['mask'],m['origin'],float(m['pix']));ok=areas/gr.unit_area>=.5;wr(dict(x_um=gr.xy[:,0],y_um=gr.xy[:,1],overlap_fraction=areas/gr.unit_area,tissue_area_um2=areas),d/'spots.csv.gz')
 w=polygon_weights(gr,pp);w.eliminate_zeros();a=w@n;cen=aggregate(assign(gr,c[['x_centroid','y_centroid']].to_numpy()),n,gr.n);y=sparse.csr_matrix((gr.n,len(f)),dtype=np.int32)
 for fn in sorted((p/'human_tx').glob('*.npz')):
  with np.load(fn) as z:y+=aggregate_tx(assign(gr,z['xy']),z['gene'],gr.n,len(f)).astype(np.int32)
 for mat,name in [(y,'transcript_matched'),(a,'polygon_matched'),(cen,'centroid_matched'),(w,'polygon_weights')]:sparse.save_npz(d/(name+'.npz'),mat)
 y=y[ok];a=a[ok];cen=cen[ok];w=w[ok];v=(w-w.multiply(w))@n;v.data=np.maximum(0,v.data);r=calc(y,a,cen,v);assert np.isclose(r['D_obs'],r['D_null']+r['cross_term']);wr([{**r,'sample':g,'offset':o,'spots':ok.sum(),'genes':len(f),'support':'QV20 assigned, all cell types, positive repaired geometry, tissue>=50%'}],d/'risk.csv')
 rows=[]
 for z,name in [(a,'area'),(cen,'centroid'),(sparse.csr_matrix(y.shape),'zero')]:
  t=profile(y,z);t['method']=name;t['gene']=list(f.gene)+['__matrix__'];t['feature_id']=list(f.feature_id)+['__matrix__'];t['sample']=g;t['offset']=o;t['spots']=ok.sum();pred=z.copy();pred.eliminate_zeros();t['predicted_zero_fraction']=1-np.r_[vec((pred>0).sum(0)),(pred>0).nnz]/t.n.to_numpy();t['observed_zero_fraction']=1-np.r_[vec((y>0).sum(0)),(y>0).nnz]/t.n.to_numpy();rows.append(t)
 wr(pd.concat(rows),d/'metrics.csv.gz');writej(dict(status='complete',max_cell_weight=float(vec(mtx(d/'polygon_weights.npz').sum(0)).max())),d/'done.json')
def finish():
 ds=[od(g,o) for g in EXT for o in OFF];a=pd.concat([rd(d/'metrics.csv.gz') for d in ds]);wr(a,N/'external_projection_metrics.csv');risk=pd.concat([rd(d/'risk.csv') for d in ds]);wr(risk,N/'external_analytic_risk.csv');wr(risk[['sample','offset','D_obs','D_null','cross_term','eta','cosine','cancellation','parallel_energy_fraction']],N/'external_cross_terms.csv');p=a.pivot(index=['sample','offset','gene','feature_id'],columns='method',values=['ref','L1','SSE','relL1','relL2','bias','predicted_zero_fraction','observed_zero_fraction','spatial_spearman']);p.columns=['_'.join(t) for t in p.columns];p=p.reset_index();p['stratum']=nameset(p.ref_area);p['D_L1']=p.L1_centroid-p.L1_area;p['D_SSE']=p.SSE_centroid-p.SSE_area;p['C_gain_over_zero_L1']=p.L1_zero-p.L1_centroid;p['A_gain_over_zero_L1']=p.L1_zero-p.L1_area;wr(p,N/'external_zero_baseline.csv')
 rows=[]
 for (g,o),v in p[p.gene!='__matrix__'].groupby(['sample','offset']):
  for label,sel in [(k,v.stratum==k) for k in ['<20','20-99','100-499','500-999','1000-4999','5000+']]+[('>=20',v.ref_area>=20),('all',np.ones(len(v),bool))]:
   z=v[sel];rows.append(dict(sample=g,offset=o,stratum=label,genes=len(z),area_wins_L1=(z.D_L1>1e-9).mean(),area_wins_SSE=(z.D_SSE>1e-9).mean(),centroid_beats_zero_L1=(z.C_gain_over_zero_L1>1e-9).mean(),area_beats_zero_L1=(z.A_gain_over_zero_L1>1e-9).mean(),equal_mean_relL1_area=z.relL1_area.mean(),equal_mean_relL1_centroid=z.relL1_centroid.mean(),equal_mean_relL2_area=z.relL2_area.mean(),equal_mean_relL2_centroid=z.relL2_centroid.mean(),D_L1=z.D_L1.sum(),D_SSE=z.D_SSE.sum()))
 wr(rows,N/'external_abundance_dependence.csv');wr([json.loads((out(g)/'human_input.json').read_text()) for g in EXT],N/'external_data_integrity_qc.csv')
if __name__=='__main__':
 for g in EXT:
  if not (out(g)/'human_input.json').exists():
   with timer('N_ingest',g):prepare(g)
  for o in OFF:
   if not (od(g,o)/'done.json').exists():
    with timer('N_projection',g,o):project(g,o)
 finish()

