from base import *
import pyarrow as pa,pyarrow.compute as ac,pyarrow.parquet as pq
def ingest(g):
 c,X,f=dat(g);p=d2(g);known=c.broad_type.ne('Unknown').to_numpy();nraw=0;nq=0;nb=0;unknownid=0
 if g in L:
  source=next((R/'10_cache').glob(g+'*.parquet'));pf=pq.ParquetFile(source);nmax=pf.metadata.num_rows
  def batches():
   nonlocal nq,nb,nraw,unknownid
   cmap=pa.array(c.cell_id,type=pa.large_string());fmap=pa.array(f.gene,type=pa.large_string())
   for batch in pf.iter_batches(batch_size=262144,columns=['cell_id','feature_name','qv','x_location','y_location','is_gene']):
    get=lambda s:batch.column(batch.schema.get_field_index(s));gi=ac.fill_null(ac.index_in(get('feature_name'),value_set=fmap),-1).to_numpy();ci=ac.fill_null(ac.index_in(get('cell_id'),value_set=cmap),-1).to_numpy();q=get('qv').to_numpy();bio=gi>=0;ok=bio&(q>=20);unknownid+=int(np.sum((ci<0)&np.asarray(ac.not_equal(get('cell_id'),'UNASSIGNED'))));nraw+=len(q);nq+=int((bio&~ok).sum());nb+=int((~bio).sum())
    yield np.c_[get('x_location').to_numpy()[ok],get('y_location').to_numpy()[ok]],ci[ok],gi[ok]
 else:
  source=src(g,'*transcripts.csv.gz');old=rd(P/'05_results/TaskE_projection/unassigned_transcript_summary.tsv').set_index('sample').loc[g];nmax=int(old.valid_biological_transcripts);nraw=old.total_rows;nq=old.quality_filtered_biological;nb=old.non_gene_features_all_qv
  def batches():
   for fn in sorted((d1(g)/'transcript_chunks').glob('chunk_*.npz')):
    with np.load(fn) as z:yield z['xy'],z['cell'],z['gene']
 cols=dict(xy=('float32',(nmax,2)),ci=('int32',(nmax,)),gi=('int16',(nmax,)),inside=('bool',(nmax,)))
 out={k:np.lib.format.open_memmap(p/(k+'.npy'),mode='w+',dtype=v[0],shape=v[1]) for k,v in cols.items()}
 geom=rd(p/'geom.tsv.gz');pp=pd.read_pickle(p/'poly.pkl');raw=pd.read_pickle(p/'raw.pkl')
 for a in [pp,raw]:shapely.prepare(a)
 pos=geom.usable.to_numpy();init=geom.raw_valid.to_numpy();cent=geom.centroid_covered.to_numpy();rb=sparse.csr_matrix(X.shape,dtype=np.int64);inc=rb.copy();n=0;tot=np.zeros(14,np.int64);bounds=shapely.total_bounds(pp)
 for xy,ci,gi in batches():
  assert np.isfinite(xy).all();assigned=ci>=0;good=assigned&pos[ci];ann=assigned&known[ci];match=good&ann
  inside=np.zeros(len(ci),bool);k=np.flatnonzero(good);inside[k]=shapely.intersects_xy(pp[ci[k]],xy[k,0],xy[k,1])
  repair=assigned&~init[ci];j=np.flatnonzero(repair);rawin=np.zeros(len(ci),bool);rawin[j]=shapely.intersects_xy(raw[ci[j]],xy[j,0],xy[j,1]);near=np.zeros(len(ci),bool)
  if len(j):
   # distance to the originally invalid ring boundary; empty raw paths excluded by the predicate
   near[j]=shapely.dwithin(shapely.boundary(raw[ci[j]]),shapely.points(xy[j]),1.0)
  tot+=np.array([sum(assigned),sum(ann),sum(match),sum(match&inside),sum(good&~inside),sum(repair),sum(repair&(rawin!=inside)),sum(near),sum(match&~cent[ci]),sum(assigned&~pos[ci]),sum(ann&~pos[ci]),sum(~assigned),sum(inside),sum(match&repair&(rawin!=inside))],dtype=np.int64)
  for key,val in [('xy',xy),('ci',ci),('gi',gi),('inside',inside)]:out[key][n:n+len(ci)]=val
  rb+=aggregate_tx(ci[assigned],gi[assigned],len(c),len(f));u=inside&ann;inc+=aggregate_tx(ci[u],gi[u],len(c),len(f))
  bounds=np.r_[np.minimum(bounds[:2],xy.min(0)),np.maximum(bounds[2:],xy.max(0))];n+=len(ci)
 for a in out.values():a.flush()
 diff=rb-X;diff.eliminate_zeros();np.save(p/'bounds.npy',bounds);sparse.save_npz(p/'N.npz',rb);sparse.save_npz(p/'Ninside.npz',inc)
 keys='assigned annotated_assigned matched matched_inside assigned_valid_polygon_outside assigned_originally_invalid containment_changed invalid_boundary_within_1um matched_centroid_outside assigned_unusable_polygon annotated_unusable_polygon unassigned assigned_inside matched_containment_changed'.split()
 report=dict(sample=g,cohort=co(g),source=str(source),format='Parquet.gz' if g in L else 'CSV.gz (verified Phase1 coordinate chunks)',source_sha256=sha(source),raw_rows=int(nraw),valid_rows=n,qv_min=20,excluded_bio_qv_below20=int(nq),excluded_nonpanel=int(nb),n_features=len(f),unknown_non_sentinel_cell_ids=unknownid if g in L else None,published_matrix_total=int(X.sum()),rebuilt_assigned_total=int(rb.sum()),differing_cell_gene_entries=diff.nnz,matrix_L1=int(abs(diff).sum()),coordinates='micrometre',x_min=float(bounds[0]),y_min=float(bounds[1]),x_max=float(bounds[2]),y_max=float(bounds[3]),**dict(zip(keys,map(int,tot))))
 (p/'ingest.json').write_text(json.dumps(report,indent=2));print(g,'valid',n,'difference',diff.nnz,flush=True)
if __name__=='__main__':
 for g in S:
  if not (d2(g)/'ingest.json').exists():
   with timer('ingest',g):ingest(g)
 z=pd.DataFrame([json.loads((d2(g)/'ingest.json').read_text()) for g in S]);wr(z,I/'full_transcript_manifest.tsv');wr(z,H/'transcript_polygon_support_audit.tsv')

