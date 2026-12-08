from core import *
def main():
 rows=[];qq=[]
 for gsm in CFG["transcript_samples"]:
  with timed("transcript_filter_reconstruction",gsm):
   c,X,f=load(gsm);d=ROOT/"04_processed"/gsm;chunks=d/"transcript_chunks";chunks.mkdir(exist_ok=True)
   fmap=pd.Index(f.gene);cmap=pd.Index(c.cell_id);reb=sparse.csr_matrix(X.shape,dtype=np.int64);n=[0]*5;raw=0;validcount=0;qsum=0.;qmin=np.inf;qmax=-np.inf;bounds=np.array([np.inf,np.inf,-np.inf,-np.inf]);outside=0
   for k,t in enumerate(pd.read_csv(file(gsm,"transcripts.csv"),chunksize=250000)):
    raw+=len(t);gi=fmap.get_indexer(t.feature_name);ci=cmap.get_indexer(t.cell_id)
    q=t.qv.to_numpy();bio=gi>=0;quality=q>=CFG["qv_min"];known=np.zeros(len(t),bool);known[ci>=0]=c.original_type.to_numpy()[ci[ci>=0]]!="Unknown"
    n[0]+=int((bio&quality&known).sum());n[1]+=int((bio&quality&(ci>=0)&~known).sum());n[2]+=int((bio&quality&(ci<0)).sum());n[3]+=int((bio&~quality).sum());n[4]+=int((~bio).sum())
    keep=bio&quality;xy=t.loc[keep,["x_location","y_location"]].to_numpy(dtype=np.float32);gx=gi[keep];cx=ci[keep]
    assert np.isfinite(xy).all()
    if len(xy):bounds=np.r_[np.minimum(bounds[:2],xy.min(0)),np.maximum(bounds[2:],xy.max(0))]
    qsum+=q[keep].sum();validcount+=keep.sum();qmin=min(qmin,float(q.min()));qmax=max(qmax,float(q.max()))
    np.savez_compressed(chunks/f"chunk_{k:04d}.npz",xy=xy,gene=gx.astype(np.int16),cell=cx.astype(np.int32))
    take=cx>=0;reb+=sparse.coo_matrix((np.ones(take.sum(),dtype=np.int64),(cx[take],gx[take])),shape=X.shape).tocsr()
   diff=reb-X
   sparse.save_npz(d/"transcript_rebuilt_counts.npz",reb);np.save(d/"transcript_bounds.npy",bounds)
   rows.append(dict(sample=gsm,total_rows=raw,assigned_annotated=n[0],assigned_unknown=n[1],unassigned=n[2],quality_filtered_biological=n[3],non_gene_features_all_qv=n[4],valid_biological_transcripts=validcount,unassigned_fraction=n[2]/validcount,assigned_unknown_fraction=n[1]/validcount,mean_valid_qv=qsum/validcount,min_all_qv=qmin,max_all_qv=qmax,qv_threshold=20))
   qq.append(dict(sample=gsm,matrix_total=X.sum(),rebuilt_total=reb.sum(),absolute_difference=np.abs(diff.data).sum(),n_differing_cell_gene_entries=diff.nnz,matched_for_comparison="QV20 biological assigned annotated; reconstructed cell matrix",status="PASS" if diff.nnz==0 else "MISMATCH_USE_REBUILT"))
 write(rows,"05_results/TaskE_projection/unassigned_transcript_summary.tsv");write(qq,"03_qc/transcript_matrix_consistency.tsv")
if __name__=="__main__":main()

