from core_b import *
def runmap(g):
 d=out(g);c,ge,f,n,use=cellbasis(g);nn=n.tocoo();cc=nn.row.astype(np.int32);gg=nn.col.astype(np.int16);flat=cc.astype(np.int64)*len(f)+gg;src_n=nn.data.astype(np.int32);np.savez_compressed(d/'nodes.npz',cell=cc,gene=gg,source=src_n)
 wr(pd.DataFrame(dict(cell_idx=np.arange(len(c)),cell_id=c.cell_id,cell_type=c.broad_type,raw_geometry_valid=ge.raw_valid,usable_geometry=ge.usable,eligible=use)),d/'cell_dictionary.csv.gz');wr(f.reset_index(drop=True),d/'gene_dictionary.csv')
 nvalid=json.loads((d2(g)/'ingest.json').read_text())['valid_rows'];xy,ci,gi,inside=[np.load(d2(g)/(k+'.npy'),mmap_mode='r')[:nvalid] for k in ['xy','ci','gi','inside']]
 qs=[(o,grid(g,o),spots(g,o)[1]) for o in OFF];sums={o:sparse.csr_matrix((len(cc),2*(gr.n+1)),dtype=np.int32) for o,gr,_ in qs};unknown={o:np.zeros(gr.n,np.int64) for o,gr,_ in qs};unass={o:a.copy() for o,a in unknown.items()};excluded={o:a.copy() for o,a in unknown.items()};known=c.broad_type.ne('Unknown').to_numpy()
 for k in range(0,nvalid,500000):
  sl=slice(k,k+500000);i=ci[sl];j=gi[sl];a=i>=0;b=a&use[i];key=i[b].astype(np.int64)*len(f)+j[b];node=np.searchsorted(flat,key).astype(np.int32);assert np.array_equal(flat[node],key)
  for o,gr,_ in qs:
   si=assign(gr,xy[sl]);codes=((si[b]+1)*2+inside[sl][b]).astype(np.int32);m=sparse.coo_matrix((np.ones(len(node),np.int32),(node,codes)),shape=sums[o].shape).tocsr();sums[o]+=m
   for mask,t in [(~a,unass[o]),(a&~known[i],unknown[o]),(a&known[i]&~use[i],excluded[o])]:
    ii=si[mask&(si>=0)];t+=np.bincount(ii,minlength=gr.n)
 manifest=[];qcs=[]
 for o,gr,ok in qs:
  mat=sums.pop(o);z=mat.tocoo();idx=z.row;sp=z.col//2-1;ins=z.col%2==1;v=z.data;state=np.where(sp<0,0,np.where(ok[np.maximum(sp,0)],2,1)).astype(np.uint8);pp=d/(gridkey(o)+'_map.npz')
  np.savez_compressed(pp,node=idx.astype(np.int32),spot=sp.astype(np.int32),inside=ins,count=v.astype(np.int32),spot_state=state)
  np.savez_compressed(d/(gridkey(o)+'_exclusions.npz'),unknown=unknown[o],unassigned=unass[o],excluded_known=excluded[o])
  oknode=np.array_equal(vec(mat.sum(1)),src_n);q=sp>=0;reb=sparse.coo_matrix((v[q],(sp[q],gg[idx[q]])),shape=(gr.n,len(f))).tocsr();original=mtx(od(g,o)/'transcript_matched.npz');diff=original-reb;diff.eliminate_zeros();ninside=sparse.coo_matrix((v[ins],(cc[idx[ins]],gg[idx[ins]])),shape=n.shape).tocsr();dd=ninside-mtx(d2(g)/'Ninside.npz');dd.eliminate_zeros()
  assert oknode and diff.nnz==0 and dd.nnz==0 and int(v.sum())==int(n.sum()) and mat.has_canonical_format
  included=oknode and np.all(use[cc[idx]]);assert included
  qcs.append(dict(sample=g,offset=o,source=int(n.sum()),sum_categories=int(v.sum()),unsampled=int(v[state==0].sum()),ineligible_spot=int(v[state==1].sum()),eligible_spot=int(v[state==2].sum()),max_cell_gene_difference=int(np.max(abs(vec(mat.sum(1))-src_n),initial=0)),different_spot_gene_entries=diff.nnz,different_inside_cell_gene_entries=dd.nnz,unique_joint_keys=mat.has_canonical_format,invalid_node_cells=int((~use[cc[idx]]).sum()),status='PASS'))
  manifest.append(dict(sample=g,offset=o,file=str(pp.relative_to(R)),bytes=pp.stat().st_size,sha256=sha(pp),unique_categories=len(v),cell_gene_nodes=len(cc),source='one chunked pass through validated Phase2A coordinate arrays for all four offsets',encoding='partition by sample/offset; node links to nodes.npz cell/gene; dictionaries to source IDs; raw validity joined by cell; inside is per-category; 0 unsampled, 1 ineligible spot, 2 eligible'))
 wr(qcs,d/'mapping_qc.csv');wr(manifest,d/'mapping_manifest.csv')
if __name__=='__main__':
 for g in S:
  if not (out(g)/'mapping_manifest.csv').exists():
   with timer('L_mapping',g):runmap(g)
 wr(pd.concat([rd(out(g)/'mapping_manifest.csv') for g in S]),L/'compact_mapping_manifest.csv');wr(pd.concat([rd(out(g)/'mapping_qc.csv') for g in S]),L/'compact_mapping_conservation_qc.csv')

