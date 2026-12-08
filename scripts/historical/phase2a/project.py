from base import *
def coord_arrays(g):
 p=d2(g);meta=json.loads((p/'ingest.json').read_text());n=meta['valid_rows'];return tuple(np.load(p/(k+'.npy'),mmap_mode='r')[:n] for k in ['xy','ci','gi','inside'])
def txmat(si,genes,mask,n,ng):
 keep=(si>=0) if mask is None else ((si>=0)&mask)
 return sparse.coo_matrix((np.ones(int(keep.sum()),np.int32),(si[keep],genes[keep])),shape=(n,ng)).tocsr()
def keylist():return [f'bin_{s}' for s in [10,25,55,100]]+[f'visium_o{o:02d}' for o in OFF]+[f'visium_o{o:02d}' for o in range(16) if o not in OFF]
def work(g):
 c,X,f=dat(g);N=sparse.load_npz(d2(g)/'N.npz');xy,ci,gi,inside=coord_arrays(g);geom=rd(d2(g)/'geom.tsv.gz');p=pd.read_pickle(d2(g)/'poly.pkl');cc=c[['x_centroid','y_centroid']].to_numpy()
 good=(c.broad_type!='Unknown').to_numpy()&geom.usable.to_numpy();init=good&geom.raw_valid.to_numpy();repa=good&~init;ab=good&geom.abnormal_expansion.to_numpy();old=good&(geom.phase1_area_um2.to_numpy()>0)
 assigned=ci>=0;ma=assigned&good[ci];masks=np.load(d1(g)/'masks.npz');mask=masks['closing_20'];origin=masks['origin'];pix=float(masks['pixel_um']);FV=N.multiply(good[:,None]).tocsr()
 for key in keylist():
  od=d2(g)/'spatial'/key;od.mkdir(exist_ok=True,parents=True)
  if (od/'done.json').exists():continue
  with timer('project_'+key,g):
   gr=grid_for(g,key);idx=assign(gr,cc);si=np.empty(len(ci),np.int32)
   for l in range(0,len(si),400000):si[l:l+400000]=assign(gr,xy[l:l+400000])
   if gr.kind=='bin':assert (si>=0).all() and (idx>=0).all()
   primary=(gr.kind=='bin' or gr.offset in OFF);want=primary or g in O
   oldod=d1(g)/'spatial'/key;reuse=False
   if g in O and (oldod/'spots.tsv.gz').exists():
    sp=rd(oldod/'spots.tsv.gz');reuse=len(sp)==gr.n and np.allclose(sp[['x_um','y_um']],gr.xy)
   areas=sp.tissue_overlap_um2.to_numpy() if reuse else tissue_area(gr,mask,origin,pix)
   S0=areas/gr.unit_area>=.5
   wr(dict(x_um=gr.xy[:,0],y_um=gr.xy[:,1],tissue_overlap_um2=areas,overlap_fraction=areas/gr.unit_area),od/'spots.tsv.gz')
   if reuse:A=sparse.load_npz(oldod/'transcript_all_valid.npz')
   else:A=txmat(si,gi,None,gr.n,len(f))
   Da=txmat(si,gi,assigned,gr.n,len(f));D=txmat(si,gi,ma,gr.n,len(f));C=aggregate(idx,FV,gr.n);Ca=aggregate(idx,N,gr.n)
   qc=[];quality=[]
   def check(label,m,source,wmax=np.nan):
    tot=float(m.sum());loss=source-tot
    if gr.kind=='bin':assert abs(loss)<1e-4,(g,key,label,loss)
    else:assert loss>=-1e-5
    qc.append(dict(sample=g,grid=key,method=label,input_count=source,captured_count=tot,unsampled_count=loss,tissue_eligible_captured_count=float(m[S0].sum()),max_cell_weight=wmax,disjoint_circles=gr.kind=='visium',n_units=gr.n,eligible_units=S0.sum(),unit_area_um2=gr.unit_area,n_valid=int(np.sum(si>=0)),duplicate_count=0 if gr.kind=='visium' else np.nan))
   for n,m,s in [('transcript_all_valid',A,len(ci)),('transcript_assigned',Da,int(assigned.sum())),('centroid_assigned',Ca,int(N.sum())),('transcript_matched',D,int(ma.sum())),('centroid_matched',C,int(FV.sum()))]:
    check(n,m,s);sparse.save_npz(od/(n+'.npz'),m)
   geomt=time.perf_counter()
   if want:
    if reuse:
     W=sparse.load_npz(oldod/'polygon_weights.npz').tocsc();chg=np.flatnonzero(abs(geom.area_after_um2-geom.phase1_area_um2)>1e-7)
     if len(chg):
      sub=fast_weights(gr,p[chg]).tocoo();W=W.tocsr().multiply(~np.isin(np.arange(len(c)),chg)).tocsr()+sparse.coo_matrix((sub.data,(sub.row,chg[sub.col])),shape=W.shape).tocsr()
     W=W.tocsr();W.eliminate_zeros()
    else:W=fast_weights(gr,p)
    sums=vec(W.sum(0));assert sums.max()<=1+1e-7
    if gr.kind=='bin':assert np.allclose(sums[geom.usable],1,atol=1e-7)
    sparse.save_npz(od/'polygon_weights.npz',W);ar=W@FV;check('polygon_matched',ar,int(FV.sum()),sums.max());sparse.save_npz(od/'polygon_matched.npz',ar)
   elapsed=time.perf_counter()-geomt
   def qsub(name,cm,ref,cen,area=None):
    for lab,hat in [('centroid',cen),('area',area)]:
     if hat is None:continue
     a=profile(ref[S0],hat[S0],False).iloc[-1].to_dict()
     quality.append(dict(sample=g,grid=key,universe=name,method=lab,cells=int(cm.sum()),cell_loss=len(c)-cm.sum(),included_library=int(N[cm].sum()),library_loss=int(N.sum()-N[cm].sum()),**a))
   qsub('all_assigned',np.ones(len(c),bool),Da,Ca)
   qsub('annotated_valid_all',good,D,C,ar if want else None)
   if want and primary:
    for name,cm in [('initial_valid',init),('repaired_valid',repa),('abnormal_expansion',ab),('phase1_positive_geometry',old)]:
     m=ma&cm[ci];ref=txmat(si,gi,m,gr.n,len(f));nx=N.multiply(cm[:,None]).tocsr();qsub(name,cm,ref,aggregate(idx,nx,gr.n),W@nx)
    var=(W-W.multiply(W))@FV;vv=vec(var[S0].sum(0));b=(C-ar)[S0];ex=vec(b.multiply(b).sum(0));wr(dict(gene=f.gene,area_expected_SSE=vv,centroid_expected_SSE=vv+ex,expected_D_SSE=ex),od/'analytic.tsv.gz')
   wr(qc,od/'count.tsv');wr(quality,od/'quality.tsv');(od/'done.json').write_text(json.dumps(dict(geometry_seconds=elapsed,area=want,grid=key,phase1_original_grid_reused=bool(reuse),area_mask='Phase1 closing20 fixed for comparability',n_units=gr.n)))
if __name__=='__main__':
 for g in sys.argv[1:] or S:
  for i in range(1800):
   if (d2(g)/'ingest.json').exists():break
   time.sleep(2)
  work(g)

