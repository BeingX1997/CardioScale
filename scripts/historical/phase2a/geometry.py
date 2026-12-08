from base import *
def audit(g):
 c,X,f=dat(g);dest=d2(g);b=pd.read_csv(src(g,'*_cell_boundaries.csv.gz'));ci=pd.Index(c.cell_id).get_indexer(b.cell_id);assert (ci>=0).all()
 order=np.argsort(ci,kind='stable');ci=ci[order];xy=b[['vertex_x','vertex_y']].to_numpy()[order];size=np.bincount(ci,minlength=len(c));cut=np.r_[0,size.cumsum()];raw=np.array([shapely.Polygon(xy[cut[i]:cut[i+1]]) if n>=3 else shapely.Polygon() for i,n in enumerate(size)],object)
 pre=shapely.is_valid(raw);a=shapely.area(raw);reason=shapely.is_valid_reason(raw);pp=raw.copy()
 for i in np.flatnonzero(~pre):pp[i]=geofix(raw[i])
 new=shapely.area(pp);pos=new>0;assert (shapely.is_valid(pp)).all()
 old=pd.read_pickle(d1(g)/'polygons.pkl');oa=shapely.area(old)
 rect=shapely.minimum_rotated_rectangle(pp);ll=np.full(len(c),np.nan);ss=ll.copy();inds=np.flatnonzero(pos);coords,rx=shapely.get_coordinates(rect[inds],return_index=True);assert len(coords)==5*len(inds);dist=np.linalg.norm(np.diff(coords.reshape(-1,5,2),axis=1),axis=2);ll[inds]=dist.max(1);ss[inds]=dist.min(1)
 abnormal=pos&((a==0)|((new>2*a)&(new-a>1)));cov=shapely.covers(pp,shapely.points(c.x_centroid,c.y_centroid))
 z=pd.DataFrame(dict(sample=g,cell_id=c.cell_id,cell_type=c.broad_type,library=c.library,vertices=size,raw_valid=pre,raw_positive=a>0,invalid_reason=reason,raw_type=[p.geom_type for p in raw],repair_method=np.where(pre,'none','make_valid_then_polygonal_parts'),repaired_type=[p.geom_type for p in pp],area_before_um2=a,area_after_um2=new,area_change_um2=new-a,absolute_area_change_um2=abs(new-a),relative_area_change=div(new-a,a),abnormal_expansion=abnormal,usable=pos,centroid_covered=cov,long_axis_um=ll,aspect_ratio=div(ll,ss),phase1_area_um2=oa))
 if 'label_id' in b:z['distinct_label_ids']=b.groupby('cell_id').label_id.nunique().reindex(c.cell_id).to_numpy()
 wr(z,dest/'geom.tsv.gz');pd.to_pickle(pp,dest/'poly.pkl');pd.to_pickle(raw,dest/'raw.pkl')
 print(g,'usable',sum(pos),'different',sum(abs(new-oa)>1e-7),flush=True)
if __name__=='__main__':
 for g in S:
  if not (d2(g)/'raw.pkl').exists():
   with timer('geometry',g):audit(g)
 z=pd.concat([rd(d2(g)/'geom.tsv.gz') for g in S],ignore_index=True);wr(z,I/'polygon_repair_audit.tsv')
 rows=[]
 for g,d in z.groupby('sample'):
  for lab,m in [('all',np.ones(len(d),bool)),('initial_valid',d.raw_valid&d.usable),('repaired_valid',~d.raw_valid&d.usable),('unusable',~d.usable),('abnormal_expansion',d.abnormal_expansion)]:
   t=d[m];rows.append(dict(sample=g,subset=lab,n_cells=len(t),library=t.library.sum(),raw_invalid=(~t.raw_valid).sum(),post_unusable=(~t.usable).sum(),centroid_outside=(~t.centroid_covered).sum(),phase1_area_changed=(abs(t.area_after_um2-t.phase1_area_um2)>1e-7).sum(),different_boundary_label_ids=(t.distinct_label_ids>1).sum(),median_abs_change=t.absolute_area_change_um2.median()))
 wr(rows,I/'polygon_repair_summary.tsv')

