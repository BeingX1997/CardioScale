from base import *
from null_engine import tert
def adjusted(c,geom,N,W,cc,gg,n,eligible):
 lib=vec(N.sum(1));valid=eligible&(lib>0);cm=c.broad_type.eq('CM').to_numpy();cover=vec(W.sum(0));area=geom.area_after_um2.to_numpy();ar=geom.aspect_ratio.to_numpy();iv=geom.raw_valid.to_numpy();hashv=pd.util.hash_pandas_object(c.cell_id,index=False).to_numpy()
 attr={'area_um2':area,'long_axis_um':geom.long_axis_um.to_numpy(),'aspect_ratio':ar,'cell_count':lib,'overlap_fraction':cover};groups=[('all','all',np.ones(len(n),bool),valid)]
 for name,x in [('area_um2',area),('aspect_ratio',ar)]:
  qa=tert(x,valid);b=(((tert(lib,valid)*3+tert(cover,valid))*2+iv)*2+cm)
  if name=='aspect_ratio':b=b*3+tert(area,valid)
  lo=np.zeros(len(c),bool);hi=lo.copy()
  for k in np.unique(b[valid]):
   v=np.flatnonzero(valid&(b==k)&(qa==0));w=np.flatnonzero(valid&(b==k)&(qa==2));m=min(len(v),len(w))
   if m:lo[v[np.argsort(hashv[v])[:m]]]=True;hi[w[np.argsort(hashv[w])[:m]]]=True
  assert lo.sum()==hi.sum()
  for label,ix in [('Q1',lo),('Q3',hi)]:groups.append(('balanced_'+name,label,ix[cc],ix))
 return groups,attr
def main():
 from null_run import runone
 for g in O:
  with timer('shape_adjusted',g):
   for o in OFF:
    for u in ['matched','inside']:runone(g,o,u,only_shape=True)
 files=[d2(g)/'shape_adjust'/f'visium_o{o:02d}_{u}/morph.tsv.gz' for g in O for o in OFF for u in ['matched','inside']];t=pd.concat([rd(p) for p in files]);t=t[t.axis!='all'].copy();t['area_SSE_residual_per_1000']=1000*div(t.residual_SSE_area,t.library);t['area_L1_residual_per_1000']=1000*div(t.residual_L1_area,t.library);wr(t,H/'conditional_morphology_contrasts.tsv')
if __name__=='__main__':main()

