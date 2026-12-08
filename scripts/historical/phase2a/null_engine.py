from base import *
class Alloc:
 """Sequential conditional binomials on all nonoverlapping categories, including implicit residual."""
 def __init__(self,W,cell,n):
  w=W.tocsc(copy=True);w.eliminate_zeros();w.sort_indices();self.n=np.array(n,np.int32);self.cell=cell;self.parts=[];self.node=[];self.spot=[];self.prob=[];self.w=w
  K=np.diff(w.indptr)[cell];total=vec(w.sum(0));assert np.min(w.data,initial=0)>=-1e-9 and total.max(initial=0)<=1+1e-7
  mass=np.ones(len(n));off=0
  for j in range(K.max(initial=0)):
   ix=np.flatnonzero(K>j);e=w.indptr[cell[ix]]+j;f=np.clip(w.data[e],0,1);s=w.indices[e];cond=np.clip(f/np.maximum(mass[ix],1e-15),0,1);mass[ix]=np.maximum(0,mass[ix]-f)
   sure=cond>=1-1e-12;self.parts.append((ix,cond,sure,off));self.node.append(ix);self.spot.append(s);self.prob.append(f);off+=len(ix)
  self.node=np.concatenate(self.node) if off else np.array([],int);self.spot=np.concatenate(self.spot) if off else np.array([],int);self.prob=np.concatenate(self.prob) if off else np.array([],float);self.total=off
 def draw(self,rng,verify=False):
  left=self.n.copy();out=np.empty(self.total,np.int32)
  for ix,cond,sure,off in self.parts:
   val=left[ix].copy();pos=(~sure)&(val>0)&(cond>0);val[~sure&~pos]=0;val[pos]=rng.binomial(val[pos],cond[pos]);left[ix]-=val;out[off:off+len(ix)]=val
  if verify:
   assert (left>=0).all() and np.array_equal(np.bincount(self.node,weights=out,minlength=len(left)).astype(np.int64)+left,self.n)
  return out,left
def binarr(k,v,n):return np.bincount(k,weights=v,minlength=n)
def metrics(X,A,C):
 e=A-X;d=C-X
 a=abs(e).sum(0);c=abs(d).sum(0);s=(e*e).sum(0);t=(d*d).sum(0)
 return np.stack([a,c,c-a,s,t,t-s])
MET=['L1_area','L1_centroid','L1_D','SSE_area','SSE_centroid','SSE_D']
def tert(x,mask):
 u=x[mask&np.isfinite(x)];q=np.quantile(u,[1/3,2/3]);return np.where(np.isfinite(x),np.searchsorted(q,x,side='left'),-1)
def lists(c,geom,N,W,cc,gg,n,eligible):
 lib=vec(N.sum(1));valid=eligible&(lib>0);cm=c.broad_type.eq('CM').to_numpy();cover=vec(W.sum(0));w=W.tocsc();k=np.diff(w.indptr);cross=(k>1)|((cover>1e-9)&(cover<1-1e-9))
 fields={'area_um2':geom.area_after_um2.to_numpy(),'long_axis_um':geom.long_axis_um.to_numpy(),'aspect_ratio':geom.aspect_ratio.to_numpy(),'cell_count':lib,'overlap_fraction':cover}
 groups=[('all','all',np.ones(len(n),bool),np.ones(len(c),bool))]
 def add(axis,label,mask):groups.append((axis,label,mask[cc],mask))
 for name,mask in [('CM',cm),('Non-CM',~cm)]:add('type',name,mask&valid)
 for name,x in fields.items():
  lab=tert(x,valid)
  for i in range(3):add(name,'Q'+str(i+1),(lab==i)&valid)
 for name,x in [('boundary_crossing',cross),('raw_geometry_valid',geom.raw_valid.to_numpy())]:
  for i in [False,True]:add(name,str(i),(x==i)&valid)
 kn=tert(n,np.ones(len(n),bool))
 for j in range(3):
  b=kn==j;groups.append(('cell_gene_count','Q'+str(j+1),b,np.isin(np.arange(len(c)),np.unique(cc[b]))))
 for j in range(3):
  a=tert(fields['area_um2'],valid);ct=tert(lib,valid);ov=tert(cover,valid)
 # Balance counts of both types within occupied joint strata, including original validity.
 match=np.zeros(len(c),bool);block=(((a*3+ct)*3+ov)*2+geom.raw_valid.to_numpy());hashed=pd.util.hash_pandas_object(c.cell_id,index=False).to_numpy()
 for b in np.unique(block[valid]):
  i=np.flatnonzero(valid&(block==b)&cm);j=np.flatnonzero(valid&(block==b)&~cm);m=min(len(i),len(j))
  if m:match[i[np.argsort(hashed[i])[:m]]]=True;match[j[np.argsort(hashed[j])[:m]]]=True
 for name,mask in [('CM',cm),('Non-CM',~cm)]:add('matched_type',name,mask&match)
 return groups,fields

