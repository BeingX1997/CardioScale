from core import *
import shapely
from scipy.stats import rankdata
class Grid:
 def __init__(self,kind,scale,bounds,offset=0):
  self.kind=kind;self.scale=scale;self.offset=offset
  self.basis=np.array([[100.,0.],[50.,50*np.sqrt(3)]])
  self.origin=(offset//4/4)*self.basis[0]+(offset%4/4)*self.basis[1] if kind=="visium" else np.zeros(2)
  corners=np.array([[bounds[0],bounds[1]],[bounds[0],bounds[3]],[bounds[2],bounds[1]],[bounds[2],bounds[3]]])
  uv=(corners-self.origin)@np.linalg.inv(self.basis) if kind=="visium" else corners/scale
  self.lo=np.floor(uv.min(0)).astype(int)-2;hi=np.ceil(uv.max(0)).astype(int)+2
  self.shape=hi-self.lo+1;self.n=int(np.prod(self.shape))
  ii,jj=np.meshgrid(np.arange(self.lo[0],hi[0]+1),np.arange(self.lo[1],hi[1]+1),indexing="ij")
  self.ij=np.c_[ii.ravel(),jj.ravel()]
  self.xy=self.ij@self.basis+self.origin if kind=="visium" else (self.ij+.5)*scale
  self.unit_area=np.pi*27.5**2 if kind=="visium" else scale**2
  self.key=f"visium_o{offset:02d}" if kind=="visium" else f"bin_{scale}"
 def assign(self,xy):
  if self.kind=="bin":
   uv=np.floor(xy/self.scale).astype(int);valid=np.ones(len(xy),bool)
  else:
   z=(xy-self.origin)@np.linalg.inv(self.basis);base=np.floor(z).astype(int);best=np.full(len(xy),np.inf);uv=base.copy()
   for delta in [[0,0],[1,0],[0,1],[1,1]]:
    cand=base+delta;cent=cand@self.basis+self.origin;ds=((xy-cent)**2).sum(1);take=ds<best;uv[take]=cand[take];best[take]=ds[take]
   valid=best<=27.5**2
  ij=uv-self.lo;valid&=(ij>=0).all(1)&(ij<self.shape).all(1)
  out=ij[:,0]*self.shape[1]+ij[:,1];out[~valid]=-1
  return out
 def polygons(self):
  if self.kind=="visium":return shapely.buffer(shapely.points(self.xy),27.5,quad_segs=32)
  x,y=self.xy.T;s=self.scale/2
  return shapely.box(x-s,y-s,x+s,y+s)
def aggregate(index,X,n):
 valid=index>=0
 W=sparse.coo_matrix((np.ones(valid.sum()),(index[valid],np.flatnonzero(valid))),shape=(n,X.shape[0])).tocsr()
 return W@X
def aggregate_tx(index,genes,n,ng):
 valid=index>=0
 return sparse.coo_matrix((np.ones(valid.sum(),dtype=np.int64),(index[valid],genes[valid])),shape=(n,ng)).tocsr()
def tissue_area(grid,mask,origin,pix):
 out=np.zeros(grid.n)
 yy,xx=np.nonzero(mask)
 for lo in range(0,len(xx),250000):
  xy=np.c_[xx[lo:lo+250000],yy[lo:lo+250000]]*pix+origin+pix/2;idx=grid.assign(xy);out+=np.bincount(idx[idx>=0],minlength=grid.n)*pix**2
 return out
def polygon_weights(grid,polys):
 units=grid.polygons();tree=shapely.STRtree(units);ci,si=tree.query(polys,predicate="intersects")
 a=shapely.area(polys);good=a[ci]>0;ci=ci[good];si=si[good]
 weight=shapely.area(shapely.intersection(polys[ci],units[si]))/a[ci]
 W=sparse.coo_matrix((weight,(si,ci)),shape=(grid.n,len(polys))).tocsr()
 sums=np.asarray(W.sum(0)).ravel();assert (sums<=1+1e-7).all()
 if grid.kind=="bin":assert np.allclose(sums[a>0],1,atol=1e-7)
 return W
def correlation_matrix(values,control=None,rank=True):
 a=np.column_stack([rankdata(values[:,i]) for i in range(values.shape[1])]) if rank else values.astype(float)
 if control is not None:
  z=rankdata(control) if rank else control
  design=np.c_[np.ones(len(z)),z];a=a-design@np.linalg.lstsq(design,a,rcond=None)[0]
 with np.errstate(invalid="ignore",divide="ignore"):return np.corrcoef(a,rowvar=False)
def summarize(X,area,threshold,grid):
 eligible=area/grid.unit_area>=threshold;A=X[eligible].tocsr();ar=area[eligible]/1e6
 lib=np.asarray(A.sum(1)).ravel();nz=lib>0;norm=A[nz].multiply((10000/lib[nz])[:,None]).tocsr();norm.data=np.log1p(norm.data)
 mean=np.asarray(norm.mean(0)).ravel() if nz.any() else np.full(X.shape[1],np.nan)
 med=np.full(X.shape[1],np.nan)
 if nz.any():
  for lo in range(0,X.shape[1],32):med[lo:lo+32]=np.median(norm[:,lo:lo+32].toarray(),axis=0)
 raw=np.asarray(A.mean(0)).ravel() if len(lib) else np.full(X.shape[1],np.nan)
 density=np.asarray(A.multiply((1/ar)[:,None]).mean(0)).ravel() if len(lib) else raw
 return dict(n_eligible=int(eligible.sum()),zero_library_fraction=float((~nz).mean()) if len(lib) else np.nan,low_library_lt20_fraction=float((lib<20).mean()) if len(lib) else np.nan,n_normalizable=int(nz.sum())),raw,density,mean,med

