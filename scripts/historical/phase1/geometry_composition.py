from core import *
import shapely
from shapely.geometry import Polygon
from scipy import ndimage
from scipy.spatial import Delaunay
from scipy.stats import spearmanr
from PIL import Image,ImageDraw
def raster(polys,origin,shape,pix):
 im=Image.new("1",(int(shape[1]),int(shape[0])),0);draw=ImageDraw.Draw(im)
 for p in polys:
  if p.is_empty:continue
  for z in (p.geoms if hasattr(p,"geoms") else [p]):
   if z.geom_type!="Polygon":continue
   xy=(np.asarray(z.exterior.coords)-origin)/pix-.5
   draw.polygon([tuple(x) for x in xy],fill=1)
   for h in z.interiors:draw.polygon([tuple(x) for x in (np.asarray(h.coords)-origin)/pix-.5],fill=0)
 return np.array(im,dtype=bool)
def topology(mask,pix):
 labs,n=ndimage.label(mask);outside=~mask
 hl,hn=ndimage.label(outside)
 border=np.unique(np.r_[hl[0],hl[-1],hl[:,0],hl[:,-1]])
 sizes=np.bincount(hl.ravel())*pix**2
 holes=np.setdiff1d(np.arange(1,hn+1),border)
 return dict(components=n,holes=len(holes),large_holes_gt_10000_um2=int((sizes[holes]>10000).sum()),largest_hole_um2=float(sizes[holes].max()) if len(holes) else 0)
def main():
 summaries=[];pqc=[];relations=[];metrics=[];sens=[]
 for gsm in SAMPLES:
  with timed("geometry_composition",gsm):
   d=ROOT/"04_processed"/gsm;cells,X,features=load(gsm)
   b=pd.read_csv(file(gsm,"cell_boundaries.csv"))
   groups={k:g[["vertex_x","vertex_y"]].to_numpy() for k,g in b.groupby("cell_id",sort=False)}
   polys=[];issues=[]
   for cid in cells.cell_id:
    xy=groups.get(cid);p=Polygon(xy) if xy is not None and len(xy)>=3 else Polygon()
    valid=p.is_valid
    if not valid:p=shapely.make_valid(p)
    parts=[z for z in shapely.get_parts(p) if z.geom_type=="Polygon"]
    p=shapely.union_all(parts) if parts else Polygon()
    polys.append(p);issues.append(dict(cell_id=cid,original_valid=valid,empty=p.is_empty,area_um2=p.area))
   a=np.array(polys,dtype=object);areas=shapely.area(a)
   pd.to_pickle(a,d/"polygons.pkl")
   cells["polygon_area"]=areas
   long=[]
   for p in a:
    r=p.minimum_rotated_rectangle
    long.append(np.max(np.linalg.norm(np.diff(np.asarray(r.exterior.coords),axis=0),axis=1)) if r.geom_type=="Polygon" and not r.is_empty else np.nan)
   cells["long_axis_um"]=long;cells.to_pickle(d/"cells.pkl")
   write(issues,f"03_qc/{gsm}_polygon_qc.tsv")
   pqc.append(dict(sample=gsm,n_cells=len(a),invalid_original=sum(not v["original_valid"] for v in issues),empty=sum(v["empty"] for v in issues),missing_polygon=sum(cid not in groups for cid in cells.cell_id),median_polygon_area_um2=np.median(areas),median_reported_cell_area_um2=cells.cell_area.median(),centroid_outside_polygon=int((~shapely.covers(a,shapely.points(cells.x_centroid,cells.y_centroid))).sum())))
   bounds=shapely.total_bounds(a);pix=CFG["pixel_um"]
   origin=np.floor((bounds[:2]-100)/pix)*pix
   shape=np.ceil((bounds[2:]+100-origin)[::-1]/pix).astype(int)
   initial=raster(a,origin,shape,pix)
   masks={"cell_support":initial}
   for r in CFG["closing_radii_um"]:
    dil=ndimage.distance_transform_edt(~initial)<=r/pix
    masks[f"closing_{r}"]=ndimage.distance_transform_edt(dil)>r/pix
   pts=cells[["x_centroid","y_centroid"]].to_numpy();tri=Delaunay(pts);v=pts[tri.simplices]
   e=np.linalg.norm(v[:,1]-v[:,0],axis=1);f=np.linalg.norm(v[:,2]-v[:,1],axis=1);g=np.linalg.norm(v[:,0]-v[:,2],axis=1)
   cross=np.abs((v[:,1,0]-v[:,0,0])*(v[:,2,1]-v[:,0,1])-(v[:,1,1]-v[:,0,1])*(v[:,2,0]-v[:,0,0]))
   rad=np.divide(e*f*g,2*cross,out=np.full_like(e,np.inf),where=cross>0)
   alpha=shapely.union_all(shapely.polygons(v[rad<CFG["alpha_circumradius_um"]]))
   masks["alpha_R100"]=raster([alpha],origin,shape,pix)
   for name,mask in masks.items():
    summaries.append(dict(sample=gsm,method=name,area_um2=int(mask.sum())*pix**2,area_mm2=mask.sum()*pix**2/1e6,pixel_um=pix,hole_fill=False,**topology(mask,pix)))
   np.savez_compressed(d/"masks.npz",origin=origin,pixel_um=pix,**masks)
   primary=masks["closing_20"].sum()*pix**2/1e6
   sens.append(dict(sample=gsm,primary_area_mm2=primary,closing_range_relative_to_primary=(masks["closing_40"].sum()-masks["closing_10"].sum())/masks["closing_20"].sum(),alpha_to_primary=masks["alpha_R100"].sum()/masks["closing_20"].sum(),density_cells_per_mm2=len(cells)/primary))
   for level in ["original_type","broad_type"]:
    for ct,ix in cells.groupby(level).groups.items():
     ix=np.array(list(ix));sub=cells.loc[ix];N=len(ix);L=sub.library.sum()
     metrics.append(dict(sample=gsm,level=level,cell_type=ct,N=N,p=N/len(cells),M=L/N,w=L/cells.library.sum(),w_minus_p=L/cells.library.sum()-N/len(cells),density_per_mm2=N/primary,median_area_um2=sub.cell_area.median(),median_polygon_area_um2=sub.polygon_area.median(),median_long_axis_um=sub.long_axis_um.median(),median_library=sub.library.median(),zero_library_fraction=sub.library.eq(0).mean(),total_library=L))
     relations.append(dict(sample=gsm,level=level,cell_type=ct,n_cells=N,spearman_area_library=spearmanr(sub.cell_area,sub.library).statistic if N>2 else np.nan,spearman_longaxis_library=spearmanr(sub.long_axis_um,sub.library,nan_policy="omit").statistic if N>2 else np.nan))
 write(summaries,"05_results/TaskA_geometry/tissue_mask_summary.tsv");write(sens,"05_results/TaskA_geometry/tissue_mask_sensitivity.tsv");write(pqc,"05_results/TaskA_geometry/polygon_qc.tsv");write(summaries,"05_results/TaskA_geometry/tissue_geometry_metrics.tsv")
 write(metrics,"05_results/TaskB_composition/cell_type_sample_metrics.tsv");write(metrics,"05_results/TaskB_composition/cell_abundance_vs_transcript_fraction.tsv");write(relations,"05_results/TaskB_composition/cell_size_transcript_relationship.tsv")
if __name__=="__main__":main()

