from core import *
import gzip,re,importlib.metadata
from scipy.io import mmread
def main():
 records=[];identity=[];qc=[];mapping=[]
 for gsm in SAMPLES:
  with timed("integrity_and_processing",gsm):
   for f in sorted((SRC/gsm).glob("*.gz")):
    n=0
    with gzip.open(f,"rb") as stream:
     for b in iter(lambda:stream.read(8*1024*1024),b""):n+=len(b)
    records.append(dict(sample=gsm,path=str(f),filename=f.name,size_bytes=f.stat().st_size,sha256=sha(f),uncompressed_bytes=n,validation="gzip_full_EOF_CRC_PASS",source_url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{f.name}"))
   txt=(ROOT/"01_manifest"/f"{gsm}.soft.txt").read_text(encoding="utf8")
   def val(key):return re.findall(r"^!Sample_"+key+r" = (.*)$",txt,re.M)
   title=val("title")[0];day=int(re.search(r"day (\d+)",title).group(1))
   cond="Sham" if "Sham" in title else "D"+str(day)
   assert "Sham" in title or "Cryoablation" in title
   slide=re.search(r"slide (\d+)",title)
   identity.append(dict(sample=gsm,title=title,condition=cond,timepoint_days=day,tissue=val("source_name_ch1")[0],injury_model="Sham" if cond=="Sham" else "Cryoablation",animal_id="unknown",section_id="unknown",slide_id=slide.group(1) if slide else "unknown",experimental_batch="unknown",submission_date=val("submission_date")[0],platform=val("platform_id")[0],assay_version="unknown",annotation_version="NiCo; version unknown",gene_panel="475 genes per GEO; actual feature audit below",statistical_unit="GSM exploratory"))
   cells=pd.read_csv(file(gsm,"cells.csv"),dtype={"cell_id":str})
   bc=pd.read_csv(file(gsm,"barcodes.tsv"),sep="\t",header=None)[0].astype(str)
   feat=pd.read_csv(file(gsm,"features.tsv"),sep="\t",header=None,names=["feature_id","gene","feature_type"])
   mat=mmread(str(file(gsm,"matrix.mtx"))).tocsr()
   assert mat.shape==(len(feat),len(bc));assert not bc.duplicated().any();assert not cells.cell_id.duplicated().any()
   assert not feat.feature_id.duplicated().any()
   assert np.isfinite(mat.data).all() and (mat.data>=0).all()
   cells=cells.set_index("cell_id").loc[bc].reset_index()
   assert np.isfinite(cells[["x_centroid","y_centroid"]]).all().all()
   ann=pd.read_csv(file(gsm,"annotation"));types=pd.read_csv(file(gsm,"types"))
   assert not ann.iloc[:,0].duplicated().any()
   ctmap=dict(zip(types.iloc[:,0],types.iloc[:,1]))
   annmap=dict(zip(ann.iloc[:,0].astype(str),ann.iloc[:,1].map(ctmap)))
   cells["original_type"]=cells.cell_id.map(annmap).fillna("Unknown")
   cells["broad_type"]=cells.original_type.map(broad)
   valid=feat.feature_type.eq("Gene Expression")
   features=feat[valid].reset_index(drop=True)
   X=mat[valid.to_numpy()].T.tocsr();X.sum_duplicates()
   cells["library"]=np.asarray(X.sum(axis=1)).ravel()
   d=ROOT/"04_processed"/gsm;d.mkdir(exist_ok=True)
   cells.to_pickle(d/"cells.pkl");features.to_pickle(d/"features.pkl");sparse.save_npz(d/"counts.npz",X)
   qc.append(dict(sample=gsm,n_cells=len(cells),n_features=len(feat),n_biological_genes=len(features),n_non_gene_features=(~valid).sum(),n_annotated=cells.original_type.ne("Unknown").sum(),annotation_coverage=cells.original_type.ne("Unknown").mean(),zero_library_fraction=cells.library.eq(0).mean(),biological_transcripts=X.sum(),matrix_cells_transcript_count_abs_difference=np.abs(cells.library-cells.transcript_counts).sum(),duplicate_symbols=features.gene.duplicated().sum(),unmapped_annotation_barcodes=(~ann.iloc[:,0].astype(str).isin(bc)).sum(),x_min=cells.x_centroid.min(),x_max=cells.x_centroid.max(),y_min=cells.y_centroid.min(),y_max=cells.y_centroid.max()))
   for x in cells.original_type.unique():mapping.append(dict(sample=gsm,original_type=x,broad_type=broad(x)))
 write(records,"01_manifest/data_manifest.tsv");write(records,"03_qc/file_integrity_report.tsv")
 write(identity,"01_manifest/sample_manifest.tsv");write(identity,"01_manifest/sample_identity_audit.tsv")
 write(qc,"03_qc/basic_qc.tsv");write(mapping,"05_results/TaskB_composition/cell_type_mapping.tsv")
 panels=[tuple(load(g)[2].feature_id) for g in SAMPLES];assert len(set(panels))==1
 write([dict(all_samples_same_ordered_gene_panel=True,n_genes=len(panels[0]))],"03_qc/panel_qc.tsv")
 versions={m:importlib.metadata.version(m) for m in ["numpy","pandas","scipy","shapely","matplotlib","psutil","Pillow"]}
 (ROOT/"01_manifest/environment.json").write_text(json.dumps(dict(python=sys.version,packages=versions),indent=2))
 print(pd.DataFrame(qc).to_string(index=False),flush=True)
if __name__=="__main__":main()

