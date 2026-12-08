"""CardioScale utilities. All writes are contained in the configured output workspace."""
from pathlib import Path
import sys,os,json,time,hashlib,contextlib
ROOT=Path(__file__).resolve().parents[1]
# Dependencies are supplied by the active environment.
os.environ["MPLCONFIGDIR"]=str(ROOT/"10_cache/matplotlib")
os.environ["TMP"]=os.environ["TEMP"]=str(ROOT/"10_cache")
import numpy as np,pandas as pd
from scipy import sparse
import psutil
CFG=json.loads((ROOT/"00_protocol/config.json").read_text(encoding="utf-8-sig"))
SRC=(ROOT/"00_protocol"/CFG["source"]).resolve()
SAMPLES=list(CFG["mouse_sections"])
def write(df,path):
 p=ROOT/path;p.parent.mkdir(parents=True,exist_ok=True)
 pd.DataFrame(df).to_csv(p,sep="\t",index=False)
def file(gsm,kind):
 pats={"annotation":"*nico_annotation_cluster*.gz","types":"*nico_annotation_ct_name*.gz"}
 fs=list((SRC/gsm).glob(pats.get(kind,"*_"+kind+".gz")))
 if len(fs)!=1: raise ValueError((gsm,kind,fs))
 return fs[0]
def sha(p):
 h=hashlib.sha256()
 with open(p,"rb") as f:
  for b in iter(lambda:f.read(8*1024*1024),b""): h.update(b)
 return h.hexdigest()
def load(gsm):
 d=ROOT/"04_processed"/gsm
 return pd.read_pickle(d/"cells.pkl"),sparse.load_npz(d/"counts.npz"),pd.read_pickle(d/"features.pkl")
@contextlib.contextmanager
def timed(task,gsm="all"):
 t=time.time();status="COMPLETED"
 try: yield
 except Exception:
  status="FAILED";raise
 finally:
  info=psutil.Process().memory_info()
  row=dict(task=task,sample=gsm,seconds=time.time()-t,peak_working_set_bytes=getattr(info,"peak_wset",info.rss),status=status)
  with open(ROOT/"08_logs/runtime.jsonl","a",encoding="utf8") as f:f.write(json.dumps(row)+"\n")
  print(row,flush=True)
def broad(x):
 if x.startswith("CM"): return "CM"
 if x.startswith(("EC","vEC")): return "EC"
 if x.startswith("vPericyte"): return "Pericyte"
 if "fib" in x.lower() or x.lower().startswith("fb"): return "Fibroblast"
 if "Mac" in x or "Mono" in x: return "Macrophage_monocyte"
 if "Peri" in x: return "Pericyte"
 if "SMC" in x or "Smooth" in x: return "SMC"
 if x.startswith("T_") or x=="Treg" or "T_cell" in x or "NK" in x: return "T_NK"
 if "B_cell" in x or "Plasma" in x: return "B_plasma"
 if "Neut" in x: return "Neutrophil"
 if "DC" in x or "Dend" in x: return "DC"
 if x=="Unknown":return x
 return x
def shapley(a,b,fun):
 import itertools
 base=np.asarray(fun(*a),float);out=np.zeros((3,)+base.shape)
 for order in itertools.permutations(range(3)):
  v=list(a);old=fun(*v)
  for k in order:
   v[k]=b[k];new=fun(*v);out[k]+=(new-old)/6;old=new
 if not np.allclose(out.sum(axis=0),fun(*b)-base,atol=CFG["tolerance"],rtol=1e-9):raise AssertionError("Shapley additivity")
 return out
def area_model(rho,p,mu):return rho*(p[:,None]*mu).sum(axis=0)
def library_model(p,M,r):
 den=np.dot(p,M)
 if den<=0:raise ValueError("zero library")
 return ((p*M)[:,None]*r).sum(axis=0)/den

