"""Portable offline entry point for frozen numerical code and panel data."""
from pathlib import Path
import subprocess,sys,os,hashlib,json,shutil,gzip,csv,argparse
import yaml
E=Path(__file__).resolve().parents[1]
PH={'phase1':'Phase1_v01','phase2a':'Phase2A_v01','phase2b':'Phase2B_v01'}
def cfg(file):
 file=Path(file).resolve();c=yaml.safe_load(file.read_text(encoding='utf-8-sig'))
 if c['schema_version']!=1 or c['formal_offsets']!=[0,3,12,15] or c['seed']!=20261205:raise ValueError('Unexpected version, seed or formal offsets')
 for k in ['public_inputs','workspace','figure_output','figure_sources']:c[k]=(file.parent/c[k]).resolve()
 return c
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4<<20),b''):h.update(b)
 return h.hexdigest()
def checked_copy(src,dest):
 dest.parent.mkdir(exist_ok=True,parents=True)
 if dest.exists() and sha(src)!=sha(dest):raise RuntimeError('Changed file in existing replay workspace. Select a new workspace: '+dest.name)
 if not dest.exists():shutil.copyfile(src,dest)
def init(c):
 W=c['workspace'];a=E/'example_data'/'study'
 if W==c['public_inputs'] or c['public_inputs'] in W.parents or W in c['public_inputs'].parents:raise ValueError('Keep the read-only input tree separate from the numerical output tree')
 for phase,folder in PH.items():
  base=W/folder
  for rel in ['00_protocol','01_manifest','02_scripts','03_qc','04_processed','05_results','08_logs','10_cache']:(base/rel).mkdir(exist_ok=True,parents=True)
  for p in (E/'scripts/historical'/phase).glob('*.py'):checked_copy(p,base/'02_scripts'/p.name)
  for n in {'phase1':['TaskA_geometry','TaskB_composition','TaskE_projection'],'phase2a':['TaskF_provenance','TaskG_error_metrics','TaskH_null_model','TaskI_full_transcript','TaskJ_replication'],'phase2b':['TaskK_risk_decomposition','TaskL_depth_matching','TaskM_loss_matched_predictors','TaskN_external_validation','TaskO_composition_estimands']}[phase]:(base/'05_results'/n).mkdir(exist_ok=True)
 p=W/PH['phase1'];a1=W/PH['phase2a'];b=W/PH['phase2b'];(b/'10_cache/human').mkdir(exist_ok=True)
 for f in a.glob('*.soft.txt'):checked_copy(f,p/'01_manifest'/f.name)
 checked_copy(a/'mouse_sections.tsv',p/'01_manifest/sample_manifest_v02.tsv')
 conf=json.loads((a/'numerical_settings.json').read_text()); 
 try:conf['source']=os.path.relpath(c['public_inputs'],p/'00_protocol')
 except ValueError:conf['source']=str(c['public_inputs'])
 cp=p/'00_protocol/config.json';txt=json.dumps(conf,indent=2)
 if cp.exists() and json.loads(cp.read_text())!=conf:raise ValueError('Existing replay has incompatible input configuration')
 cp.write_text(txt,encoding='utf8')
 checked_copy(E/'scripts/mouse_projection.py',a1/'02_scripts/mouse_projection.py');checked_copy(E/'scripts/mouse_risk.py',b/'02_scripts/mouse_risk.py')
 return p,a1,b
def stage_data(c,group):
 p,a,b=init(c);rows=list(csv.DictReader((E/'data_manifest'/'geo_files.csv').open(encoding='utf-8-sig')));records=[]
 for row in rows:
  if (row['role']=='human')!=(group=='human'):continue
  f=c['public_inputs']/row['sample']/row['filename']
  if not f.is_file():raise FileNotFoundError('Supply the GEO file listed in data_manifest/geo_files.csv: '+str(f))
  if f.stat().st_size!=int(row['download_bytes']) or sha(f)!=row['download_sha256']:raise ValueError('Public input digest does not match: '+f.name)
  if row['role']!='mouse_base':
   out=(b/'10_cache/human' if row['role']=='human' else a/'10_cache')/f.name.removesuffix('.gz')
   if not out.exists():
    tmp=out.with_name(out.name+'.partial');op=gzip.open if f.name.endswith('.gz') else open
    with op(f,'rb') as inp,tmp.open('wb') as dst:shutil.copyfileobj(inp,dst,4<<20)
    if sha(tmp)!=row['parsed_sha256']:raise ValueError('Staged content mismatch: '+out.name)
    tmp.replace(out)
   if sha(out)!=row['parsed_sha256']:raise ValueError('Staged content mismatch: '+out.name)
  records.append({'file':f.name,'checked_sha256':row['download_sha256']})
 (c['workspace']/('input_qc_'+group+'.json')).write_text(json.dumps(records,indent=2),encoding='utf8')
def call(script,*args):
 subprocess.run([sys.executable,'-B','-X','utf8',str(script),*map(str,args)],cwd=script.parent,check=True)
def run(c,stage,figures=None):
 if stage=='figures':
  aa=['--source-data',c['figure_sources'],'--output',c['figure_output']]+(['--figures',*figures] if figures else []);call(E/'scripts/figures/render_figures.py',*aa);return
 p,a,b=init(c)
 if stage=='init':return
 if stage in ['mouse-inputs','human-inputs']:stage_data(c,stage.split('-')[0]);return
 if stage=='mouse-all':
  for n in ['mouse-inputs','mouse-preprocess','mouse-projection','mouse-risk','mouse-monte-carlo','mouse-mapping','mouse-depth','mouse-median','mouse-nnls']:run(c,n)
  return
 if stage=='human-all':
  for n in ['human-inputs','human-projection','human-median']:run(c,n)
  return
 seq={'mouse-preprocess':[(p,'audit'),(p,'geometry_composition'),(p,'transcripts'),(a,'geometry'),(a,'ingest')],'mouse-projection':[(a,'mouse_projection')],'mouse-risk':[(b,'mouse_risk')],'mouse-monte-carlo':[(a,'null_run')],'mouse-mapping':[(b,'mapping')],'mouse-depth':[(b,'depth_l')],'mouse-median':[(b,'loss_m','mouse')],'mouse-nnls':[(b,'nnls_o')],'human-projection':[(b,'human_n')],'human-median':[(b,'loss_m','human')]}
 for root,name,*extra in seq[stage]:call(root/'02_scripts'/(name+'.py'),*extra)
if __name__=='__main__':
 args=argparse.ArgumentParser();args.add_argument('--config',type=Path,required=True);args.add_argument('stage',choices='init figures mouse-inputs human-inputs mouse-preprocess mouse-projection mouse-risk mouse-monte-carlo mouse-mapping mouse-depth mouse-median mouse-nnls human-projection human-median mouse-all human-all'.split());args.add_argument('--figures',nargs='+');o=args.parse_args();run(cfg(o.config),o.stage,o.figures)
