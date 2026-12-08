"""Perform a clean, offline artwork replay with only six rendering modules and 52 panel sources."""
from pathlib import Path
import tempfile,subprocess,sys,os,hashlib,csv,shutil,argparse
ROOT=Path(__file__).resolve().parents[1]
def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--report',type=Path);a=ap.parse_args()
 with (ROOT/'data_manifest/figure_outputs.csv').open(encoding='utf-8-sig',newline='') as f:expected=list(csv.DictReader(f))
 with tempfile.TemporaryDirectory(prefix='cardioscale_figure_replay_') as t:
  w=Path(t);source=w/'source_data';sc=w/'scripts';source.mkdir();sc.mkdir();copies=sorted((ROOT/'source_data').glob('Fig*_source_data.csv*'));assert len(copies)==52
  for f in copies:shutil.copyfile(f,source/f.name)
  for n in ('render_figures.py','plot_style.py','main_panels.py','supp_panels.py','journal_panels.py','journal_sensitivities.py'):shutil.copyfile(ROOT/'scripts/figures'/n,sc/n)
  env=os.environ.copy();env.pop('PYTHONPATH',None);env.update(MPLCONFIGDIR=str(w/'fonts'),PYTHONNOUSERSITE='1',MPLBACKEND='Agg',PYTHONDONTWRITEBYTECODE='1')
  subprocess.run([sys.executable,'-B','-X','utf8','scripts/render_figures.py','--source-data','source_data','--output','figures'],cwd=w,env=env,check=True)
  rows=[];actual={f.relative_to(w).as_posix() for f in (w/'figures').rglob('*') if f.suffix in ('.svg','.pdf','.png')};assert actual=={r['file'] for r in expected}
  for r in expected:
   f=w/r['file'];h=hashlib.sha256(f.read_bytes()).hexdigest();rows.append(dict(file=r['file'],frozen_sha256=r['sha256'],replay_sha256=h,status='PASS' if h==r['sha256'] else 'FAIL'))
 if a.report:
  a.report.parent.mkdir(exist_ok=True,parents=True)
  with a.report.open('w',newline='',encoding='utf-8') as f:
   wr=csv.DictWriter(f,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
 print(f'{sum(r["status"]=="PASS" for r in rows)}/{len(rows)} artwork digests match')
 if not all(r['status']=='PASS' for r in rows):raise SystemExit(1)
if __name__=='__main__':main()
