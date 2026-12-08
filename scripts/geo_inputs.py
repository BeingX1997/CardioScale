"""List official GEO downloads, verify local files, or fetch only files requested by the operator."""
from pathlib import Path
from urllib.parse import urlsplit,unquote
from urllib.request import Request,urlopen
import argparse,csv,hashlib,itertools,tempfile,os
ROOT=Path(__file__).resolve().parents[1]
def inventory(path=ROOT/'data_manifest/geo_files.csv'):
 with Path(path).open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
 seen=set()
 for r in rows:
  study,id,n=r['study'],r['sample'],r['filename'];u=urlsplit(r['public_url']);key=(id,n)
  if study not in ('GSE280376','GSE319771') or not id.startswith('GSM') or not id[3:].isdigit() or '/' in n or '\\' in n or n in ('','.','..') or key in seen:raise ValueError('Invalid input manifest identity')
  if u.scheme!='https' or u.netloc!='ftp.ncbi.nlm.nih.gov' or u.query or u.fragment or u.username or u.password or unquote(u.path)!=f'/geo/samples/{id[:-3]}nnn/{id}/suppl/{n}':raise ValueError('Unrecognized GEO file URL for '+id)
  if len(r['download_sha256'])!=64 or any(c not in '0123456789abcdef' for c in r['download_sha256']) or int(r['download_bytes'])<=0:raise ValueError('Invalid checksum or length')
  seen.add(key)
 return rows
def verify(r,path):
 if not path.is_file():raise FileNotFoundError(r['filename'])
 with path.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 if path.stat().st_size!=int(r['download_bytes']) or h!=r['download_sha256']:raise ValueError('Size or SHA-256 mismatch for '+r['filename'])
def acquire(r,folder,fetch=False,opener=urlopen):
 f=Path(folder)/r['sample']/r['filename']
 if f.exists() or not fetch:verify(r,f);return 'verified'
 f.parent.mkdir(parents=True,exist_ok=True);tmp=None
 try:
  with tempfile.NamedTemporaryFile('wb',dir=f.parent,delete=False,suffix='.partial') as out:
   tmp=Path(out.name)
   with opener(Request(r['public_url'],headers={'User-Agent':'CardioScale-GEO-inputs/1.0'}),timeout=120) as src:
    if hasattr(src,'geturl') and urlsplit(src.geturl()).netloc!='ftp.ncbi.nlm.nih.gov':raise ValueError('Unexpected download host')
    size=0
    while block:=src.read(4<<20):
     size+=len(block)
     if size>int(r['download_bytes']):raise ValueError('Download exceeds recorded length')
     out.write(block)
  verify(r,tmp);os.replace(tmp,f);return 'fetched and verified'
 finally:
  if tmp is not None and tmp.exists():tmp.unlink()
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['list','verify','fetch']);p.add_argument('--study',choices=['GSE280376','GSE319771']);p.add_argument('--sample');p.add_argument('--output',type=Path,default=ROOT/'public_data');a=p.parse_args();rows=[r for r in inventory() if (not a.study or r['study']==a.study) and (not a.sample or r['sample']==a.sample)]
 if not rows:raise SystemExit('No matching records')
 for r in rows:
  if a.action=='list':print(r['study'],r['sample'],r['filename'],r['download_sha256'],r['public_url'],sep='\t')
  else:print(r['sample'],r['filename'],acquire(r,a.output,a.action=='fetch'),sep='\t')
if __name__=='__main__':main()
