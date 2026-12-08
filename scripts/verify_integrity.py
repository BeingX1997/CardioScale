"""Check every payload listed in SHA256SUMS.txt in a local extracted release."""
from pathlib import Path,PurePosixPath
import argparse,hashlib,re
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]);a=p.parse_args();r=a.root.resolve();seen=set()
 for line in (r/'SHA256SUMS.txt').read_text(encoding='ascii').splitlines():
  h,n=line.split('  ',1);name=PurePosixPath(n)
  if not re.fullmatch('[0-9a-f]{64}',h) or name.is_absolute() or '..' in name.parts or n in seen or r not in (r/n).resolve().parents:raise ValueError('Invalid checksum entry')
  with (r/n).open('rb') as f:d=hashlib.file_digest(f,'sha256').hexdigest()
  if d!=h:raise ValueError('Checksum mismatch in '+n)
  seen.add(n)
 print(len(seen),'payload checksums verified')
if __name__=='__main__':main()
