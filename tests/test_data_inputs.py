"""Exercise the GEO manifest and checksum behavior with a tiny synthetic stream, without a network request."""
from pathlib import Path
import io,tempfile,unittest,hashlib,sys
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts'))
from geo_inputs import inventory,acquire
class InputTests(unittest.TestCase):
 def test_official_manifest(self):
  t=inventory();self.assertEqual(len(t),76);self.assertEqual(len(set(r['sample'] for r in t)),11);self.assertEqual({r['study'] for r in t},{'GSE280376','GSE319771'})
 def test_verified_local_stream(self):
  with tempfile.TemporaryDirectory() as td:
   payload=b'synthetic count table\n';r={'sample':'GSM_TEST','filename':'synthetic.tsv','download_bytes':str(len(payload)),'download_sha256':hashlib.sha256(payload).hexdigest(),'public_url':'https://ftp.ncbi.nlm.nih.gov/example'}
   self.assertEqual(acquire(r,td,True,lambda *_args,**_kw:io.BytesIO(payload)),'fetched and verified')
   self.assertEqual(acquire(r,td,False),'verified');f=Path(td)/r['sample']/r['filename'];f.write_bytes(b'changed')
   with self.assertRaises(ValueError):acquire(r,td,True)
   self.assertEqual(f.read_bytes(),b'changed')
 def test_bad_transfer(self):
  with tempfile.TemporaryDirectory() as td:
   r={'sample':'GSM_TEST','filename':'synthetic.tsv','download_bytes':'3','download_sha256':hashlib.sha256(b'abc').hexdigest(),'public_url':'https://ftp.ncbi.nlm.nih.gov/example'}
   with self.assertRaises(ValueError):acquire(r,td,True,lambda *_args,**_kw:io.BytesIO(b'abd'))
   self.assertFalse((Path(td)/r['sample']/r['filename']).exists())
if __name__=='__main__':unittest.main()
