"""Run from a relocated package with real Fig2 source tables in the configured source folder."""
import sys,os,time,json,importlib,importlib.metadata,hashlib,itertools,traceback,csv
from pathlib import Path
E=Path(__file__).resolve().parents[1];sys.path.insert(0,str(E/'scripts'))
from reproduce import cfg,init,run
work=Path.cwd().resolve();c=cfg(E/'config.example.yaml');P,A,B=init(c);sys.path[:0]=[str(B/'02_scripts'),str(A/'02_scripts'),str(P/'02_scripts')];results=[];versions={}
def test(name,fn):
 t=time.perf_counter()
 try:detail=fn();status='PASS'
 except Exception as ex:detail=type(ex).__name__+' '+str(ex);traceback.print_exc();status='FAIL'
 results.append(dict(test=name,status=status,evidence=detail,seconds=round(time.perf_counter()-t,4)));print(name,status,detail,flush=True)
def deps():
 for mod,dist in [('numpy','numpy'),('scipy','scipy'),('pandas','pandas'),('shapely','shapely'),('h5py','h5py'),('pyarrow','pyarrow'),('psutil','psutil'),('matplotlib','matplotlib'),('PIL','Pillow'),('yaml','PyYAML')]:
  m=importlib.import_module(mod);assert os.environ.get('REPLAY_EXCLUDED_ROOT','!').lower() not in str(m.__file__).lower();versions[dist]=importlib.metadata.version(dist)
 return json.dumps(versions,sort_keys=True)
test('01_core_dependency_imports',deps)
import numpy as np,pandas as pd,shapely
from scipy import sparse
import core_b as b,median_math as mm,depth_l as dl,nnls_o as no
from null_engine import Alloc
def config_test():
 assert c['formal_offsets']==[0,3,12,15] and len(b.S)==8 and len(b.EXT)==3;assert b.SRC==c['public_inputs'];return 'Parsed YAML, seed, 8 mouse accessions, 3 external accessions and four formal shifts'
test('02_relative_configuration',config_test)
def losses():
 y=np.array([0,0,2,6],float);mean=y.mean();med=np.median(y);v=2.25;assert np.isclose(np.mean((y-v)**2),np.var(y)+(mean-v)**2);assert sum(abs(y-med))<=sum(abs(y-mean));assert np.isclose(np.sqrt(sum((y-mean)**2)/sum(y**2))**2,sum((y-mean)**2)/sum(y**2));return 'Verified squared-risk decomposition, median absolute loss and relL2 squared = relSSE'
test('03_loss_identities',losses)
def geom():
 g=b.Grid('visium',55,np.array([-140,-140,160,160]),0);i=np.argmin((g.xy**2).sum(1));ctr=g.xy[i];p=np.array([shapely.box(*(ctr-3),*(ctr+3)),shapely.box(ctr[0]+24,ctr[1]-5,ctr[0]+35,ctr[1]+5)],object);w=b.polygon_weights(g,p);v=w.toarray()[i];assert abs(v[0]-1)<1e-9 and 0<v[1]<1
 indexes=b.assign(g,np.array([ctr,ctr+[50,0]]));assert indexes[0]==i and indexes[1]==-1;n=sparse.csr_matrix([[3,4],[1,2]]);ct=b.aggregate(indexes,n,g.n);assert ct.sum()==7 and np.asarray(w.sum(0)).max()<1.00000001
 return f'Full cell weight {v[0]:.6f}, crossing cell {v[1]:.6f}, midpoint in uncaptured gap'
test('04_geometry_and_projection',geom)
def median():
 n=np.array([2,1,1]);check=0
 for pp in [(.2,.5,.85),(.5,.5,.5),(.98,.02,.34),(1.,0.,.5)]:
  ps=np.repeat(pp,n);ys=[];wt=[]
  for bits in itertools.product((0,1),repeat=len(ps)):
   v=np.array(bits);ys.append(v.sum());wt.append(np.where(v,ps,1-ps).prod())
  hist=np.bincount(ys,weights=wt);lower=np.where(hist.cumsum()>=.5-1e-14)[0][0];mu,md,_,_,_,un,r,al,ss=mm.solve(n,pp,1);assert not un and lower==md;pr=np.array([1,mu,r,md,0]);assert np.allclose(al,abs(np.arange(len(hist))[:,None]-pr).T@hist,atol=1e-11);check+=1
 return f'{check} exact Bernoulli convolutions checked by enumeration, including deterministic endpoints and half-probabilities'
test('05_exact_conditional_median',median)
def risk():
 y=sparse.csr_matrix([[2.,0],[1,4]]);a=sparse.csr_matrix([[1.25,.4],[.9,3.5]]);ct=sparse.csr_matrix([[1.,0.],[0.,5.]]);v=sparse.csr_matrix([[.25,.3],[.35,.1]]);r=b.calc(y,a,ct,v);assert abs(r['identity_difference'])<1e-12 and abs(r['expected_area_SSE']-1)<1e-12
 w=sparse.csr_matrix([[.2,.4],[.3,.1]]);al=Alloc(w,np.array([0,1]),np.array([8,9]));x,left=al.draw(np.random.default_rng(3),True);assert x.sum()+left.sum()==17
 return f'Observed gap {r["D_obs"]:.7g}; analytical identity error {r["identity_difference"]:.3g}; multinomial count conservation verified'
test('06_analytic_risk_and_cross_term',risk)
def thin():
 source=np.array([20,3,9,16,5,0],np.int32);node=np.array([0,0,1,1,2,2]);spot=np.array([-1,0,0,1,-1,1]);v=b.seed(b.S[0],3,1).binomial(source,.48);assert np.array_equal(v,b.seed(b.S[0],3,1).binomial(source,.48));cx=np.bincount(node,weights=v).astype(int);mat=dl.countmatrix(cx,np.array([0,0,1]),np.array([0,1,0]),(2,2));assert mat.sum()==v.sum() and v[spot>=0].sum()+v[spot<0].sum()==v.sum() and (v<=source).all();return f'Binomial compact counts {source.sum()} to {v.sum()}; cell–gene matrix and sampled/unsampled totals conserved'
test('07_compact_count_thinning',thin)
def nnls():
 ref=np.array([[.8,.1],[.2,.9]]);lib=np.array([7.,19.]);y=np.array([[8.,5.],[1.,9.],[0.,0.]]);a,loss=no.fitrows(y,ref);b0,loss2=no.fitrows(y,ref*lib);diff=np.max(np.abs(a@ref.T-b0@(ref*lib).T));assert diff<1e-10 and np.allclose(a,b0*lib) and np.allclose(loss,loss2);assert not np.isclose(a[0,0]/a[0].sum(),b0[0,0]/b0[0].sum())
 return f'Historical SciPy NNLS fit max difference {diff:.3g}, scaled coefficients and loss verified'
test('08_nnls_column_rescaling',nnls)
def render():
 run(c,'figures',['2']);out=c['figure_output']/'03_main_figures/Figure_2/Figure_2.png';actual=hashlib.sha256(out.read_bytes()).hexdigest();expected=(E/'tests/expected/Figure_2_png.sha256').read_text().split()[0];assert actual==expected,(actual,expected)
 return 'Real Fig2A–D source files to complete figure and panels; rendered PNG SHA-256 '+actual
test('09_real_source_figure_reproduction',render)
def paths():
 assert (E in work.parents or work==E or work in E.parents);excluded=os.environ.get('REPLAY_EXCLUDED_ROOT','!').lower();assert all(excluded not in str(x).lower() for x in [E,c['workspace'],*sys.path] if x)
 out=c['figure_output']/'03_main_figures/Figure_2';assert all((out/(f'Figure_2.{ext}')).stat().st_size>2500 for ext in ['svg','pdf','png']);assert len(list((out/'panels').glob('*')))==12
 return 'The configuration resolves in the relocated checkout. The full figure and 12 standalone panel files were found.'
test('10_relocation_and_products',paths)
def human_io():
 import pyarrow as pa,pyarrow.parquet as pq,h5py,human_n as hu
 g='SYNTHETIC_SECTION';out=B/'10_cache/human';pre=g+'_xenium_';ids=['a','b','c','d'];cent=[[-40.,-40.],[40.,-40.],[-40.,40.],[40.,40.]]
 def parquet(name,d):pq.write_table(pa.Table.from_pandas(pd.DataFrame(d),preserve_index=False),out/(pre+name+'.parquet'))
 parquet('cells',dict(cell_id=ids,x_centroid=[v[0] for v in cent],y_centroid=[v[1] for v in cent]))
 bd=[];tr=[];mat=np.array([[2,1],[1,3],[2,0],[1,2]],dtype='int32')
 for i,(xx,yy) in enumerate(cent):
  for dx,dy in [(-40,-40),(40,-40),(40,40),(-40,40),(-40,-40)]:bd.append(dict(cell_id=ids[i],vertex_x=xx+dx,vertex_y=yy+dy))
  for j,nn in enumerate(mat[i]):
   for k in range(nn):tr.append(dict(cell_id=ids[i],feature_name=['A','B'][j],qv=35.,x_location=xx*.1+k,y_location=yy*.1))
 parquet('cell_boundaries',bd);parquet('transcripts',tr);m=sparse.csc_matrix(mat.T)
 with h5py.File(out/(pre+'cell_feature_matrix.h5'),'w') as h:
  z=h.create_group('matrix');z['barcodes']=np.array(ids,dtype='S');z['data']=m.data;z['indices']=m.indices;z['indptr']=m.indptr;z['shape']=m.shape;f=z.create_group('features');f['id']=np.array(['a0','b0'],dtype='S');f['name']=np.array(['A','B'],dtype='S');f['feature_type']=np.array(['Gene Expression']*2,dtype='S')
 hu.prepare(g);hu.project(g,0);meta=json.loads((b.out(g)/'human_input.json').read_text());assert meta['matrix_L1']==0 and meta['matched']==int(mat.sum());rr=b.rd(b.od(g,0)/'risk.csv').iloc[0];assert rr.spots>0 and abs(rr.identity_difference)<1e-9
 return f'Explicitly synthetic Parquet/H5 adapter to spot matrices, metrics and risk; {meta["n_cells"]} cells, {meta["matched"]} molecules, {int(rr.spots)} eligible spots'
test('11_public_format_synthetic_adapter',human_io)
from real_projection_excerpt import run as real_check
test('12_real_mouse_gene_grid_excerpt',lambda:real_check()['evidence'])
q=work/'test_output';q.mkdir(exist_ok=True);(q/'environment.json').write_text(json.dumps(dict(python=sys.version.split()[0],packages=versions),indent=2),encoding='utf8')
with (q/'reproduction_test_results.csv').open('w',newline='',encoding='utf8') as f:
 w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
sys.exit(0 if all(x['status']=='PASS' for x in results) else 1)
