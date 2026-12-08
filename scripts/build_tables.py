"""Materialize the 22 published CSVs from frozen numerical outputs. This performs no fitting or sampling."""
from pathlib import Path
import argparse,hashlib,gzip,shutil
import numpy as np
import pandas as pd
HOME=Path(__file__).resolve().parents[1]
def build(root,out):
 root=Path(root).resolve();out=Path(out).resolve();src=root/'source_data';inp=src/'table_inputs';out.mkdir(parents=True,exist_ok=True)
 if out in (root,root/'supplementary_tables') or src in (out,*out.parents):raise ValueError('Choose an output directory separate from published inputs and tables.')
 f=lambda k:next(src.glob('Fig'+k+'_source_data.csv*'))
 rd=lambda k:pd.read_csv(inp/(k+'.csv.gz'))
 def png_csv(k,**kw):return pd.read_csv(f(k),**kw)
 def emit(k,d,fmt='%.15g'):d.to_csv(out/f'Table_{k}.csv',index=False,float_format=fmt,na_rep='NA',lineterminator='\r\n')
 def combine(a,b):return pd.concat([a,b],ignore_index=True,sort=False)
 for k,p in [('1','1A'),('S3','S2B'),('S5','2B'),('S7','3B'),('S14','S1D'),('S15','S4C')]:shutil.copyfile(f(p),out/f'Table_{k}.csv')
 pops=png_csv('1A',dtype=str,keep_default_na=False);codes=dict(zip(pops['sample'],pops.section))
 emit('S1',pops['section sample series species condition region platform formal_offsets identity_unit projection_support'.split()])
 emit('S2',pops.drop(columns=['projection_support','identity_unit','platform','formal_offsets','submission_group']))
 x=rd('mouse_matrix');x['offset']=x.grid.str.extract(r'o(\d+)$')[0].astype(int);x['species']='Mouse';y=rd('human_matrix').assign(species='Human')
 cols='sample species offset method ref n L1 SSE reference_ss relL1 relL2'.split();u=combine(x[cols],y[cols]);u['section']=u['sample'].map(codes);emit('S4',u)
 g=u[u.offset.isin([0,3,12,15])].pivot(index=['species','sample','section','offset'],columns='method',values=['L1','relL1','SSE','relL2']);g.columns=['_'.join(z) for z in g.columns];g=g.reset_index();g['wl']=g.L1_area<g.L1_centroid;g['ws']=g.SSE_area<g.SSE_centroid
 emit('2',g.groupby(['species','sample','section']).agg(**{n:(n,'mean') for n in ['relL1_area','relL1_centroid','relL2_area','relL2_centroid']},area_L1_wins=('wl','sum'),area_SSE_wins=('ws','sum'),grid_comparisons=('offset','size')).reset_index())
 nn=rd('nnls_summaries');emit('S11',nn);n=nn[nn.estimator.isin(['unit_as_transcript','mean_cell_as_cell'])];q=n.groupby(['estimator','reference'])[['MAE','RMSE','signed_bias','spearman']].mean().reset_index();defs=png_csv('6A').set_index('reference');q['reference_definition']=q.reference.str[0].map(defs.numerator);q['reference_denominator']=q.reference.str[0].map(defs.denominator);q['sections']=n['sample'].nunique();q['common_spot_grid_records']=int(png_csv('6B').n_common.sum());emit('3',q)
 emit('S6',combine(rd('mouse_median').assign(study='mouse'),rd('human_median').assign(study='human')))
 risk='study sample offset observed_area_SSE expected_area_SSE area_OE D_obs D_null cross_term eta cosine cancellation'.split()
 emit('S8',combine(rd('mouse_risk').assign(study='mouse'),rd('human_risk').assign(study='human'))[risk])
 emit('S9',rd('thinning'));emit('S10',rd('human_abundance'))
 emit('S12',combine(rd('mouse_predictors').assign(study='mouse'),rd('human_predictors').assign(study='human')))
 emit('S13',combine(rd('mouse_pairwise').assign(study='mouse'),rd('human_pairwise').assign(study='human')))
 terms='sample offset unit gene feature_id spot_id D_obs D_null cross_term eta near_zero_D_null cosine cancellation'.split()
 emit('S16',combine(rd('gene_alignment').assign(unit='gene'),rd('spot_alignment').assign(unit='spot'))[terms])
 with gzip.open(inp/'human_preselected_metrics.csv.gz','rb') as a,(out/'Table_S17.csv').open('wb') as b:shutil.copyfileobj(a,b)
 d=png_csv('2D',dtype=str,keep_default_na=False);d['prediction_positive_rule']='prediction > 0';d['observation_positive_rule']='observation > 0';d['precision_status']=np.where(d.mean_gene_precision.str.strip().str.lower().isin(['','na','nan','undefined']),'undefined / no positive predictions','defined');emit('S18',d,'%.17g')
 d=png_csv('S6D').melt(id_vars=['gene','grid'],value_vars=['raw','density_mm2','logmean'],var_name='quantity',value_name='contrast');d['direction']=np.sign(d.contrast).astype(int);emit('S19',d,'%.17g')
 index=pd.read_csv(root/'data_manifest/table_index.csv');rows=[]
 for r in index.itertuples():
  file=out/(r.table+'.csv');digest=hashlib.sha256(file.read_bytes()).hexdigest();rows.append(dict(table=r.table,expected=r.sha256,actual=digest,rows=len(pd.read_csv(file)),status='PASS' if digest==r.sha256 else 'FAIL'))
 return pd.DataFrame(rows)
if __name__=='__main__':
 cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('--root',type=Path,default=HOME);cli.add_argument('--output',type=Path,required=True);cli.add_argument('--report',type=Path);a=cli.parse_args();x=build(a.root,a.output)
 if a.report:a.report.parent.mkdir(parents=True,exist_ok=True);x.to_csv(a.report,index=False)
 print(x.status.value_counts().to_dict());bad=x[x.status!='PASS']
 if len(bad):raise SystemExit('Frozen digest mismatch: '+', '.join(bad.table))
