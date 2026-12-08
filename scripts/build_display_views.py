"""Create editable display-only views from frozen panel source CSVs. No fitting or resampling."""
from pathlib import Path
import argparse,csv,shutil,hashlib,pandas as pd,numpy as np
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(r,out):
 s=r/'source_data';v=out/'source_data/display_views';t=out/'supplementary_tables';v.mkdir(parents=True,exist_ok=True);t.mkdir(parents=True,exist_ok=True);table=[]
 def data(k):return pd.read_csv(next(s.glob('Fig'+k+'_source_data.csv*')))
 def save(n,d,description,src,rule):
  f=(t/n if n.startswith('Table') else v/n);d.to_csv(f,index=False,float_format='%.17g',na_rep='NA',lineterminator='\r\n');table.append(dict(view=f.relative_to(out).as_posix(),source=src,conversion=rule,description=description,rows=len(d),sha256=sha(f)));return f
 fields=['equal_gene_relL1','equal_gene_relL2','relative_bias','pred_zero_fraction','observed_zero_fraction','mean_gene_precision','mean_gene_recall']
 # Copy the serialized source numbers as text, keeping all existing precision and undefined entries.
 d=pd.read_csv(next(s.glob('Fig2D_source_data.csv*')),dtype=str,keep_default_na=False);d['prediction_positive_rule']='prediction > 0';d['observation_positive_rule']='observation > 0';d['precision_status']=np.where(d.mean_gene_precision.str.strip().str.lower().isin(['','na','nan','undefined']),'undefined / no positive predictions','defined');save('Table_S18.csv',d,'Mouse low-abundance loss and detection, all original numerals, both supports, all methods','Fig2D','Identity for 17 frozen columns; append two threshold definitions and precision status. The source NA token means undefined, never 0.')
 v2=data('2C').groupby('method',sort=False)[['equal_gene_relL1','equal_gene_relL2','relSSE']].mean().reset_index();save('Fig2C_equal_gene_loss_means.csv',v2,'Independent loss facets and archived relative SSE for comparison','Fig2C','Equal weights for 3 original mouse GSMs. Average frozen per-GSM ratios independently; no square root of aggregated relative SSE.')
 d=data('2D').groupby(['scope','method'])[fields].mean().reset_index();d['precision_status']=np.where(d.mean_gene_precision.isna(),'undefined','defined');save('Fig2D_operating_points.csv',d,'Panel operating points and paired support-specific errors','Fig2D','Arithmetic mean of frozen contributions across GSMs for each scope and method; undefined precision retained.')
 d=data('4C').groupby('stage')[['later','original','later_minus_original','fraction_gap_closed']].mean().reset_index();save('Fig4C_submission_gap.csv',d,'Submission-group differences before and after thinning','Fig4C','Before is the single unthinned gap; depth-matched group gaps are averaged over 5 archived draws.')
 d=data('5D').groupby(['species','sample']).eta.agg(['size','min','mean','max']).reset_index();save('Fig5D_eta_ranges.csv',d,'Per-section alignment on a common mouse/human axis','Fig5D','Mean and full range of the four archived offsets. Values are fractions; multiply by 100 for the axis in percent.')
 d=data('S4C').pivot(index='sample',columns=['axis','stratum'],values='area_SSE_residual_per_1000');z=[]
 for g,row in d.iterrows():
  for st in ('type','matched_type'):z.append(dict(sample=g,stage=st,CM=row[(st,'CM')],non_CM=row[(st,'Non-CM')],CM_minus_non_CM=row[(st,'CM')]-row[(st,'Non-CM')]))
 save('FigS4C_balancing_pairs.csv',pd.DataFrame(z),'Within-GSM CM minus non-CM excess area SSE per 1,000 counts','FigS4C','Subtract archived group-specific residual summaries within GSM and stage.')
 d=data('S6D').melt(id_vars=['gene','grid'],value_vars=['raw','density_mm2','logmean'],var_name='quantity',value_name='contrast');d['direction']=np.sign(d.contrast).astype(int);save('Table_S19.csv',d,'Direction matrix with its signed source contrasts','FigS6D','Unpivot 3 archived fields across 2 genes and 4 grid widths and take sign; retain signed source values.')
 d=data('5D').query("species=='Human'")[['sample','offset','D_obs','D_null','eta']];save('FigS7A_human_risk_pairs.csv',d,'Observed and theoretical risk gaps in 12 human section–offsets','Fig5D','Select human rows, unchanged source estimates, display Figure S7A in millions of counts squared.')
 d=data('S7A').groupby('method').equal_gene_relL1.mean().reset_index();save('FigS7A_preselected_loss.csv',d,'Mean across the three human sections for the prespecified sensitivity','FigS7A','Arithmetic mean of archived section-specific equal-gene relative L1; include all-zero baseline.')
 expected=pd.read_csv(r/'data_manifest/display_conversions.csv');values={x['view']:x['sha256'] for x in table}
 if len(values)!=len(expected) or any(values.get(x.view)!=x.sha256 for x in expected.itertuples()):raise ValueError('Display conversion mismatch')
 print(len(values),'published display conversions verified')
if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();r=a.root.resolve();out=a.output.resolve()
 if out==r or (r/'source_data') in (out,*out.parents) or (r/'supplementary_tables') in (out,*out.parents):raise ValueError('Select a separate output directory')
 run(r,out)
