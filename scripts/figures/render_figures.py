"""Generate all journal plates and standalone panels, offline, from the frozen CSV exports."""
from pathlib import Path
import argparse,json,copy
from functools import lru_cache
from journal_sensitivities import *
from matplotlib.text import Text
WIDTH=178/25.4;HEIGHT=144/25.4
PANEL=[(.013,.508,.478,.482),(.516,.508,.473,.482),(.013,.012,.478,.482),(.516,.012,.473,.482)]
TITLES={'1':['Cohorts and grid design','Representative sections','Virtual spots in tissue','Cell-to-spot projection'],'2':['Whole-matrix errors','Gene abundance and loss','Loss-specific performance','Detection and L1 error'],'3':['Conditional uniform allocation','Mean risk in simulation','Area error under the null','Mouse method-risk gap'],'4':['Detected library depth','Within-GSM O/E','Submission-group O/E gap','Sensitivity to geometry'],'5':['Eligible virtual spot centers','Whole-matrix transfer','Gene abundance and loss','Alignment across sections'],'6':['Four composition references','Identical fit, different coefficients','Absolute error by reference','Signed error by reference'],'S1':['Transcript populations','Count reconstruction','Polygon validity','Annotation discordance'],'S2':['Alternative tissue masks','Count conservation','Eligibility after repair','Outside assigned polygons'],'S3':['Sixteen grid placements','Median versus centroid','Captured-count bias','Median solver diagnostics'],'S4':['Monte Carlo convergence','Local alignment','Cell-type balancing','Cell area and elongation'],'S5':['Five thinning draws','Detection prevalence','Alignment by support','Cardiomyocyte library'],'S6':['CM counts and cells','Contrast decomposition','Common-support coverage','Direction across resolutions'],'S7':['Human loss and risk gaps','Held-out reference sensitivity','Held-out cell libraries','Count and boundary strata']}
def source(src,k):
 files=list(src.glob('Fig'+k+'_source_data.csv*'))
 if len(files)!=1:raise ValueError('Expected one frozen table for '+k)
 return pd.read_csv(files[0],low_memory=False)
def texts(p):
 fig=p.f; seen=set()
 def add(t):
  if t is not None and t.get_visible() and t.get_text().strip() and id(t) not in seen:seen.add(id(t));return True
 for t in p.texts:
  if add(t):yield t
 for a in p.axes:
  if not a.get_visible():continue
  for t in a.texts:
   if add(t):yield t
  if not a.axison:continue
  for t in [a.xaxis.label,a.yaxis.label,a.title,a.xaxis.get_offset_text(),a.yaxis.get_offset_text()]:
   if add(t):yield t
  for ax in [a.xaxis,a.yaxis]:
   lo,hi=sorted(ax.get_view_interval())
   for tick in ax.get_major_ticks()+ax.get_minor_ticks():
    if not lo-1e-8<=tick.get_loc()<=hi+1e-8:continue
    for t in (tick.label1,tick.label2):
     if add(t):yield t
def compose(fig,box,k,ttl,fetch):
 start=len(fig.texts);p=Panel(fig,box,k[-1],ttl,k,fetch);fill_panel(k,p,fetch(k));p.texts=fig.texts[start:];return p
def export(fig,path,panels,backup):
 for t in fig.findobj(Text):t.set_fontsize(max(8,t.get_fontsize()))
 fig.canvas.draw();rend=fig.canvas.get_renderer();ls=[];outside=[];over=[];scales=[];figb=fig.bbox
 for p in panels:
  art=list(texts(p));ls+=art;box=Bbox.from_bounds(*p.b).transformed(fig.transFigure);prev=[]
  for t in art:
   b=t.get_window_extent(rend);ss=t.get_text().replace('\n',' ')
   if b.width and b.height and (b.x0<box.x0-1.15 or b.x1>box.x1+1.15 or b.y0<box.y0-1.15 or b.y1>box.y1+1.15):outside.append(p.k+' '+ss)
   for t2,b2 in prev:
    z=Bbox.intersection(b,b2)
    if z is not None and z.width>1.5 and z.height>1.5 and z.width*z.height>min(b.width*b.height,b2.width*b2.height)*.055:over.append(p.k+' '+t2+' / '+ss)
   prev.append((ss,b))
  for a in p.axes:
   for line in a.lines:
    gid=line.get_gid() or ''
    if gid.startswith('scale_um_'):
     expected=float(gid.split('_')[-1]);dx=abs(np.diff(line.get_xdata()).item());sx=np.linalg.norm(a.transData.transform((1,0))-a.transData.transform((0,0)));sy=np.linalg.norm(a.transData.transform((0,1))-a.transData.transform((0,0)))
     if abs(dx-expected)>1e-6 or abs(sx/sy-1)>1e-5:raise AssertionError('Scale mismatch '+p.k)
     scales.append([p.k,expected,round(float(sx/sy),6)])
 path.parent.mkdir(parents=True,exist_ok=True)
 for ext in ['png','pdf','svg']:
  meta={'pdf':{'Creator':'CardioScale journal renderer v02','CreationDate':None,'ModDate':None},'svg':{'Creator':'CardioScale journal renderer v02','Date':None},'png':{'Software':'CardioScale journal renderer v02'}}[ext]
  fig.savefig(path.with_suffix('.'+ext),dpi=300 if ext=='png' else 600,metadata=meta)
 if backup:fig.savefig(path.with_name(path.name+'_600dpi.png'),dpi=600,metadata={'Software':'CardioScale journal renderer v02'})
 row=dict(art=path.name,min_pt=min(t.get_fontsize() for t in ls),text_items=len(ls),outside=outside,overlap=over,scale_bars=scales,width_mm=round(fig.get_figwidth()*25.4,4),height_mm=round(fig.get_figheight()*25.4,4));plt.close(fig);return row
def run(src,out,keys,panels=True,panel_ids=None):
 src=Path(src);out=Path(out)
 @lru_cache(maxsize=8)
 def fetch(k):return source(src,k)
 for f in keys:
  dest=out/('04_supplementary_figures' if f.startswith('S') else '03_main_figures')/('Figure_'+f);audit=[]
  fig=plt.figure(figsize=(WIDTH,HEIGHT),dpi=144);row=[compose(fig,box,f+l,t,fetch) for box,l,t in zip(PANEL,'ABCD',TITLES[f])];audit.append(export(fig,dest/('Figure_'+f),row,True))
  if panels:
   for box,l,t in zip(PANEL,'ABCD',TITLES[f]):
    if panel_ids is not None and f+l not in panel_ids:continue
    fig=plt.figure(figsize=(WIDTH*box[2],HEIGHT*box[3]),dpi=144);p=compose(fig,(0,0,1,1),f+l,t,fetch);audit.append(export(fig,dest/'panels'/('Fig'+f+l),[p],False))
  (dest/'render_metrics.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False),encoding='utf-8');print('Rendered',f,flush=True)
if __name__=='__main__':
 cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('--source-data',type=Path,required=True);cli.add_argument('--output',type=Path,required=True);cli.add_argument('--figures',nargs='+',choices=TITLES,default=list(TITLES));cli.add_argument('--no-panels',action='store_true');cli.add_argument('--panel-ids',nargs='+',help='Optional standalone panel selection, e.g. 1B 1D 2B. Complete selected plates are always rendered.');a=cli.parse_args();run(a.source_data,a.output,a.figures,not a.no_panels,a.panel_ids)
