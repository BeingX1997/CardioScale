from pathlib import Path
import os,tempfile,re,warnings,hashlib
os.environ.setdefault('MPLCONFIGDIR',str(Path(tempfile.gettempdir())/'cardioscale_figure_fonts'))
import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle,Polygon,FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator,FuncFormatter,NullFormatter
from matplotlib.transforms import Bbox
COL={'area':'#08796D','centroid':'#B65B22','area_mean':'#08796D','rounded_mean':'#3175A6','exact_median':'#785286','all_zero':'#66747D','original':'#245680','later':'#A34B32','Mouse':'#245680','Human':'#A34B32','unit':'#284F79','cell':'#9B526D'}
INK='#162E3B';DIM='#46606A';GRID='#D8E2E4';TEAL=COL['area'];BLUE=COL['original'];RED=COL['later'];PINK=COL['cell'];SOFT='#F2F6F5'
MET=['centroid','area_mean','rounded_mean','exact_median','all_zero'];LAB=['Centroid','Area mean','Rounded','Median','All zero'];short=dict(zip(MET,LAB));mgs=['GSM8595803','GSM8595804','GSM8595805']+[f'GSM946046{x}' for x in range(0,4)];mgs=['GSM8595803','GSM8595804','GSM8595805','GSM9460459','GSM9460460','GSM9460461','GSM9460462','GSM9460463'];hgs=['GSM9526112','GSM9526123','GSM9526127'];sid={g:f'M{i+1}' for i,g in enumerate(mgs)}|{g:f'H{i+1}' for i,g in enumerate(hgs)}
TYPES=['A_centroid_cell','B_cell_equivalent','C_overlap_area','D_panel_transcript'];EST=['unit_as_transcript','mean_cell_as_cell'];PC=[COL['unit'],COL['cell']];SUP=['matched','inside','raw_valid'];SL=['All matched','Inside polygon','Initially valid'];bins=['<20','20-99','100-499','500-999','1000-4999','5000+'];BT=['<20','20–99','100–\n499','500–\n999','1,000–\n4,999','≥5k']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.5,'axes.titlesize':8,'axes.labelsize':7.5,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':'#81969A','axes.linewidth':.55,'axes.spines.right':False,'axes.spines.top':False,'xtick.color':DIM,'ytick.color':DIM,'xtick.major.size':2.3,'ytick.major.size':2.3,'xtick.major.width':.55,'ytick.major.width':.55,'axes.axisbelow':True,'lines.linewidth':1.15,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'CardioScaleV11','savefig.facecolor':'white','figure.facecolor':'white','legend.frameon':False,'axes.unicode_minus':True})
MK={'centroid':'s','area_mean':'o','area':'o','rounded_mean':'^','exact_median':'D','all_zero':'X'}
plt.rcParams.update({'font.size':8,'axes.labelsize':8,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.labelpad':2.5,'xtick.major.pad':2,'ytick.major.pad':2,'svg.hashsalt':'CardioScale-journal-v02','mathtext.default':'regular'})
class Panel:
 def __init__(self,fig,box,letter,title,key,fetch):
  self.f=fig;self.b=box;self.axes=[];self.legacy=False;self.fetch=fetch;self.k=key;self.scales=[];self.text(.008,.982,letter,11,weight='bold',va='top');self.text(.090,.970,title,9.15,weight='bold',va='top')
 def pos(self,x,y):l,b,w,h=self.b;return l+x*w,b+y*h
 def text(self,x,y,s,size=8,**kw):
  a,b=self.pos(x,y);return self.f.text(a,b,str(s),fontsize=max(8,size),**kw)
 def ax(self,x=.17,y=.24,w=.78,h=.52,grid=True):
  if self.legacy:y=.165+(y-.24)*1.11;h*=1.14
  a,b=self.pos(x,y);z=self.f.add_axes([a,b,w*self.b[2],h*self.b[3]]);self.axes.append(z)
  if grid:z.grid(axis='y',color=GRID,lw=.5)
  return z
 def sub(self,s):pass
 def note(self,s):pass
 def key(self,items,y=.835,x=.05,dx=.34):
  for j,(name,col,mk) in enumerate(items):
   a,b=self.pos(x+dx*j,y);self.f.add_artist(Line2D([a],[b],ls='',marker=mk,ms=4,color=col,transform=self.f.transFigure));self.text(x+dx*j+.030,y,name,8,va='center',color=INK)
def syms(ax,gs):ax.set_xticks(np.arange(len(gs)),[sid.get(x,x) for x in gs]);ax.set_xlim(-.48,len(gs)-.52)
def ycats(ax,lab):ax.set_yticks(range(len(lab)),lab);ax.invert_yaxis()
def basegrid(ax):ax.grid(False);ax.grid(axis='x',color=GRID,lw=.5)
def zero(ax,h=True):return (ax.axhline if h else ax.axvline)(0,color='#697B80',lw=.65,ls=(0,(2,2)),zorder=1)
def diag(ax,x,y,log=False):
 v=np.r_[np.asarray(x).ravel(),np.asarray(y).ravel()];v=v[np.isfinite(v)];lo=v.min();hi=v.max()
 if log:lo*=.82;hi*=1.22;ax.set_xscale('log');ax.set_yscale('log');ax.xaxis.set_minor_formatter(NullFormatter());ax.yaxis.set_minor_formatter(NullFormatter())
 else:lo-=max((hi-lo)*.09,1e-10);hi+=(hi-lo)*.09
 ax.plot([lo,hi],[lo,hi],ls=(0,(3,2)),color='#839397',lw=.8,zorder=1);ax.set(xlim=(lo,hi),ylim=(lo,hi))
def large_ticks(ax):ax.yaxis.set_major_locator(MaxNLocator(nbins=4,min_n_ticks=3))
def upper(ax):ax.tick_params(labelbottom=False)
def txtax(ax,x,y,s,**kwargs):ax.text(x,y,s,transform=ax.transAxes,**kwargs)
def pathmean(ax,d,y,groups=mgs,stages=('before','thinned'),factor=1):
 t=d.groupby(['sample','stage'])[y].mean().unstack().reindex(groups)
 for i,g in enumerate(groups):ax.plot([0,1],t.loc[g,list(stages)]*factor,color=BLUE if g in mgs[:3] else RED,marker='o' if g in mgs[:3] else 's',ms=3.5,alpha=.92)
 ax.set_xticks([0,1],['Original counts','Depth matched']);ax.set_xlim(-.12,1.12);large_ticks(ax)
def gsmrange(ax,d,y,gs,fac=1):
 t=d.groupby('sample')[y].agg(['min','mean','max']).loc[gs]*fac
 for i,g in enumerate(gs):
  v=t.loc[g];ax.vlines(i,v['min'],v['max'],color=BLUE if g in mgs[:3] else RED,lw=1);ax.scatter(i,v['mean'],marker='o' if g in mgs[:3] else 's',s=15,color=BLUE if g in mgs[:3] else RED,zorder=3)
 syms(ax,gs)
def bar_scale(ax,step=1000,units='1 mm',shift_pt=0):
 xl=ax.get_xlim();yl=ax.get_ylim();x=xl[0]+.06*(xl[1]-xl[0]);y=yl[0]+.07*(yl[1]-yl[0]);ax.plot([x,x+step],[y,y],color=INK,lw=1.6,gid='scale_um_'+str(step));ax.text(x,y+.035*(yl[1]-yl[0]),units,fontsize=8,color=INK,ha='left',va='bottom',bbox=dict(fc='white',ec='none',alpha=.80,pad=.1))
 if shift_pt:
  from matplotlib.transforms import ScaledTranslation
  transform=ax.transData+ScaledTranslation(0,shift_pt/72,ax.figure.dpi_scale_trans)
  ax.lines[-1].set_transform(transform);ax.lines[-1].set_clip_on(False);ax.texts[-1].set_transform(transform);ax.texts[-1].set_clip_on(False)
def mapping(ax,x,y,step=1000,lab='1 mm',scatter=1,col=TEAL,scale_y_shift_pt=0):
 ax.scatter(x,y,s=scatter,marker='.',c=col,alpha=.95,lw=0,rasterized=True);ax.set_aspect('equal');ax.invert_yaxis();ax.margins(x=.055,y=.14);ax.axis('off');bar_scale(ax,step,lab,scale_y_shift_pt)
def mini_table(p,d,fields,headers,idx=MET,ylab=LAB,formats=None):
 left=.252;xs=np.linspace(.31,.91,len(fields));top=.73
 for x,t in zip(xs,headers):p.text(x,top,t,7.05,weight='bold',ha='center')
 for i,(k,lab) in enumerate(zip(idx,ylab)):
  y=top-.105*(i+1);p.text(.03,y,lab,7.15,color=COL.get(k,INK),weight='bold')
  for j,(x,c) in enumerate(zip(xs,fields)):
   v=d.loc[k,c];s='—' if pd.isna(v) else formats[j].format(v) if formats else f'{v:.2f}';p.text(x,y,s,7.15,ha='center')
def two_est(ax,d,field,scale=1,dots=True):
 for j,est in enumerate(EST):
  g=d[d.estimator==est]
  for i,k in enumerate(TYPES):
   v=g[g.reference==k].groupby('sample')[field].mean()*scale;xp=i+(j-.5)*.30
   if dots:ax.scatter(xp+np.linspace(-.072,.072,len(v)),v,color=PC[j],marker=['o','s'][j],s=11,alpha=.78,lw=0)
   ax.plot([xp-.095,xp+.095],[v.mean()]*2,color=PC[j],lw=2.3)
 ax.set_xticks(range(4),['A\nCell count','B\nCell equiv.','C\nArea','D\nPanel RNA']);ax.set_xlim(-.45,3.45)
