"""Journal-clean panel definitions. All numeric panels use the frozen panel CSVs."""
from plot_style import *
from matplotlib.patches import Ellipse,FancyBboxPatch
from matplotlib.ticker import FixedLocator,FormatStrFormatter
from matplotlib.colors import ListedColormap
from main_panels import build as base_main
from supp_panels import build as base_supp
def schematic(p):
 p.text(.025,.825,'Schematic',8,color=DIM,va='center')
def draw_cell(a,kind,composition=False):
 a.set(xlim=(0,3),ylim=(0,2.5),aspect='equal');a.axis('off')
 spot=Circle((1.50,1.16),.86,fc='#EDF4F9',ec=BLUE,lw=1);a.add_patch(spot)
 cells=[((.95,1.34),1.77,.96,22,TEAL),((2.13,.90),1.47,.78,-47,PINK)] if composition else [((1.12,1.24),1.96,1.10,24,TEAL)]
 for i,(cen,w,hh,angle,col) in enumerate(cells):
  cell=Ellipse(cen,w,hh,angle=angle,fc='none',ec=col,lw=1.25);a.add_patch(cell)
  if kind in ['Area','composition']:
   e=Ellipse(cen,w,hh,angle=angle,fc=col,ec='none',alpha=.30);e.set_clip_path(spot);a.add_patch(e)
  if kind in ['Centroid','composition']:a.plot(*cen,marker='x',color=COL['centroid'] if not composition else col,ms=6,mew=1.4)
  if kind in ['Observed','composition']:
   offsets=[(-.54,-.11),(-.39,.04),(-.16,-.22),(.04,.24),(.28,.17),(.56,.02)] if i==0 else [(-.30,.08),(-.09,.19),(.11,-.13),(.16,-.26)]
   for dx,dy in offsets:a.plot(cen[0]+dx,cen[1]+dy,'o',ms=2.6,color=col if composition else INK)
 a.add_patch(Circle((1.50,1.16),.86,fc='none',ec=BLUE,lw=1))
def arr(p,xy,to,col=DIM):
 p.f.add_artist(FancyArrowPatch(p.pos(*xy),p.pos(*to),transform=p.f.transFigure,arrowstyle='-|>',color=col,lw=1.0,mutation_scale=8))
def lhead(p,x,y,s):p.text(x,y,s,8.3,weight='bold',ha='center',va='center')
def mark(a,x,y,m,s=28,**kw):return a.scatter(x,y,marker=MK[m],s=s,edgecolors=COL[m],facecolors=COL[m],linewidth=.7,zorder=4,**kw)
def normal_ticks(a,log=False):
 if log:
  for axis in [a.xaxis,a.yaxis]:axis.set_minor_formatter(NullFormatter())
def gapplot(p,d,box,log,unit='Mouse'):
 a=p.ax(*box);x=d.D_null/1e6;y=d.D_obs/1e6
 if unit=='Mouse':
  for co,mk in [('original','o'),('later','s')]:
   z=d[d.cohort==co];a.scatter(z.D_null/1e6,z.D_obs/1e6,color=COL[co],marker=mk,s=23,alpha=.85,zorder=3)
 else:
  for g,mk in zip(hgs,['o','s','^']):
   z=d[d['sample']==g];a.scatter(z.D_null/1e6,z.D_obs/1e6,marker=mk,s=22,color=RED,alpha=.82)
 diag(a,x,y,log);normal_ticks(a,log);return a
def build(k,p,d):
 if k=='1A':
  schematic(p)
  for i,(sp,cl) in enumerate([('mouse',BLUE),('human',RED)]):
   v=d[d.species.eq(sp)];x=.258+i*.48
   p.text(x,.68,f'{len(v)} '+('mouse GSMs' if i==0 else 'human sections'),9,weight='bold',color=cl,ha='center')
   p.text(x,.565,f'{int(v.panel_genes.iloc[0])} panel genes',8,ha='center')
   arr(p,(x,.51),(.46+i*.08,.34),cl)
  lhead(p,.50,.28,'Xenium cell-to-spot projection');p.text(.5,.153,'Four shared grid offsets',8,ha='center')
 elif k=='1D':
  schematic(p)
  for i,(name,tag) in enumerate([('Observed','Molecules'),('Centroid','Cell center'),('Area','Overlap area')]):
   cx=.17+i*.326;a=p.ax(cx-.16,.28,.32,.49,False);draw_cell(a,name)
   lhead(p,cx,.26,{'Observed':'Y · Observed','Centroid':'C · Centroid','Area':'A · Area'}[name]);p.text(cx,.12,tag,8,ha='center')
 elif k=='2C':
  v=d.groupby('method').mean(numeric_only=True)
  for j,(field,heading,ticks) in enumerate([('equal_gene_relL1','Relative L1',[.16,.20,.24]),('equal_gene_relL2','Relative L2',[.30,.33,.36])]):
   a=p.ax(.295+j*.365,.26,.272,.43);basegrid(a)
   lhead(p,.431+j*.365,.795,heading)
   for i,m in enumerate(MET[:-1]):mark(a,v.loc[m,field],i,m,28)
   a.set_ylim(3.5,-.5);a.set_yticks(range(4),LAB[:-1] if not j else ['']*4);a.tick_params(axis='y',length=0);a.set_xticks(ticks);a.set_xlim((.151,.254) if j==0 else (.294,.373))
  p.text(.03,.112,'All-zero reference = 1.00 in both facets',8,color=DIM)
  gain=(v.loc['area_mean','equal_gene_relL1']-v.loc['rounded_mean','equal_gene_relL1'])/(v.loc['area_mean','equal_gene_relL1']-v.loc['exact_median','equal_gene_relL1']);p.text(.03,.037,f'Rounding retains {100*gain:.1f}% of mean-to-median L1 gain',8,color=DIM)
 elif k=='2D':
  v=d[d.scope=='all_qualified'].groupby('method').mean(numeric_only=True);pos=d[d.scope=='observed_positive'].groupby('method').equal_gene_relL1.mean()
  lhead(p,.291,.82,'Positive calls');lhead(p,.773,.82,'Relative L1')
  a=p.ax(.160,.27,.315,.43)
  for m in MET[:-1]:mark(a,v.loc[m,'mean_gene_recall'],v.loc[m,'mean_gene_precision'],m,31)
  a.set(xlim=(.895,1.013),ylim=(.64,.963),xlabel='Recall',ylabel='Precision');a.set_xticks([.90,.95,1.]);a.set_yticks([.7,.8,.9])
  # Magnify the three high-precision operating points, without jitter.
  z=p.ax(.275,.405,.112,.125,False);z.set_facecolor('white')
  for m in ['centroid','rounded_mean','exact_median']:mark(z,v.loc[m,'mean_gene_recall'],v.loc[m,'mean_gene_precision'],m,12)
  z.set(xlim=(.9132,.9194),ylim=(.9205,.928));z.set_xticks([]);z.set_yticks([])
  for sp in z.spines.values():sp.set_visible(True);sp.set_color('#657982')
  a.add_patch(Rectangle((.9132,.9205),.0062,.0075,fill=False,ec='#657982',lw=.6));a.annotate('',xy=(.92,.920),xytext=(.947,.842),arrowprops={'arrowstyle':'-','color':'#657982','lw':.55})
  b=p.ax(.675,.265,.275,.43);basegrid(b)
  for i,m in enumerate(MET[:-1]):
   y=i;x0=pos[m];x1=v.loc[m,'equal_gene_relL1'];b.plot([x0,x1],[y,y],color=COL[m],lw=1)
   b.scatter(x0,y,facecolors='white',edgecolors=COL[m],marker=MK[m],s=24,linewidths=1,zorder=3);mark(b,x1,y,m,25)
  b.set_ylim(3.5,-.5);b.set(xlim=(.085,.256));b.set_xticks([.10,.20]);b.set_yticks(range(4),['Cent.','Area','Round','Med.']);b.tick_params(axis='y',length=0)
  p.text(.50,.080,'L1 markers    Open, Y > 0    Filled, all spots',8,ha='center',color=DIM)
 elif k=='3A':
  schematic(p);a=p.ax(.02,.32,.43,.43,False);a.set(xlim=(0,3.7),ylim=(0,2.1),aspect='equal');a.axis('off')
  a.add_patch(Polygon([[.13,.45],[.4,1.47],[1.17,1.88],[2.18,1.73],[3.3,1.1],[3.1,.44],[1.9,.20],[.85,.25]],closed=True,fc='#D4E9E6',ec=TEAL,lw=1.1))
  for x in [.65,3.04]:a.add_patch(Circle((x,1.05),.61,fc='none',ec=BLUE,lw=1.2))
  for y,t in [( .685,'Fixed cell–gene count  n'),(.535,'Spot overlap probability  w'),(.385,'Unsampled  1 − Σₛ wₛ')]:p.text(.466,y,t,8)
  p.text(.03,.20,'Mean   Σ n w',8.7,weight='bold');p.text(.47,.20,'Variance   Σ n w(1 − w)',8.7,weight='bold')
 elif k in ('3B','3C'):
  a=p.ax(.205,.22,.73,.49);v=d
  if k=='3B':
   p.key([('Area',TEAL,'o'),('Centroid',COL['centroid'],'s')],dx=.35);v=d[d.metric.isin(['SSE_area','SSE_centroid'])];xs='analytic';ys='empirical';field='metric';keys=['SSE_area','SSE_centroid'];cc=[TEAL,COL['centroid']];xl='Analytical SSE';yl='Simulated SSE'
  else:
   p.key([('Original group',BLUE,'o'),('Later group',RED,'s')],dx=.51);xs='expected_area_SSE';ys='observed_area_SSE';field='cohort';keys=['original','later'];cc=[BLUE,RED];xl='Expected area SSE';yl='Observed area SSE'
  for t,c,m in zip(keys,cc,['o','s']):
   z=v[v[field]==t];a.scatter(z[xs]/1e6,z[ys]/1e6,color=c,marker=m,s=22,alpha=.85,zorder=3)
  diag(a,v[xs]/1e6,v[ys]/1e6,True)
  for ax in [a.xaxis,a.yaxis]:
   ax.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'));ax.set_minor_formatter(NullFormatter())
  a.set(xlabel=xl+' (10⁶ counts², log–log)',ylabel=('Simulated' if k=='3B' else 'Observed')+' SSE (10⁶ counts²)')
 elif k=='3D':
  p.key([('Original group',BLUE,'o'),('Later group',RED,'s')],dx=.51);a=gapplot(p,d,(.215,.22,.715,.49),True)
  for ax in [a.xaxis,a.yaxis]:ax.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'))
  a.set(xlabel='Theoretical gap (10⁶ counts², log)',ylabel='Observed gap (10⁶ counts², log)')
 elif k=='4C':
  g=d.groupby('stage').later_minus_original.mean();b=g['before'];h=g['thinned'];a=p.ax(.325,.25,.59,.425);basegrid(a)
  for i,(v,cl) in enumerate([(b,BLUE),(h,TEAL)]):
   a.barh(i,v,height=.37,color=cl);a.text(v+.027,i,f'{v:.3f}',ha='left',va='center',fontsize=8)
  a.set(ylim=(1.55,-.55),xlim=(0,1.91),xlabel='Later minus original O/E');a.set_yticks([0,1],['Original counts','Depth matched']);a.set_xticks([0,.5,1,1.5]);lhead(p,.50,.807,f'{100*(1-h/b):.1f}% reduction')
 elif k=='5A':
  for i,(g,v) in enumerate(d.groupby('sample')):
   cx=.174+.325*i;lhead(p,cx,.80,sid[g]);ax=p.ax(cx-.15,.30,.30,.45,False);mapping(ax,v.x_um,v.y_um,1000,'1 mm',[3.2,7.8,2.35][i],['#245680','#142E40','#994629'][i]);p.text(cx,.208,['Right ventricle','Left ventricle','Septum'][i],8,ha='center');p.text(cx,.095,['Control','Control','Sarcoidosis'][i],8,ha='center',color=DIM)
 elif k=='5D':
  p.key([('Mouse',BLUE,'o'),('Human',RED,'s')],dx=.34);a=p.ax(.16,.20,.79,.505);q=d.groupby('sample').eta.agg(['min','mean','max']).loc[mgs+hgs]*100
  for i,(g,r) in enumerate(q.iterrows()):
   c=BLUE if g in mgs else RED;a.vlines(i,r['min'],r['max'],color=c,lw=1.3);a.plot([i-.11,i+.11],[r['min']]*2,color=c,lw=.7);a.plot([i-.11,i+.11],[r['max']]*2,color=c,lw=.7);a.scatter(i,r['mean'],s=19,marker='o' if g in mgs else 's',color=c,zorder=3)
  syms(a,mgs+hgs);zero(a);a.axvline(7.5,color=GRID,lw=.7);a.set_ylabel('Alignment η (%)')
 elif k=='6A':
  schematic(p);a=p.ax(.005,.30,.385,.405,False);draw_cell(a,'composition',True)
  p.text(.105,.217,'CM',8,ha='center',color=TEAL,weight='bold');p.text(.265,.217,'non-CM',8,ha='center',color=PINK,weight='bold')
  words=[('A','Centroid cell count'),('B','Area-weighted cell equivalents'),('C','Overlap area (µm²)'),('D','Panel transcripts in the spot')]
  for i,(letter,label) in enumerate(words):
   y=.708-i*.146;p.text(.405,y,letter,8.4,weight='bold',color=BLUE);p.text(.469,y,label,8)
  p.text(.50,.075,'CM contribution / all eligible contributions',8,ha='center',color=DIM)
 else:return False
 return True
