from plot_style import *
def build(k,p,d):
 if k=='1B':
  p.sub('Segmented-cell centroids from real sections')
  for i,(g,z) in enumerate(d.groupby('sample',sort=False)):
   ax=p.ax(.025+.485*i,.20,.45,.53,False);mapping(ax,z.x_um,z.y_um,1000,'1 mm',1.1,BLUE if i==0 else RED,scale_y_shift_pt=(-6.72 if i==1 else 0));p.text(.25+.48*i,.824,sid[g]+'  '+g,7.1,weight='bold',ha='center')
  p.note('Lowest accession in each study, selected before\nexamining projection errors. Each map has a scale bar.')
 elif k=='1C':
  a=p.ax(.026,.205,.945,.555,False);box=d[d.object=='roi'];x0,y0=box.iloc[0][['x_um','y_um']];x1,y1=box.iloc[1][['x_um','y_um']]
  for _,v in d[d.object=='cell_boundary'].groupby('group'):a.plot(v.x_um,v.y_um,color='#96ABA9',lw=.36,zorder=1)
  v=d[d.object=='transcript'];a.scatter(v.x_um,v.y_um,s=1.10,color=TEAL,lw=0,alpha=.72,rasterized=True,zorder=2)
  v=d[d.object=='centroid'];a.scatter(v.x_um,v.y_um,s=4,marker='x',color=COL['centroid'],lw=.5,zorder=3)
  for r in d[d.object=='qualified_spot'].itertuples():a.add_patch(Circle((r.x_um,r.y_um),d.spot_diameter_um.iloc[0]/2,fill=False,ec=BLUE,lw=1.15,zorder=4))
  a.set(xlim=(x0,x1),ylim=(y1,y0),aspect='equal');a.axis('off')
  # Put the scale in the panel margin. Its horizontal coordinates remain in tissue micrometres.
  from matplotlib.transforms import blended_transform_factory
  tr=blended_transform_factory(a.transData,a.transAxes);start=x0+.04*(x1-x0)
  a.plot([start,start+50],[-.088,-.088],transform=tr,clip_on=False,color=INK,lw=1.6,gid='scale_um_50')
  a.text(start+55,-.088,'50 µm',transform=tr,clip_on=False,va='center',ha='left',fontsize=8,color=INK)
  p.note('Dots, molecules. Crosses, centroids. Grey, cell outlines.\nCircles are 55 µm across, with 100 µm centre spacing.')
 elif k=='2A':
  p.key([('Area',TEAL,'o'),('Centroid',COL['centroid'],'s')],dx=.28)
  for j,(c,lab) in enumerate([('relL1','Relative L1'),('relL2','Relative L2')]):
   a=p.ax(.19,.53-j*.31,.76,.225);t=d.groupby(['sample','method'])[c].mean().unstack().loc[mgs];ii=np.arange(8);a.vlines(ii,t.area,t.centroid,color='#BAC6C6',lw=1.25)
   for m,mk in [('area','o'),('centroid','s')]:a.scatter(ii,t[m],marker=mk,s=14,color=COL[m],zorder=3)
   syms(a,mgs);a.yaxis.set_major_locator(MaxNLocator(3));a.set_ylabel(lab);a.set_ylim(bottom=0)
   if not j:upper(a)
  p.note('One mean per GSM, over four fixed grid shifts.')
 elif k=='2B':
  p.key([('L1',INK,'o'),('SSE',BLUE,'s')],dx=.25);z=d.groupby(['sample','lower']).mean(numeric_only=True).groupby('lower').mean();a=p.ax(.17,.32,.80,.42)
  for c,col,mk,ls in [('L1_area_win',INK,'o','-'),('SSE_area_win',BLUE,'s','--')]:a.plot(range(6),100*z[c],color=col,marker=mk,ls=ls,ms=3.6)
  a.set_xticks(range(6),BT);a.set(ylim=(-5,106),ylabel='Genes favoring area (%)');a.set_yticks([0,50,100])
  p.note('Bins use total observed counts per gene.\nMean genes per grid: '+', '.join(str(round(x)) for x in z.n_genes)+'.')
 elif k in ['4A','4B']:
  p.key([('Original',BLUE,'o'),('Later',RED,'s')],dx=.35);a=p.ax(.20,.28,.74,.48)
  y='median_nonzero' if k=='4A' else 'area_OE';pathmean(a,d,y)
  if k=='4A':
   target=int(d.target.iloc[0]);a.axhline(target,color='#697C80',ls='--',lw=.85);a.set_ylabel('Panel counts / positive cell');p.note(f'Dashed line, target {target}. Realized grid-specific medians\nrange from {d.query("stage==\'thinned\'").median_nonzero.min():g} to {d.query("stage==\'thinned\'").median_nonzero.max():g}.')
  else:a.set_ylabel('Observed / expected area SSE');p.note('Lines connect within-GSM means. “Original” and\n“later” refer to submission groups.')
 elif k=='4D':
  p.key([('Original counts',BLUE,'o'),('Depth matched',TEAL,'s')],dx=.48);q=d.groupby(['support','stage']).later_minus_original.mean().unstack().loc[SUP];a=p.ax(.34,.31,.61,.42);basegrid(a)
  for i,(_,v) in enumerate(q.iterrows()):
   a.plot([v.thinned,v['before']],[i,i],color='#97A9A9');a.scatter(v['before'],i,color=BLUE,s=21);a.scatter(v.thinned,i,color=TEAL,marker='s',s=19)
  ycats(a,SL);a.set(xlim=(0,1.53),xlabel='Group difference in O/E');p.note('Inside includes the polygon boundary. Initially valid\nrestricts cells by their pre-repair geometry.')
 elif k=='5B':
  p.key([('L1',INK,'o'),('L2 norm',TEAL,'D')],dx=.30);a=p.ax(.18,.27,.77,.48);dt=d.pivot(index=['sample','offset'],columns='method',values=['L1','relL2','SSE'])
  for met,col,mk,shift in [('L1',INK,'o',-.11),('relL2',TEAL,'D',.11)]:
   v=(100*(1-dt[met].area/dt[met].centroid)).groupby('sample').mean().loc[mgs+hgs];a.scatter(np.arange(11)+shift,v,marker=mk,s=18,color=col)
  syms(a,mgs+hgs);a.axvline(7.5,ls=':',color='#8E9EA0',lw=.8);zero(a);a.set_ylabel('Reduction from centroid (%)');p.note('Positive values favour area. H1 has higher area L1\nat all four shifts. L2 reductions use the norm.')
 elif k=='5C':
  p.key([('Mouse',BLUE,'o'),('Human',RED,'s')],dx=.31);z=d[d.stratum.isin(bins)]
  for j,(v,yl) in enumerate([('area_wins_L1','L1 wins (%)'),('area_wins_SSE','SSE wins (%)')]):
   a=p.ax(.19,.53-j*.30,.77,.21)
   for sp,mk in [('mouse','o'),('human','s')]:
    w=z[z.species==sp].groupby('stratum')[v].mean().loc[bins]*100;a.plot(range(6),w,color=COL[sp.capitalize()],marker=mk,ms=3,ls='-' if sp=='mouse' else '--')
   a.set(ylim=(-5,105),ylabel=yl);a.set_yticks([0,100]);a.set_xticks(range(6),BT if j else ['']*6)
  p.note('Observed counts per gene within each panel.\nFractions are averaged with equal section weights.')
 elif k=='6B':
  p.key([('Unit library',PC[0],'o'),('Counts per cell',PC[1],'s')],dx=.42);q=d.groupby('sample').mean(numeric_only=True).loc[mgs];a=p.ax(.18,.29,.77,.46);i=np.arange(8)
  a.vlines(i,100*q.unit_CM_transcript_fraction,100*q.cell_CM_equiv_fraction,color='#ADBDBD')
  for c,co,mk in [('unit_CM_transcript_fraction',PC[0],'o'),('cell_CM_equiv_fraction',PC[1],'s')]:a.scatter(i,q[c]*100,s=18,color=co,marker=mk)
  syms(a,mgs);a.set_ylabel('Estimated CM fraction (%)');p.note(f'Maximum difference in fitted expression =\n{d.max_abs_fitted_difference.max():.2e} counts after reference rescaling.')
 elif k in ['6C','6D']:
  p.key([('Unit library',PC[0],'o'),('Counts per cell',PC[1],'s')],dx=.42);a=p.ax(.18,.30,.78,.43);two_est(a,d,'MAE' if k=='6C' else 'signed_bias',100,True);a.set_ylabel('MAE (percentage points)' if k=='6C' else 'Signed bias (pp)')
  if k=='6D':zero(a);p.note('Specify the target, reference units, loss, observation,\ndetection depth and geometric support.')
  else:p.note('Each dot is one held-out GSM. Bars mark mean MAE.\nReference D uses the same measured panel as the fit.')
 else:raise ValueError(k)
