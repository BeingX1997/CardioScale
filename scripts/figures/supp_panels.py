from plot_style import *
def sect(a,l):a.set_xticks(range(len(l)),l,fontsize=7);a.set_xlim(-.5,len(l)-.5)
def catpair(a,t,names,labels,colors=(BLUE,RED),marks=('o','s')):
 for j,c in enumerate(names):
  a.plot(np.arange(len(t))+(j-.5)*.14,t[c],marker=marks[j],c=colors[j],ls='none',ms=3.5,label=labels[j])
def build(k,p,d):
 if k=='S1A':
  p.sub('Three successive transcript populations');a=p.ax(.17,.24,.79,.47);x=np.arange(len(d))
  for c,col,mark in [('raw_transcript_rows','#839498','x'),('qv_panel_transcripts',BLUE,'o'),('matched_transcripts',TEAL,'s')]:a.plot(x,d[c]/1e6,ls='none',marker=mark,c=col,ms=3.5)
  sect(a,d.section);a.set_ylabel('Millions of transcripts');p.key([('Raw','#839498','x'),('QV panel',BLUE,'o'),('Matched',TEAL,'s')],dx=.29);p.note('M1–M8, mouse. H1–H3, human. Matched molecules\nhave usable geometry and accepted cell assignment.')
 elif k=='S1B':
  p.sub('Assigned panel counts reconstructed by section');a=p.ax(.17,.24,.78,.48);a.bar(np.arange(len(d)),d.assigned_panel_transcripts/1e6,color=[BLUE]*8+[RED]*3,width=.68);sect(a,d.section);a.set_ylabel('Assigned counts (millions)');p.note(f'Count-matrix differences across {len(d)} sections: '+f'{d.reconstruction_differences.sum():,}.\nAudit tests assigned counts before geometry filtering.')
 elif k=='S1C':
  p.sub('Cell boundaries requiring validity checks');a=p.ax(.17,.25,.78,.47);t=d.assign(initial=d.initially_invalid/d.segmented_cells*100,after=d.postrepair_unusable/d.segmented_cells*100);catpair(a,t,['initial','after'],['Initially invalid','Unusable after'],[RED,TEAL]);sect(a,d.section);a.set_ylabel('Segmented cells (%)');p.key([('Initially invalid',RED,'o'),('Unusable after',TEAL,'s')],dx=.49);p.note('A repair pass retained usable polygons only.\nThe denominator is segmented cells within each section.')
 elif k=='S1D':
  p.sub('M5 / GSM9460460 author cluster dictionary');a=p.ax(.20,.27,.73,.47);x=d.reported_frequency;y=d.observed_frequency;a.scatter(np.log10(1+x),np.log10(1+y),s=13,facecolors='none',edgecolors=BLUE,lw=.75);mx=np.log10(1+max(x.max(),y.max()));a.plot([0,mx],[0,mx],color=DIM,ls=':',lw=.7);a.set(xlabel='Reported frequency, log₁₀(1 + cells)',ylabel='Observed, log₁₀(1 + cells)');p.note(f'{len(d)} clusters. {sum((y==0)&d.broad.eq("EC"))} endothelial labels had zero observed cells.\nInterpret M5 broad-type summaries with caution.')
 elif k=='S2A':
  p.sub('Tissue coverage depends on mask construction');a=p.ax(.17,.31,.79,.44);ls=['cell_support','closing_10','closing_20','closing_40','alpha_R100'];t=d.pivot(index='sample',columns='method',values='area_mm2')
  for g,r in t.iterrows():a.plot(range(5),r[ls],color=BLUE if g in mgs[:3] else RED,alpha=.80,marker='o' if g in mgs[:3] else 's',ms=3.0)
  sect(a,['Cell\nsupport','Close\n10','Close\n20','Close\n40','Alpha\n100']);a.set_ylabel('Mask area (mm²)');p.note('One line per GSM. Closing radii and alpha radius in µm.\nMasks are geometric support estimates.')
 elif k=='S2B':
  p.sub('Disjoint virtual circles leave sampling gaps');a=p.ax(.17,.26,.78,.48);z=d.assign(eligible=d.tissue_eligible_captured_count/d.input_count,excluded=(d.captured_count-d.tissue_eligible_captured_count)/d.input_count,unsampled=d.unsampled_count/d.input_count);t=z.groupby('method')[['eligible','excluded','unsampled']].mean().loc[['transcript_matched','centroid_matched','polygon_matched']]*100;bottom=np.zeros(3)
  for col,color in zip(t.columns,[TEAL,'#93B7B4','#DFE6E7']):a.bar(range(3),t[col],bottom=bottom,color=color,width=.57);bottom+=t[col].to_numpy()
  sect(a,['Coordinates','Centroid','Overlap']);a.set_ylabel('Input panel counts (%)');p.note('Stacks, bottom to top: eligible, captured outside eligible\nspots, unsampled. Equal weight per grid.')
 elif k=='S2C':
  p.sub('Frozen and repaired geometry support');t=d[d['mask']=='repaired_support'];a=p.ax(.17,.24,.78,.48);gsmrange(a,t,'changed_spot_inclusions',mgs);a.set_ylabel('Changed spot inclusions');a.yaxis.set_major_locator(MaxNLocator(integer=True,nbins=4));p.note('Dots show section means and lines span four offsets.\nOnly spot eligibility is compared here.')
 elif k=='S2D':
  p.sub('Matched transcripts outside assigned boundaries');a=p.ax(.17,.24,.78,.48);t=d.set_index('sample').reindex(mgs);a.bar(range(8),(1-t.matched_inside/t.matched)*100,color=[BLUE]*3+[RED]*5,width=.64);syms(a,mgs);a.set_ylabel('Outside assigned polygon (%)');p.note('Denominator: matched transcripts in each mouse GSM.\nPolygon support and segmentation assignment can differ.')
 elif k=='S3A':
  p.sub('Extended grid sensitivity in mouse sections');a=p.ax(.17,.26,.78,.47);ls=d.pivot_table(index=['sample','offset'],columns='method',values='relL1');ac=[x for x in ls if x!='centroid'][0];ls['gap']=ls.centroid-ls[ac]
  for g,v in ls.reset_index().groupby('sample'):
   a.plot(v.offset,v.gap,color=BLUE if g in mgs[:3] else RED,lw=.85,alpha=.85,marker='o' if g in mgs[:3] else 's',markevery=[0,15],ms=2.9)
  a.set(xlabel='Grid offset index',ylabel='Centroid − area, relative L1',xticks=[0,3,7,12,15]);zero(a);p.note('One line per GSM across 16 placements. Formal offsets\nfor cross-study comparison are 0, 3, 12 and 15.')
 elif k=='S3B':
  p.sub('Exact median versus centroid under L1');a=p.ax(.18,.24,.76,.49);w=[d.obs_win.mean(),d.null_win.mean()];t=[d.obs_tie.mean(),d.null_tie.mean()];lo=[d.obs_loss.mean(),1-w[1]-t[1]];b=np.zeros(2)
  for ar,c in zip([w,t,lo],[TEAL,'#C9D3D4',RED]):a.bar([0,1],100*np.array(ar),bottom=b,width=.48,color=c);b+=100*np.array(ar)
  sect(a,['Observed','Conditional null']);a.set_ylabel('Gene comparisons (%)');p.note('From bottom: wins, ties and losses. Each grid contributes\nequally. Mouse reference counts 20–99, all eligible spots.')
 elif k=='S3D':
  p.sub('Numerical diagnostics for conditional medians');a=p.ax(.17,.25,.78,.47);t=d.groupby(['sample','offset'])[['solved','median_differs_rounded','unresolved']].sum().reset_index();t['rate']=100*t.median_differs_rounded/t.solved;gsmrange(a,t,'rate',list(t['sample'].drop_duplicates()));a.set_ylabel('Different from rounding (%)');p.note(f'Across recorded solves: {int(t.unresolved.sum()):,} unresolved.\nDifferences use solved spot–gene outcomes as denominator.')
 elif k=='S4A':
  p.sub('Simulation stability after 20 and 50 repetitions');a=p.ax(.21,.26,.73,.47)
  for i,metric in enumerate(['SSE_area','SSE_centroid','SSE_D']):
   v=d[d.metric==metric];a.scatter(i+np.linspace(-.15,.15,len(v)),100*v.relative_shift,s=13,marker=['o','s','D'][i],c=[TEAL,COL['centroid'],DIM][i])
  sect(a,['Area SSE','Centroid SSE','Difference']);a.set_ylabel('Relative shift (%)');zero(a);p.note('Each dot is a mouse GSM × offset. Simulation runs\nquantify conditional numerical variation.')
 elif k=='S4B':
  p.sub('Signed local cross-terms across the matrix');a=p.ax(.17,.25,.78,.48)
  for j,unit in enumerate(['Gene','Spot']):
   t=d[d.unit==unit].groupby('sample')[['p05','median','p95']].mean().reindex(mgs);x=np.arange(8)+(j-.5)*.22;a.vlines(x,t.p05,t.p95,color=[BLUE,RED][j],lw=.9);a.scatter(x,t['median'],marker=['o','s'][j],s=10,color=[BLUE,RED][j],zorder=3)
  syms(a,mgs);a.set_ylabel('Local η (dimensionless)');zero(a);p.key([('Gene',BLUE,'o'),('Spot',RED,'s')],dx=.34);p.note('Local 5th, 50th and 95th percentiles, then averaged\nover offsets. Intervals describe matrix units.')
 elif k=='S4D':
  p.sub('Shape-stratified residuals after balancing');a=p.ax(.20,.26,.72,.46)
  for j,q in enumerate(['Q1','Q3']):
   for i,axis in enumerate(['balanced_area_um2','balanced_aspect_ratio']):
    v=d[(d.axis==axis)&(d.stratum==q)].groupby('sample').area_SSE_residual_per_1000.mean();a.scatter(i+(j-.5)*.22+np.linspace(-.055,.055,len(v)),v,marker=['o','s'][j],s=15,color=[TEAL,COL['exact_median']][j])
  sect(a,['Cell area','Aspect ratio']);a.set_ylabel('SSE residual / 1,000 counts');zero(a);p.key([('Q1',TEAL,'o'),('Q3',COL['exact_median'],'s')],dx=.35);p.note('Lower and upper strata; each dot averages four offsets.\nShape contrasts are descriptive within support.')
 elif k=='S5A':
  p.sub('Later minus original submission-group means');a=p.ax(.18,.29,.76,.43)
  for i,s in enumerate(SUP):
   t=d[d.support==s];a.scatter(i+np.linspace(-.13,.13,len(t)),t.later_minus_original,s=16,marker='o',color=TEAL);a.plot([i-.22,i+.22],[t.unthinned_gap.mean()]*2,color=RED,lw=1.6)
  sect(a,['All\nmatched','Inside\npolygon','Initially\nvalid']);a.set_ylabel('Area SSE O/E gap');p.note('Teal dots: five compact thinning runs. Rust lines: original\ncount gap. Arithmetic group means give each GSM equal weight.')
 elif k=='S5B':
  p.sub('Detected cell–gene pairs across the panel');a=p.ax(.18,.25,.75,.47);pathmean(a,d,'mean_gene_detection',factor=100);a.set_ylabel('Mean gene detection (%)');p.note('Per-GSM detection averages offsets and repeat draws\nwithin each stage. Three original and five later submissions.')
 elif k=='S5C':
  p.sub('Residual alignment after depth matching');a=p.ax(.17,.25,.78,.47)
  for j,s in enumerate(SUP):
   t=d[(d.stage=='thinned')&(d.support==s)].groupby('sample').eta.agg(['min','mean','max']).reindex(mgs)*100;x=np.arange(8)+(j-1)*.18;a.vlines(x,t['min'],t['max'],color=[TEAL,BLUE,RED][j],lw=.65);a.scatter(x,t['mean'],c=[TEAL,BLUE,RED][j],marker=['o','s','^'][j],s=8)
  syms(a,mgs);zero(a);a.set_ylabel('Cross-term η (%)');p.key([('Matched',TEAL,'o'),('Inside',BLUE,'s'),('Valid',RED,'^')],dx=.31);p.note('Mean and range of offsets and five repeats within GSM.\nη measures alignment in spot × gene matrix space.')
 elif k=='S5D':
  p.sub('Detected CM library through the same thinning');a=p.ax(.19,.25,.74,.47);pathmean(a,d,'median');a.set_ylabel('Median CM panel counts');p.note('CM medians may differ from the all-cell target of 54.\nLines connect section summaries within the matched support.')
 elif k=='S6A':
  p.sub('CM cell fraction and panel-count contribution');a=p.ax(.17,.25,.78,.47);t=d.set_index('sample').reindex(mgs);catpair(a,t[['p','w']]*100,['p','w'],['Cells','Panel counts'],[BLUE,TEAL]);syms(a,mgs);a.set_ylabel('CM share (%)');p.key([('Cells',BLUE,'o'),('Panel counts',TEAL,'s')],dx=.4);p.note('Same approved cells within each GSM. Panel counts\ndescribe detected targets only.')
 elif k=='S6B':
  p.sub('Signed Shapley components of the D28 contrast');a=p.ax(.18,.3,.76,.43);colors=[BLUE,'#9DADAE',TEAL]
  for ix,(gene,gp) in enumerate([('Mb',0),('Pln',0),('Mb',1),('Pln',1)]):
   cols=[['density','composition','state'],['abundance','panel_volume','relative_expression']][gp];v=d.set_index('gene').loc[gene,cols].to_numpy(float);v=100*v/np.abs(v).sum()
   for j,c in enumerate(colors):a.bar(ix+(j-1)*.21,v[j],width=.195,color=c)
  sect(a,['Mb\narea','Pln\narea','Mb\nlibrary','Pln\nlibrary']);a.set_ylabel('Signed component (%)');zero(a);p.note('Within triplet, scaled by sum of absolute components.\nTerms in order: density / mix / state or cells / volume / expression.')
 elif k=='S6C':
  p.sub('Cell and library coverage under type restrictions');a=p.ax(.17,.28,.78,.45)
  for i,r in enumerate(['fixed_all8','dynamic_contrast','all_descriptive']):
   t=d[d.rule==r]
   for j,c in enumerate(['cell_coverage','library_coverage']):a.scatter(i+(j-.5)*.22+np.linspace(-.065,.065,len(t)),t[c]*100,marker=['o','s'][j],s=12,color=[BLUE,TEAL][j])
  sect(a,['Fixed','Contrast','Descriptive']);a.set_ylabel('Included share (%)');p.key([('Cells',BLUE,'o'),('Library',TEAL,'s')],dx=.38);p.note('Sham and D28 GSMs contributing to the contrast.\nType inclusion rules are described in the source table.')
 elif k=='S7B':
  p.sub('Changing the evaluation reference within each GSM');a=p.ax(.20,.26,.74,.46)
  for j,est in enumerate(EST):
   t=d[d.estimator==est].pivot(index='sample',columns='reference',values='MAE').loc[mgs];diff=100*(t['D_panel_transcript']-t['A_centroid_cell']);a.scatter(np.arange(8)+(j-.5)*.16,diff,color=PC[j],marker=['o','s'][j],s=17,zorder=3)
  syms(a,mgs);zero(a);a.set_ylabel('MAE for D minus A (pp)');p.key([('Unit library',PC[0],'o'),('Mean cell',PC[1],'s')],dx=.43);p.note('Negative values indicate lower MAE against panel contribution D. Each point represents one held-out GSM.')
 elif k=='S7C':
  p.sub('Mean detected counts per held-out cell');a=p.ax(.18,.25,.75,.47);t=d.pivot(index='target',columns='type',values='heldout_to_training').reindex(mgs);catpair(a,t,['CM','Non-CM'],['CM','Non-CM'],[BLUE,RED]);syms(a,mgs);a.axhline(1,color=DIM,ls=':',lw=.8);a.set_ylabel('Held-out / training mean');p.key([('CM',BLUE,'o'),('Non-CM',RED,'s')],dx=.37);p.note('Training cells exclude each held-out GSM. A value of\none indicates equal mean detected panel counts.')
 elif k=='S7D':
  p.sub('CM transcript-contribution MAE by spot stratum');a=p.ax(.18,.30,.76,.42);ll=['low_count','high_count','low_boundary','high_boundary']
  for i,l in enumerate(ll):
   v=d[d.stratum==l].groupby('sample').MAE.mean()*100;a.scatter(i+np.linspace(-.13,.13,len(v)),v,color=TEAL,s=11)
  sect(a,['Low\ncount','High\ncount','Low\nbound.','High\nbound.']);a.set_ylabel('CM fraction MAE (pp)');p.note('Unit-library fit against observed panel contribution D.\nDots show within-GSM means over four offsets.')
 else:raise KeyError(k)
