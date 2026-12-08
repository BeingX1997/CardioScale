"""Additional sensitivity displays and legacy data panels using journal style."""
from journal_panels import *
def fill_panel(k,p,d):
 if build(k,p,d):return
 if k=='S3C':
  a=p.ax(.18,.25,.76,.47);zero(a)
  for i,m in enumerate(MET[:-1]):
   v=d[d.method==m].set_index('sample').reindex(mgs[:3]).relative_bias*100
   for j,z in enumerate(v):mark(a,i+(j-1)*.105,z,m,22,alpha=.85)
  a.set_xticks(range(4),['Centroid','Area','Rounded','Median']);a.set(xlim=(-.50,3.5),ylabel='Relative count bias (%)');p.text(.03,.817,'All zero = −100% in M1, M2 and M3',8,color=DIM)
 elif k=='S4C':
  q=d.pivot(index='sample',columns=['axis','stratum'],values='area_SSE_residual_per_1000')
  a=p.ax(.21,.238,.72,.49);zero(a)
  for i,g in enumerate(mgs[:3]):
   vals=[q.loc[g,(t,'CM')]-q.loc[g,(t,'Non-CM')] for t in ['type','matched_type']]
   a.plot([0,1],vals,color=BLUE,marker=['o','s','^'][i],mfc=['white',BLUE,'white'][i],mew=1.1,ms=5,lw=1.0)
  p.key([(sid[g],BLUE,m) for g,m in zip(mgs[:3],['o','s','^'])],dx=.26);a.set_xticks([0,1],['Before balancing','After balancing']);a.set(xlim=(-.19,1.19),ylabel='CM − non-CM residual¹');p.text(.04,.050,'¹ Area SSE per 1,000 matched panel counts',8,color=DIM)
 elif k=='S6D':
  names=['Raw count','Density','Log mean'];a=p.ax(.342,.185,.615,.565,False)
  grids=['bin_'+str(i) for i in (10,25,55,100)];cols=['raw','density_mm2','logmean'];v=np.array([d[d.gene==g].set_index('grid').loc[grids,c].values for g in ['Mb','Pln'] for c in cols]);sg=np.sign(v)
  a.set(xlim=(-.5,3.5),ylim=(5.5,-.5))
  for (i,j),val in np.ndenumerate(sg):a.add_patch(Rectangle((j-.5,i-.5),1,1,fc={-1:'#DAE7F0',0:'#FFFFFF',1:'#F3DBCE'}[int(val)],ec='none',lw=0))
  for (i,j),val in np.ndenumerate(sg):a.text(j,i,'+' if val>0 else '−' if val<0 else '0',va='center',ha='center',weight='bold',color=INK)
  a.set_yticks(range(6),[g+' · '+n for g in ['Mb','Pln'] for n in names]);a.set_xticks(range(4),['10','25','55','100']);a.set_xlabel('Square-bin width (µm)');a.tick_params(length=0);a.axhline(2.5,color='white',lw=2.5)
  for sp in a.spines.values():sp.set_visible(False)
  p.text(.03,.819,'Direction of D28 minus Sham',8,color=DIM)
 elif k=='S7A':
  a=p.ax(.174,.232,.315,.485);b=gapplot(p,p.fetch('5D').query("species=='Human'"),(.662,.232,.296,.485),False,'Human')
  for i,m in enumerate(MET[:-1]):
   v=d[d.method==m].equal_gene_relL1.to_numpy();mark(a,np.full(len(v),i)+np.linspace(-.09,.09,len(v)),v,m,16)
  a.set_xticks(range(4),['C','A','R','M']);a.set(xlim=(-.52,3.52),ylabel='Relative L1');lhead(p,.30,.825,'Preselected genes');lhead(p,.81,.825,'SSE gaps')
  b.set(xlabel='Null (10⁶ counts²)',ylabel='Observed (10⁶ counts²)');b.set_xticks([.3,.6,.9]);b.set_yticks([.3,.6,.9]);p.text(.03,.060,'C, centroid · A, area · R, rounded · M, median',8,color=DIM)
 else:
  p.legacy=True;(base_supp if k.startswith('S') else base_main)(k,p,d);p.legacy=False
  if k=='6B':p.text(.06,.045,f'Max |Δ fitted counts| = {d.max_abs_fitted_difference.max()*1e12:.2f} × 10⁻¹²',8,color=DIM)
  if k=='1C':p.key([('Molecules',TEAL,'o'),('Centroids',COL['centroid'],'x')],dx=.43)
  if k=='1B':p.text(.51,.055,'Segmented-cell centroids',8,ha='center',color=DIM)
  if k=='S1B':p.text(.03,.819,'Cell–gene count differences = 0',8,color=DIM)
  if k=='S2D':p.key([('Original group',BLUE,'s'),('Later group',RED,'s')],dx=.48)
  if k=='4A':p.text(.865,.82,'Target 54',8,ha='center',color=DIM)
  if k in ('S2A','S2C','S3A','S5B','S5D'):p.key([('Original group',BLUE,'o'),('Later group',RED,'s')],dx=.48)
  if k=='S1D':p.text(.03,.819,'M5 · GSM9460460',8,color=DIM)
  if k=='S2B':p.key([('Eligible',TEAL,'s'),('Excluded','#93B7B4','s'),('Unsampled','#CFDCDD','s')],dx=.318)
  if k=='S3B':p.key([('Win',TEAL,'s'),('Tie','#A7B6B8','s'),('Loss',RED,'s')],dx=.31)
  if k=='S5A':p.key([('Depth matched',TEAL,'o'),('Original',RED,'_')],dx=.42)
  if k=='S6B':p.text(.126,.836,'Area   density / mix / state',8);p.text(.126,.757,'Library   cells / volume / expression',8)
