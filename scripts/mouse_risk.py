from core_b import *
if __name__=='__main__':
 rows=[]
 for g in S:
  c,ge,f,n,eligible=cellbasis(g)
  for o in OFF:
   spots0,ok,y,a,ct,w=matset(g,o);var=(w-w.multiply(w))@n;r=calc(y,a,ct,var);assert np.isclose(r['D_obs'],r['D_null']+r['cross_term'],atol=1e-4,rtol=1e-9);rows.append(dict(sample=g,cohort=phase(g),offset=o,support='matched',qualified_spots=int(ok.sum()),panel_genes=len(f),**r))
 wr(rows,K/'full_analytic_risk_summary.csv')

