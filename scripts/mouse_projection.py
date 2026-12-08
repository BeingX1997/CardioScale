from base import *
import project,errors
if __name__=='__main__':
 project.keylist=lambda:[f'visium_o{o:02d}' for o in OFF]
 for g in S:project.work(g)
 z=pd.concat([errors.each(g,k,True) for g in S for k in project.keylist()],ignore_index=True);wr(z,I/'formal_projection_error_metrics.tsv.gz')

