import sys; sys.path.insert(0,'/home/fluxx/Workspace/4-3-conj/engine')
import numpy as np, rigid, time
from scipy.optimize import linprog
def rgap(t, max_iter=3000, tol=1e-7, verbose=False, tlimit=500):
    """stabilised (in-out) row generation for rigid.Template"""
    m=len(t.E); x=t.x; l_eval=np.ones(m)/x.sum(); rows=[]; best=0; lbest=l_eval.copy(); ub=np.inf; alpha=0.5; t0=time.time()
    for it in range(max_iter):
        cost,o,y=t.min_tour(l_eval); r=t.row(o,y); rows.append(r)
        if cost>best: best,lbest=cost,l_eval.copy()
        R=np.array(rows)
        res=linprog(np.r_[np.zeros(m),-1.0],A_ub=np.hstack([-R,np.ones((len(R),1))]),b_ub=np.zeros(len(R)),
                    A_eq=np.r_[x,0.0][None,:],b_eq=[1.0],bounds=[(0,None)]*m+[(None,None)],method='highs')
        ub=-res.fun; l_lp=res.x[:m]
        if verbose and it%20==0: print(it,best,ub,flush=True)
        if ub-best<tol or time.time()-t0>tlimit: break
        if len(rows)>1 and r@l_lp>=ub-1e-9: alpha=min(1.0,alpha*1.5+0.1)
        else: alpha=max(0.3,alpha*0.9)
        l_eval=alpha*l_lp+(1-alpha)*lbest
    return best,ub,lbest
