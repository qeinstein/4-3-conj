import sys, time
sys.path.insert(0,'/home/fluxx/Workspace/4-3-conj/search'); sys.path.insert(0,'/home/fluxx/Workspace/4-3-conj/engine')
import numpy as np, networkx as nx
from scipy.optimize import linprog
import grammar as G
from hubopt import Net
from kdesign import patterns
def kscore(expr,pats,mK,max_iter=400,tol=1e-9):
    net=Net(); tree=G.allocate(expr,net); npar=net.np; xc=np.array(net.xcoef)
    ln=np.ones(npar)/xc.sum(); RP,RT,RT2=[],[],[]; best=(0,None); ub=np.inf
    for it in range(max_iter):
        g=G.build(tree,net,ln); (P,cP),(T,cT),(T2,cT2)=G.ptt(g)
        val=min(a*P+b*T+c*T2 for a,b,c in pats)/mK
        if val>best[0]: best=(val,(P,T,T2))
        RP.append(cP);RT.append(cT);RT2.append(cT2)
        nv=npar+4;Aub=[];b=[]
        for R,k in ((RP,npar),(RT,npar+1),(RT2,npar+2)):
            for row in R:
                a=np.zeros(nv);a[:npar]=-row;a[k]=1;Aub.append(a);b.append(0)
        for (pa,pb,pc) in pats:
            a=np.zeros(nv);a[-1]=1;a[npar]=-pa/mK;a[npar+1]=-pb/mK;a[npar+2]=-pc/mK;Aub.append(a);b.append(0)
        c=np.zeros(nv);c[-1]=-1
        res=linprog(c,A_ub=np.array(Aub),b_ub=b,A_eq=np.r_[xc,0,0,0,0][None,:],b_eq=[1.0],bounds=[(0,None)]*npar+[(None,None)]*4,method='highs')
        ub=-res.fun; ln=res.x[:npar]
        if ub-best[0]<tol: break
    return best,ub
Kname=sys.argv[1]; depth=int(sys.argv[2])
K={'K4':nx.complete_graph(4),'Petersen':nx.petersen_graph(),'cube':nx.hypercube_graph(3)}[Kname]
pats,mK=patterns(K)
for d,lv in enumerate(G.exprs(depth)):
    for e in lv:
        t0=time.time()
        (v,ptt),ub=kscore(e,pats,mK)
        flag=' <<<<< ABOVE 4/3' if v>4/3+1e-7 else ''
        print(f"{Kname} d{d} {G.show(e):30s} gap {v:.6f} ub {ub:.6f} PTT2={tuple(round(q,4) for q in ptt)} {time.time()-t0:.1f}s{flag}",flush=True)
