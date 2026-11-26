"""K-of-gadgets: cubic graph K, hubs = zero-length 1/2-triangles, every edge of K = copy of a 2-terminal gadget.
Tour pattern (J,C): J even subgraph of K (odd gadgets, cost P), C connects components of (V,J) (cost T), rest T2.
gap_inf = max_l min_J [ |J| P + (comp(J)-1) T + (m-|J|-comp(J)+1) T2 ] / (m L)."""
import sys, itertools
sys.path.insert(0,'/home/fluxx/Workspace/4-3-conj/engine')
sys.path.insert(0,'/home/fluxx/Workspace/4-3-conj/search')
import numpy as np, networkx as nx
from scipy.optimize import linprog
import chain
def patterns(K):
    V=list(K.nodes()); E=list(K.edges()); m=len(E)
    # cycle space basis
    T=nx.minimum_spanning_tree(K); basis=[]
    for (u,v) in E:
        if not T.has_edge(u,v):
            path=nx.shortest_path(T,u,v); cyc={frozenset((path[i],path[i+1])) for i in range(len(path)-1)}|{frozenset((u,v))}
            basis.append(cyc)
    pats=set()
    for mask in range(1<<len(basis)):
        J=set()
        for i,b in enumerate(basis):
            if mask>>i&1: J^=b
        H=nx.Graph(); H.add_nodes_from(V); H.add_edges_from([tuple(e) for e in J])
        c=nx.number_connected_components(H)
        pats.add((len(J),c-1,m-len(J)-c+1))
    # keep Pareto-minimal (since P,T,T2 >=0 can't prune much; keep all)
    return sorted(pats), m
def kgap(mg,E,x,s,t,pats,mK,max_iter=2000,tol=1e-8,verbose=False):
    ne=len(E); x=np.asarray(x,float)
    RP,RT,RT2=[],[],[]
    l=np.ones(ne)/x.sum(); best=(0,None,None); ub=np.inf
    for it in range(max_iter):
        P,rP,T2,rT2,rT=chain.oracles(mg,E,l,s,t)
        T=float(rT@l)
        val=min(a*P+b*T+c*T2 for a,b,c in pats)/mK
        if val>best[0]: best=(val,l.copy(),(P,T,T2))
        RP.append(rP);RT.append(rT);RT2.append(rT2)
        nv=ne+4; A=[];b_=[]
        for R,k in ((RP,ne),(RT,ne+1),(RT2,ne+2)):
            for row in R:
                a=np.zeros(nv);a[:ne]=-row;a[k]=1;A.append(a);b_.append(0)
        for (pa,pb,pc) in pats:
            a=np.zeros(nv);a[ne+3]=1;a[ne]=-pa/mK;a[ne+1]=-pb/mK;a[ne+2]=-pc/mK;A.append(a);b_.append(0)
        res=linprog(np.r_[np.zeros(ne+3),-1.0],A_ub=np.array(A),b_ub=b_,A_eq=np.r_[x,0,0,0,0][None,:],b_eq=[1.0],
                    bounds=[(0,None)]*ne+[(None,None)]*4,method='highs')
        ub=-res.fun; l=res.x[:ne]
        if verbose: print(it,best[0],ub)
        if ub-best[0]<tol: break
    return best[0],ub,best[1],best[2]
