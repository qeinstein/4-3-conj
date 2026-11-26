import sys, time
sys.path.insert(0,'/home/fluxx/Workspace/4-3-conj/search')
from kdesign import *
from run_bonndata import parse_boyd, iter_vertices
Kname=sys.argv[1]; nlist=[int(a) for a in sys.argv[2].split(',')]
K={'K4':nx.complete_graph(4),'Petersen':nx.petersen_graph(),'cube':nx.hypercube_graph(3)}[Kname]
pats,mK=patterns(K)
best=0;t0=time.time()
for nv in nlist:
    path=f'/home/fluxx/Workspace/4-3-conj/data/bonndata/vertices/vertices{nv}.txt'
    for idx,line in iter_vertices(path):
        n,E,x=parse_boyd(line); x=[float(v) for v in x]
        if all(v==1 for v in x): continue
        seen=set()
        for k,(u,v) in enumerate(E):
            if x[k]!=1: continue
            E2=E[:k]+E[k+1:]; x2=x[:k]+x[k+1:]
            g,ub,l,(P,T,T2)=kgap(n,E2,x2,u,v,pats,mK)
            L=1.0
            tag=' <<<<' if g>4/3+1e-6 else ''
            if g>best-1e-9 or tag:
                best=max(best,g)
                print(f"n{nv} #{idx} cut {(u,v)}: gap {g:.6f} ub {ub:.6f}  P={P:.4f} T={T:.4f} T2={T2:.4f} 2P+T2={2*P+T2:.4f}{tag}",flush=True)
print('best',best,time.time()-t0)
