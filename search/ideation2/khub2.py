"""K-of-hubs via galg sequential composition (exact). Each hub copy has OWN length params (full worst case)."""
import sys, time
sys.path.insert(0,'/home/fluxx/Workspace/4-3-conj/engine')
import numpy as np, networkx as nx
from scipy.optimize import linprog
import galg as A
from hubopt import Net
from hubs import hubs_from
class KH:
    def __init__(self,K,hub,shared=True,order=None):
        self.V=order or list(K.nodes()); self.E=list(K.edges()); (_,_,sz,hE,hx,terms)=hub
        self.sz,self.terms=sz,terms; self.net=Net(); nV=len(self.V)
        if shared:
            hp=[self.net.param(nV*w) for w in hx]; self.hp={v:hp for v in self.V}
        else:
            self.hp={v:[self.net.param(w) for w in hx] for v in self.V}
        self.hE=hE; self.hx=hx
        self.ap={e:self.net.param(1.0) for e in self.E} if not shared else None
        if shared: a=self.net.param(float(len(self.E))); self.ap={e:a for e in self.E}
        slot={v:0 for v in self.V}; self.ends={}
        for e in self.E:
            u,v=e; self.ends[e]=((u,slot[u]),(v,slot[v])); slot[u]+=1; slot[v]+=1
    def build(self,ln):
        g=None; names=[]; placed=set(); done=set(); cache={}
        for v in self.V:
            key=tuple(self.hp[v])
            if key not in cache: cache[key]=A.graph_gadget(self.net,ln,self.sz,[(a,b,p) for (a,b),p in zip(self.hE,self.hp[v])],self.terms)
            hg=cache[key]
            g=hg if g is None else A.union(g,hg); names+=[(v,0),(v,1),(v,2)]; placed.add(v)
            for e in self.E:
                if e in done: continue
                (a,b)=self.ends[e]
                if a[0] in placed and b[0] in placed:
                    i,j=names.index(a),names.index(b)
                    g=A.arm(g,i,j,self.ap[e],ln,True); names=[t for t in names if t not in (a,b)]; done.add(e)
        return A.closed_value(g)
    def gap(self,max_iter=500,tol=1e-8,tlimit=300):
        P=self.net.np; xc=np.array(self.net.xcoef); l_eval=np.ones(P)/xc.sum(); rows=[]; best=0; lbest=l_eval; alpha=0.5; t0=time.time(); ub=np.inf
        for it in range(max_iter):
            v,coef=self.build(l_eval); rows.append(np.array(coef,float))
            if v>best: best,lbest=v,l_eval.copy()
            R=np.array(rows)
            res=linprog(np.r_[np.zeros(P),-1.0],A_ub=np.hstack([-R,np.ones((len(R),1))]),b_ub=np.zeros(len(R)),A_eq=np.r_[xc,0.0][None,:],b_eq=[1.0],bounds=[(0,None)]*P+[(None,None)],method='highs')
            ub=-res.fun; l_lp=res.x[:P]
            if ub-best<tol or time.time()-t0>tlimit: break
            if len(rows)>1 and rows[-1]@l_lp>=ub-1e-9: alpha=min(1.0,alpha*1.5+0.1)
            else: alpha=max(0.3,alpha*0.9)
            l_eval=alpha*l_lp+(1-alpha)*lbest
        return best,ub,lbest,it
PET_ORDER=[0,1,5,6,2,7,3,8,4,9]
if __name__=='__main__':
    H=hubs_from(); w=int(sys.argv[1]); W=int(sys.argv[2]); tl=float(sys.argv[3]); sel=sys.argv[4] if len(sys.argv)>4 else None
    K=nx.petersen_graph(); T0=time.time()
    idxs=[int(s) for s in sel.split(',')] if sel else range(len(H))
    for i in idxs:
        if i%W!=w or time.time()-T0>520: continue
        h=H[i]; kh=KH(K,h,order=PET_ORDER); t0=time.time(); lb,ub,l,it=kh.gap(tlimit=tl)
        hubLP=sum(kh.net.xcoef[p]*l[p] for p in set(sum(kh.hp.values(),[])))
        tag=' <<<<<<<<<< ABOVE 4/3' if lb>4/3+1e-6 else ''
        print(f'petersen hub#{i} (v{h[0]}#{h[1]} size {h[2]}): gap {lb:.6f} ub {ub:.6f} hub LP share {hubLP:.3f} iters {it} t={time.time()-t0:.0f}s{tag}',flush=True)
