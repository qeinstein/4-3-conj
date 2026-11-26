import sys, os
PFX=os.environ.get('PFX','rho')
sys.path.insert(0,'search')
from run_bonndata import parse_boyd, iter_vertices
for n in sys.argv[1:]:
    tours=set()
    for i,line in iter_vertices(f'data/bonndata/vertices/vertices{n}.txt'):
        _,E,x=parse_boyd(line)
        if all(v==1 for v in x): tours.add(str(i))
    vals=[]
    for line in open(f'results/'+PFX+f'_v{n}.tsv'):
        idx,rec=line.rstrip('\n').split('\t')
        if idx in tours or not rec: continue
        for r in rec.split():
            e,lb,ub=r.split(':'); vals.append((round(float(lb),6),idx,e))
    vals.sort(reverse=True)
    print(n,'path rho',round(4-2/(int(n)-1),6),'| best fractional',vals[:4])
