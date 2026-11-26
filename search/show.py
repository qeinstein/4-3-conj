import sys, json, os
sys.path.insert(0, 'search'); sys.path.insert(0,'engine')
from run_bonndata import parse_boyd, iter_vertices
lst, res = sys.argv[1], sys.argv[2:]
rows=[]
for r in res:
    for line in open(r):
        i,g,l=line.split('\t'); rows.append((float(g),int(i),json.loads(l)))
rows.sort(reverse=True)
top=rows[:int(os.environ.get('TOP','3'))]
want={i:(g,l) for g,i,l in top}
for idx,line in iter_vertices(lst):
    if idx in want:
        g,l=want[idx]; n,E,x=parse_boyd(line)
        print(f"idx {idx} n {n} gap {g:.6f} |E|={len(E)}")
        for e,xv,lv in zip(E,x,l): print(f"   {e} x={xv} l={lv:.4f}")
from collections import Counter
print(Counter(round(g,6) for g,_,_ in rows).most_common(8))
