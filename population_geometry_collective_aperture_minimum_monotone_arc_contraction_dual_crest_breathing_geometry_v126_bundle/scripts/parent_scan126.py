"""Descriptive baseline from the parent's fixed grid, without root refinement."""
import csv, sys
from pathlib import Path
from collections import defaultdict
from inspect_population_geometry_v126 import v,R
rows=defaultdict(dict)
for r in v.read(R/'inputs','path'):
    key=int(r['x']),int(r['y']),r['model'],int(r['n'])
    rows[key][float(r['frame']),int(r['sign'])]=r
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow('x y model n pairs sampled_min_f sampled_min_W max_G1 min_W2 steps_without_contraction'.split())
for key,rs in rows.items():
    pairs=[]
    for i in range(-96,225):
        f=i/128
        p,m=rs[f,1],rs[f,-1]
        pairs.append((f,*(float(p[k])-float(m[k]) for k in ('height','position','drift','Hff'))))
    f,a,*_=min(pairs,key=lambda q:q[1])
    w.writerow([*key,len(pairs),f,a,max(q[3] for q in pairs),min(q[4] for q in pairs),sum(b[2]>=d[2] for d,b in zip(pairs,pairs[1:]))])
