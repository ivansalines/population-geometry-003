"""Sample-only preview. No v129 solves."""
from inspect_population_geometry_v129 import *
from report129 import board
import itertools
parent()
cases=[]
for k,g in itertools.groupby(v.read(R/'inputs','path'),lambda r:(int(r['x']),int(r['y']),r['model'],int(r['n']))):
    if k[2:]!=('reference',4096):continue
    a=[enrich({f:float(q[f]) for f in ('frame','vp','vm','kp','km','G1')}) for q in g]
    i=min(range(len(a)),key=lambda j:a[j]['E'])
    cases.append(dict(x=k[0],y=k[1],model=k[2],n=k[3],critical=1/a[i]['E'],critical_f=a[i]['frame'],right=1/a[-1]['E'],left=1/a[0]['E'],points=[[q[u] for u in ('frame','vp','vm','det','E')] for q in a],birth=[],stress=[]))
need(len(cases)==3,'reference cases')
board(cases,R/'preview/population_geometry_v129_recovery_v128_preview.html','Preview · v128 samples only')
