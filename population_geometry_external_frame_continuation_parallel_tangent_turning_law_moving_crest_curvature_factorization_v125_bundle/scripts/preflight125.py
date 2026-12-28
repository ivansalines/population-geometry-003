"""Coarse guard and replay check. No external turning search."""
from inspect_population_geometry_v125 import *
L,M=v.load()
print('x,n,minimum_sampled_speed,guard_frame,max_midpoint_stationarity')
for x,y in v.D['bridges']:
    n=64
    arcs=[h.Arc(h.law(L,M['reference'],x,y,k,[1.,0.]),n) for k in ('CF','EF')]
    pair=lambda s:tuple(q.at(s) for q in arcs)
    g=min(regularity(pair(j/n)) for j in range(n+1))
    err=max(refine(pair,.5,sg,l,r)[-1] for sg,l,r in ((1,.7,.95),(-1,.1,.4)))
    print(x,n,*g,err,sep=',')
