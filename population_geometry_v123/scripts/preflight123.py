"""Coarse reference check at three frame weights. No zero search."""
from inspect_population_geometry_v123 import *
L,M=v.load()
print('x,panels,frame,sign,position,rotation,mixed,relative,omega,slip')
for x,y in v.D['bridges']:
 for n in (32,128):
    arcs=[h.Arc(h.law(L,M['reference'],x,y,k,[1.,0.]),n) for k in ('CF','EF')]
    pair=lambda s:tuple(q.at(s) for q in arcs)
    for f in (0.,.5,1.):
        for sg,l,r in [(1,.7,.95),(-1,.1,.4)]:
            s,z,k,res=refine(pair,f,sg,l,r)
            parts=split(pair(s),f,sg)
            need(abs(sum(parts[:3])-k)<1e-10,'closure')
            print(x,n,f,sg,s,*parts[:5],sep=',')
