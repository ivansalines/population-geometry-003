"""Small input sanity check only. No scientific inference."""
import inspect_population_geometry_v122 as h
L,M=h.v.load()
print('panels,x,position,height,curvature,relative_stencil_discrepancy')
for panels in [32,128]:
 for x,y in h.v.D['bridges']:
  a,b=[h.Arc(h.law(L,M['reference'],x,y,k,[1,0]),panels) for k in ('CF','EF')]
  pair=lambda s:(a.at(s),b.at(s))
  N=lambda s:h.profile(pair(s),.5)[0]
  z=[h.profile(pair(i/32),.5) for i in range(33)]
  for j in range(32):
   if z[j][1]>0>=z[j+1][1]:
    s,p,d,c=h.refine(pair,.5,j/32,(j+1)/32,1)
    t=.002
    est=(N(s+2*t)-16*N(s+t)+30*p-16*N(s-t)+N(s-2*t))/(12*t*t)
    print(panels,x,s,p,c,abs(est-c)/c,sep=',')
