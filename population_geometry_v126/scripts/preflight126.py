"""Small real-input check at the central weight only."""
from inspect_population_geometry_v126 import *
L,M=v.load()
print('x,n,frame,W,G,G1,W2,center_height_slope')
for x,y in v.D['bridges']:
    n=64
    arcs=[h.Arc(h.law(L,M['reference'],x,y,k,[1.,0.]),n) for k in ('CF','EF')]
    pair=lambda s:tuple(q.at(s) for q in arcs)
    states=[]
    for sg,l,r in ((1,.7,.95),(-1,.1,.4)):
        s=refine(pair,.5,sg,l,r)[0]
        states.append(state(s,geometry(pair(s),.5)))
    q=pair_row({},.5,*states)
    print(x,n,.5,*[q[k] for k in ('W','G','G1','W2','Ch1')],sep=',')
