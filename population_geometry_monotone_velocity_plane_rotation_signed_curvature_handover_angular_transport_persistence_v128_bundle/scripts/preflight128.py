"""Small input check only. No event search."""
from inspect_population_geometry_v128 import *
import csv,sys
def main():
    L,M=parent()
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('x y n frame blend_min min_curvature arc_error positive negative G G1 Ch1 rate det'.split())
    for x,y in v.D['bridges']:
        n=64
        arcs=[h.Arc(h.law(L,M['reference'],x,y,k,[1.,0.]),n) for k in ('CF','EF')]
        pair=lambda s:tuple(z.at(s) for z in arcs)
        samples=[pair(i/n) for i in range(n+1)]
        floor=min(regularity(p)[0] for p in samples)
        for f in (1.75,HIGH):
            pred=[prev.refine(pair,f,sign,l,r)[0] for sign,l,r in ((1,.7,.95),(-1,.1,.4))]
            states,z=solve(pair,f,pred);q=orient(pair_row({},f,*states))
            a=checkpoint(pair,samples,f,q)
            w.writerow([x,y,n,f,floor,min(r[3] for r in z),a['arc_error'],a['positive'],a['negative'],q['G'],q['G1'],q['Ch1'],q['rate'],q['det']])
if __name__=='__main__':main()
