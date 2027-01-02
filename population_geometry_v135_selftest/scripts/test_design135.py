"""Finite design and independent consistency checks on archived VM data and analytic shapes."""
from collections import defaultdict
import math
import inspect_population_geometry_v135 as a
from inspect_population_geometry_v135 import need, key, v, REF, fit, MAIN
def main():
    a.load()
    # Use v134 observations only where they actually exist.
    expected={a.ident(q):q for q in v.read(REF,'phase_contrast') if float(q['tol']) in a.TOLS}
    seen=defaultdict(list)
    for q in v.read(REF,'paired'):
        if float(q['tol']) in a.TOLS:seen[a.ident(q),q['phase'],int(q['order'])].append(q)
    largest=0.
    for k,r in expected.items():
        anchor=float(a.refs()[k[:4]]['cross'])/2
        rad=a.radii(anchor<.015)
        for phase in ('native','shifted'):
            c=float(r['cross'])
            rs=seen[k,phase,32]
            rows=[dict(width=float(t['width']),value=float(t[r['side']])) for t in rs]
            f,_=fit(rows,'value',c/2,rad[1],3,c)
            largest=max(largest,abs(f['rho']-float(r[phase+'_half_center'])))
        for phase,widths in a.GRIDS.items():
            for rad0 in rad:
                z=[w for w in widths if abs(w-anchor)<=rad0+1e-12]
                need(len(z)>=6 and z[0]<anchor<z[-1],'fixed design coverage')
                need(z[0]>.003 and z[-1]<.073,'shared endpoints inside window')
        if k[0]==16001:
            d=a.old.dip_target(k[0],k[2])
            for phase,widths in a.GRIDS.items():
                need(sum(d-.001-1e-12<=w<=d+.0005+1e-12 for w in widths)==(4 if phase=='native' else 3),'dip support')
    need(largest<1e-11 and len(expected)==54,'prior refit')
    # A true vertex between samples. Ensure a narrow wrong-curvature patch is rejected.
    target=.0082234
    for p,w in a.GRIDS.items():
        f,_=fit([dict(width=t,R=.5-.3*(t-target)**2) for t in w],'R',.0082,.004,4,.0164)
        need(abs(f['peak']-target)<1e-12,'off-grid peak')
        fake=[dict(width=t,R=.5+.3*(t-target)**2) for t in w]
        need(not fit(fake,'R',.0082,.004,4,.0164)[0]['valid'],'convexity')
    # The quartic has positive second derivative near t=.012, but negative at t=0 and t=.05.
    data=[dict(width=1+t,R=.5-(t-.012)**4/12+(.004**2)*(t-.012)**2/2) for t in [i/100 for i in range(-100,101)]]
    need(not fit(data,'R',1.,1.,4,2.)[0]['valid'],'narrow positive curvature')
    print('PASS 54 archived settings, 108 common-center refits, largest absolute ratio difference',largest)
    print('PASS all planned fit windows and dip bands, off-grid vertex, convex and narrow-curvature vetoes.')
if __name__=='__main__':main()
