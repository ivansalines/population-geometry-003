"""Display only the v129 measurements and interpolation-based review."""
from inspect_population_geometry_v130 import *
from report130 import board
def main():
    parent()
    def rows(name):return [r for r in v.read(R/'inputs',name) if r['model']=='reference' and int(r['n'])==4096]
    checks={(r['x'],r['delta']):float(r['integral']) for r in rows('recovery_check')}
    cases=[]
    for p in rows('critical'):
        x=p['x'];a=[]
        for r in rows('birth'):
            if r['x']!=x:continue
            q={k:float(r[k]) for k in ('delta','width','loss','drift','entry','exit')}
            z=checks[x,r['delta']]
            a.append(dict(**q,ratio=z,cubic=q['loss']/q['width']**3,
                cubic_prediction=float(p['loss_C'])/float(p['width_C'])**3,
                old_ratio=float(r['lag_ratio']) if r['lag_ratio'] else None,interpolated=None,curve=None))
        sel=[r for r in a if 1e-6<=r['delta']<=1e-4];b,m=regress(sel)
        cases.append(dict(x=int(x),y=int(p['y']),model='reference',n=4096,rows=a,intercept=b,slope=m,
            exponent=fit([r['width'] for r in sel],[r['loss'] for r in sel])))
    board(cases,R/'preview/population_geometry_v130_half_recovery_v129_preview.html','Preview · v129 data only')
if __name__=='__main__':main()
