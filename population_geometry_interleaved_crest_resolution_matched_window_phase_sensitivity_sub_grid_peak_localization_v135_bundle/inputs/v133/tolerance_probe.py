#!/usr/bin/env python3
"""Small, optional post-hoc check. Only a stopping test in the crest solver changes."""
import csv
import inspect
import io
import sys
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
VM=HERE/'population_geometry_v133'
sys.path.insert(0,str(VM/'scripts'))
import inspect_population_geometry_v133 as run
import inspect_population_geometry_v127 as core
from inspect_population_geometry_v123 import refine

def probe():
    L,models=run.load()
    # Restrict the check to one arc grid and quadrature order.
    grid,order=1024,32
    with (VM/'paired.csv').open() as fp:
        vm={(int(t['x']),t['model'],float(t['width'])):t for t in csv.DictReader(fp)
            if int(t['n'])==grid and int(t['order'])==order}
    src=inspect.getsource(refine)
    token='if abs(d)<2e-13:break'
    if src.count(token)!=1 or core.refine is not refine:
        raise RuntimeError('Unexpected refinement routine')
    try:
        for x,y,m,widths in [(16001,17537,'reference',[.005,.0055,.006,.0065,.008,.0085]),
                              (16001,17537,'back',[.006,.0065,.007,.0075]),
                              (14977,16513,'back',[.003,.0035])]:
            anchors,crit,_=run.pg.parent.read_inputs(x,y,m)
            for tol in (2e-13,2e-14,2e-15):
                core.refine=refine
                if tol!=2e-13:
                    ns=refine.__globals__.copy()
                    exec(src.replace(token, f'if abs(d)<{tol!r}:break'),ns)
                    core.refine=ns['refine']
                g=run.Geometry(L,models[m],dict(x=x,y=y,model=m,n=grid),anchors[grid],crit[grid])
                ev=run.evaluator(g)
                for w in widths:
                    g.diag.clear()
                    b=ev(w,order,-1)
                    f=ev(w,order,1) if x==14977 else None
                    old=vm[x,m,w]
                    yield dict(x=x,y=y,model=m,n=grid,order=order,tol=tol,width=w,
                        backward=b['ratio'],vm_backward=old['backward'],forward=f['ratio'] if f else None,
                        vm_forward=old['forward'] if f else None,even=(f['ratio']+b['ratio']-1)/2 if f else None,
                        vm_even=old['even'] if f else None,back_error=b['error'],level_gap=b['level_gap'],
                        worst_stationarity=g.guards()['max_stationarity'],solves=g.guards()['solves'])
    finally:
        core.refine=refine

if __name__=='__main__':
    buf=io.StringIO()
    for i,r in enumerate(probe()):
        if not i:
            writer=csv.DictWriter(buf,fieldnames=r,lineterminator='\n')
            writer.writeheader()
        writer.writerow(r)
        print(r['x'],r['model'],r['tol'],r['width'],(r['backward']-.5)*1e6,r['even'],flush=True)
    (HERE/'tolerance_probe.csv').write_text(buf.getvalue())
