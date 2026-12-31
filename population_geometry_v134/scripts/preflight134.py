"""Small real-data check on one direction, one arc grid and five widths only."""
import csv, sys, json, platform
from collections import defaultdict
from inspect_population_geometry_v134 import (R,PRIOR,Geometry,Tracer,load,history_for,instrument,parent,
        BASE,MAIN,FLOOR,need,core,original_refine,GRIDS)
def main():
    L,models=load()
    x,y,m,n=16001,17537,'reference',1024
    a,c,rows,_,_=history_for(x,y,m)
    out=defaultdict(list)
    for tol in (BASE,MAIN,FLOOR):
        tag=dict(x=x,y=y,model=m,n=n,tol=tol,phase='probe')
        field=Geometry(L,models[m],tag,a[n],c[n])
        trace=Tracer(tol)
        with instrument(dict(tag,phase='native'),trace,out):
            fn=parent.evaluator(field)
            for w in (.0055,.00575,.006,.00625,.0065):
                b=fn(w,32,-1)
                row=out['evaluations'][-1]
                row.update(phase='native' if w in GRIDS['native'] else 'shifted',
                     vm_backward=rows[n].get((w,32),{}).get('backward',''))
                need(w in GRIDS[row['phase']],'phase')
                print(tol,w,b['ratio'],row['worst'],row['stalled']+row['limit'],flush=True)
        need(core.refine is original_refine and field.guards()['max_stationarity']==max(q['worst'] for q in out['evaluations'] if q['tol']==tol),'preflight tracer')
    path=R/'preview'/'preflight.csv'
    with path.open('w',newline='') as fp:
        wr=csv.DictWriter(fp,fieldnames=out['evaluations'][0])
        wr.writeheader()
        wr.writerows(out['evaluations'])
    path.with_suffix('.json').write_text(json.dumps(dict(python=sys.version,platform=platform.platform(),rows=15,order=32,n=1024,model='reference',x=16001,y=17537),indent=2))
if __name__=='__main__':main()
