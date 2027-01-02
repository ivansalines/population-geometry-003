"""Small independent width probe. No global maximum or crossing decision."""
import csv, json, sys, platform
from collections import defaultdict
import inspect_population_geometry_v134 as old
from inspect_population_geometry_v134 import R, MAIN, ORDERS, need

def main():
    L,M=old.load()
    x,y,m,n=16001,17537,'half_slope',1024
    a,c,*_=old.history_for(x,y,m)
    tag=dict(x=x,y=y,model=m,n=n,tol=MAIN)
    out=defaultdict(list)
    field=old.Geometry(L,M[m],tag,a[n],c[n])
    trace=old.Tracer(MAIN)
    prior={}
    for q in old.v.read(R/'inputs/v134','paired'):
        if old.key(q)==(x,y,m,n) and float(q['tol'])==MAIN:
            prior[float(q['width']),int(q['order'])]=float(q['backward'])
    with old.instrument(dict(tag,phase='native'),trace,out):
        fn=old.parent.evaluator(field)
        for i in range(60,69):
            w=i/8000
            for order in ORDERS:
                r=fn(w,order,-1)
                row=out['evaluations'][-1]
                before=prior.get((w,order))
                need((before is None)==(i%2==1),'width provenance')
                row.update(phase=['p0','p25','p50','p75'][i%4],vm_backward=before,
                           replay_error=None if before is None else abs(before-r['ratio']))
    rows=out['evaluations']
    need(len(rows)==18 and old.core.refine is old.original_refine,'probe count')
    g=field.guards()
    need(g['max_stationarity']==max(q['worst'] for q in rows) and 2*g['solves']==sum(q['solved'] for q in rows),'probe counts')
    path=R/'preview/preflight.csv'
    with path.open('w',newline='') as fp:
        wr=csv.DictWriter(fp,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
    info=dict(python=sys.version,platform=platform.platform(),rows=len(rows),**tag,**g,
              misses=sum(q['limit']+q['stalled'] for q in rows),max_replay=max(q['replay_error'] or 0. for q in rows))
    path.with_suffix('.json').write_text(json.dumps(info,indent=2)+'\n')
    print(json.dumps(info,indent=2))
    for q in rows:
        print(q['width'],q['phase'],q['order'],round((q['ratio']-.5)*1e6,7),q['replay_error'])
if __name__=='__main__':main()
