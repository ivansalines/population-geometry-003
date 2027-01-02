"""Small analytic checks of recovery, guarded reductions, holdouts and cache. No VM measurements."""
import tempfile, json, copy, contextlib, io
from pathlib import Path
from collections import defaultdict
import inspect_population_geometry_v135 as a
import report135 as report
from inspect_population_geometry_v135 import need
def main():
    a.check_grids()
    with tempfile.TemporaryDirectory() as t:
        path=Path(t)
        job=(None,None,1,2,'central',0,a.MAIN)
        def run():
            log=io.StringIO()
            with contextlib.redirect_stdout(log):o=a.execute(job,path,'test')
            return o,log.getvalue()
        o,first=run()
        s,repeat=run()
        need(o==s and first.count('V135 DONE')==5 and repeat.count('V135 REUSE')==5,'resume')
        a1=path/(a.job_id(job)+'_quarter.json')
        a1.write_text('broken cache')
        s,log=run()
        need(o==s and log.count('V135 REUSE')==4 and log.count('V135 DONE')==1,'recovery')
        need(len(o['holdout'])==8 and len(o['matched'])==84,'fit coverage')
        need(len(o['point_cuts'])==3*next(q['count'] for q in o['matched'] if q['phase']==a.POOL and q['primary']),'cuts')
        need(a.sign([.499,.501])=='mixed' and a.sign([.5])=='mixed' and a.both(['above','unresolved'])=='unresolved','fail closed')
        x=defaultdict(list,copy.deepcopy(o))
        x['probes']=[]
        plan=a.design(defaultdict(list,{'paired':o['paired'],'summary':o['summary']}),True)
        x['sensitivity']=[];x['flanks']=[]
        need(a.verdict(x,plan,True)['shift_status']=='unresolved','missing probe')
        groups=defaultdict(list)
        for k,r in o.items():
            for n in (1024,2048,4096):
                for tol in a.TOLS:
                    for q in r:
                        z=dict(q,x=16001,y=17537,n=n,tol=tol,model='reference')
                        if k=='shape':z.update(dip_step=1.,notch_depth=1.,fine_depth=1. if n<4096 else -1.)
                        groups[k].append(z)
        # Controlled reduction with the same model repeated on all three bridges.
        for k,r in list(groups.items()):
            for row in list(r):
                for x,y in a.v.D['bridges']:
                    for m in a.v.D['models']:
                        if x==16001 and m=='reference':continue
                        if k not in ('shape','sensitivity'):continue
                        groups[k].append(dict(row,x=x,y=y,model=m))
        a.rollup(groups,False)
        need(len(groups['resolution'])==27 and all(p['notch']=='not_persistent' for p in groups['persistence']),'rollup')
        report.export_csv(groups,path)
        need(len(groups['bridges'])==3,'bridges')
        for q in groups['shape']:q['fine_depth']=1.
        for k in ('resolution','bridges','persistence'):groups[k].clear()
        a.rollup(groups,False)
        need(all(p['notch']=='persistent' for p in groups['persistence']),'notch positive')
    print('PASS cache replay, corrupt entry, guard vetoes, reductions, holdouts, cuts, dictionary and persistence.')
if __name__=='__main__':main()
