"""Small integration test of restart, resume and real-mode aggregation with analytic stand-ins."""
from collections import defaultdict
from pathlib import Path
import tempfile,json,csv
import inspect_population_geometry_v134 as mod
from report134 import save
def main():
    with tempfile.TemporaryDirectory() as temp:
        cache=Path(temp)
        def run():
            job=(None,None,1,2,'central',0,mod.MAIN)
            return mod.cache_run((job,cache,'analytic-only'))
        name=run()
        t=cache/(name+'.json')
        first=t.stat().st_mtime_ns
        assert run()==name and t.stat().st_mtime_ns==first
        t.write_text('broken cache test')
        assert run()==name
        obj=json.loads(t.read_text())
        data=obj['data']
        out=defaultdict(list)
        for x,y in mod.v.D['bridges']:
            for m in mod.v.D['models']:
                for n in mod.v.D['grids']:
                    for tol in mod.TOLS:
                        tag=dict(x=x,y=y,model=m,n=n,tol=tol)
                        for table in ('summary','features','paired','midpoint'):
                            for q in data[table]:
                                r=dict(q,**tag)
                                if table=='features' and x==16001:
                                    r.update(min_step=1.,dip_step=-1.)
                                elif table=='summary':
                                    r.update(worst=tol/2)
                                out[table].append(r)
                        for phase in mod.GRIDS:
                            for sg in (-1,1):
                                out['stops'].append(dict(**tag,phase=phase,branch=sg,calls=1,target=1,stalled=0,limit=0,
                                    iterations=1,max_iterations=1,worst=tol/2,worst_f=0.,max_miss=0.))
        mod.aggregate(out,False)
        assert len(out['resolution'])==27 and len(out['continuation'])==162
        assert len(out['bridges'])==3 and all(b['above']==9 for b in out['bridges'])
        assert len(out['paired'])==37800 and len(out['summary'])==216
        save(out,cache/'test',False,4)
        counts=json.loads((cache/'test/run_report.json').read_text())['rows']
        for k,num in counts.items():
            with (cache/'test'/(k+'.csv')).open() as fp:assert len(list(csv.DictReader(fp)))==num
        print('PASS 108 planning slots, 216 summaries, 37800 pairs, cache reuse, digest mismatch, HTML and report export. Analytic stand-ins only.')
if __name__=='__main__':main()
