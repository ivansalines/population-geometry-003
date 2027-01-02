"""Small integration test of off-grid measurements at a historical peak. Excluded from v135 decisions."""
from pathlib import Path
import tempfile
from collections import defaultdict
import inspect_population_geometry_v135 as a
import report135
def main():
    L,M=a.load()
    m='half_slope'
    job=(L,M[m],16001,17537,m,1024,a.MAIN)
    q=a.refs()[a.key(dict(x=16001,y=17537,model=m,n=1024))]
    plan=dict(cross=float(q['cross']),center=float(q['cross'])/2,peak=float(q['peak']),side=q['side'])
    out=defaultdict(list,a.probe_run(job,plan))
    tag=dict(x=16001,y=17537,model=m,n=1024,tol=a.MAIN)
    flags=a.probe_checks(out,plan,tag)
    a.need(len(out['probes'])==20 and len(out['flanks'])==4 and len(out['stops'])==2,'local probe')
    with tempfile.TemporaryDirectory() as t:report135.export_csv(out,Path(t))
    print('PASS 20 local direct returns using a historical peak for integration only. Flags',flags,'calls',
          sum(r['calls'] for r in out['stops']),'misses',sum(r['stalled']+r['limit'] for r in out['stops']))
if __name__=='__main__':main()
