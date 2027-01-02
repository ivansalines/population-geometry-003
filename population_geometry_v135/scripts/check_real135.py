"""Small integration test of the actual input path on the additional quarter meshes."""
import tempfile
from pathlib import Path
from collections import defaultdict
import inspect_population_geometry_v135 as a
import report135
def main():
    L,M=a.load()
    job=L,M['half_slope'],16001,17537,'half_slope',1024,a.MAIN
    full=a.GRIDS
    result=defaultdict(list)
    try:
        # Only the three interior widths required by the old band check. No crossing inference.
        a.GRIDS={phase:tuple(w for w in full[phase] if .005<=w<=.0065) for phase in ('quarter','three_quarter')}
        for phase in a.GRIDS:
            r=a.phase_run(job,phase)
            a.need(len(r['paired'])==6 and r['summary'][0]['side']=='unresolved','truncated real probe')
            a.merge(result,r)
        with tempfile.TemporaryDirectory() as t:report135.export_csv(result,Path(t))
        print('Paired observations',len(result['paired']),'individual stationary calls',sum(r['calls'] for r in result['stops']),
              'missed',sum(s['misses'] for s in result['summary']),'no shift inference')
    finally:a.GRIDS=full
if __name__=='__main__':main()
