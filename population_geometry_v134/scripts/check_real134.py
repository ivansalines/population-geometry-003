"""Optional small integration test. Eight paired samples. No production verdict."""
import json, tempfile
from pathlib import Path
import inspect_population_geometry_v134 as a
from report134 import export_csv
def main():
    L,M=a.load()
    x,y,m,n=16001,17537,'reference',1024
    anchors,crit,pairs,prior,law=a.history_for(x,y,m)
    tag=dict(x=x,y=y,model=m,n=n,tol=a.MAIN,phase='native')
    g=a.Geometry(L,M[m],tag,anchors[n],crit[n])
    grids=a.GRIDS
    try:
        a.GRIDS={'native':(.005,.0055,.006,.0065)}
        out=a.analyze(tag,g,law[x,y,m,n],prior[n],{},a.Tracer(a.MAIN),False)
        a.need(len(out['paired'])==8 and len(out['stops'])==2 and out['summary'][0]['shift_status']=='unresolved','truncated scan')
        with tempfile.TemporaryDirectory() as tmp:export_csv(out,Path(tmp))
        print(json.dumps(dict(widths=a.GRIDS['native'],note='Truncated scan, no crossing estimate',stops=out['stops'],guards=out['guards']),indent=2))
    finally:a.GRIDS=grids
if __name__=='__main__':main()
