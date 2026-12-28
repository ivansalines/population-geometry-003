"""One real window per invocation, without a full scan."""
from inspect_population_geometry_v130 import *
import csv
def main():
    L,M=parent()
    x,y,n=16001,17537,1024
    def rows(name):
        return (q for q in v.read(R/'inputs',name) if int(q['x'])==x and q['model']=='reference' and int(q['n'])==n)
    data={float(q['frame']):q for q in rows('path')}
    r=next(q for q in rows('birth') if float(q['delta'])==1e-7)
    p={k:float(r[k]) if r[k] else None for k in ('delta','drift','entry','exit','lag_ratio','loss')}
    p['integral']=float(next(q for q in rows('recovery_check') if float(q['delta'])==p['delta'])['integral'])
    arcs=[h.Arc(h.law(L,M['reference'],x,y,k,[1.,0.]),n) for k in ('CF','EF')]
    @lru_cache(None)
    def pair(s):return tuple(q.at(s) for q in arcs)
    @lru_cache(None)
    def fn(f,lam):
        a=round(512*f)/512;old=data[a]
        pred=[float(old[k])+(f-a)*float(old[u]) for k,u in [('sp','up'),('sm','um')]]
        states,_=solve(pair,f,pred)
        return rotation(pair_row({},f,*states),lam)
    tag=dict(x=x,y=y,model='reference',n=n)
    c=next(rows('critical'));out=defaultdict(list)
    jet=local(tag,fn,float(c['critical_f']),float(c['critical']),out)
    measure(tag,p,fn,jet,out)
    row=out['recovery'][0]
    w=csv.DictWriter(sys.stdout,fieldnames=row,lineterminator='\n');w.writeheader();w.writerow(row)
if __name__=='__main__':main()
