"""One real width, checked against the corresponding v130 row."""
import csv,sys
from inspect_population_geometry_v131 import *
def main():
    L,models=parents()
    x,y,m,n=14979,16515,'reference',1024
    a,c,t=read_inputs(x,y,m)
    field=Geometry(L,models[m],dict(x=x,y=y,model=m,n=n),a[n],c[n])
    src=next(z for z in v.read(HIST,'recovery') if key(z)==(x,y,m,n) and float(z['delta'])==.001)
    ev,check=evaluator(field)
    width=float(src['width'])
    rows=[]
    for order in ORDERS:
        q=ev(width,order)
        rows.append(dict(x=x,y=y,model=m,n=n,**q,**check(width,order),delta_diff=q['delta']-.001,ratio_diff=q['ratio']-float(src['ratio'])))
        need(abs(rows[-1]['delta_diff'])<1e-8 and abs(rows[-1]['ratio_diff'])<1e-6,'v130 preflight')
    wr=csv.DictWriter(sys.stdout,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
if __name__=='__main__':main()
