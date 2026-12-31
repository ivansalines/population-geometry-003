"""Three diagnostic widths, both orientations and quadrature orders."""
import csv,sys
from inspect_population_geometry_v133 import *
def main():
    L,models=load()
    x,y,m,n=16001,17537,'reference',1024
    a,c,_=pg.parent.read_inputs(x,y,m)
    field=Geometry(L,models[m],dict(x=x,y=y,model=m,n=n),a[n],c[n])
    ev=evaluator(field)
    rows=[]
    for w in (.003,.008,.013):
      for order in ORDERS:
        f=ev(w,order,1);b=ev(w,order,-1)
        F=f['ratio'];B=b['ratio']
        rows.append(dict(x=x,y=y,model=m,n=n,width=w,order=order,forward=F,backward=B,odd=(F-B)/2,even=(F+B-1)/2,delta=f['delta'],max_error=max(f['error'],b['error']),edge=f['edge_norm'],bad_sign=f['bad_sign']))
    wr=csv.DictWriter(sys.stdout,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
if __name__=='__main__':main()
