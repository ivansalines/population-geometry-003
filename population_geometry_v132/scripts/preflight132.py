"""One real mirrored window. The full shifted scan belongs on the VM."""
import csv,sys
from inspect_population_geometry_v132 import *
def main():
    L,models=load()
    x,y,m,n=14979,16515,'reference',1024
    a,c,_=parent.read_inputs(x,y,m)
    field=Geometry(L,models[m],dict(x=x,y=y,model=m,n=n),a[n],c[n])
    src=next(z for z in v.read(H,'scan') if key(z)==(x,y,m,n) and float(z['width'])==.05 and int(z['order'])==24)
    ev=evaluator(field)
    K,Q,U,V=references()[x,y,m,n]
    w=.05
    rows=[]
    for order in ORDERS:
        f=ev(w,order,1);b=ev(w,order,-1)
        F=f['ratio'];B=b['ratio']
        rows.append(dict(x=x,y=y,model=m,n=n,width=w,order=order,forward=F,backward=B,prior=float(src['ratio']),
            gap=F-float(src['ratio']),odd=(F-B)/2,even=(F+B-1)/2,odd_pred=K*w+U*w**3,even_pred=Q*w**2+V*w**4,
            forward_error=f['error'],backward_error=b['error']))
        need(abs(rows[-1]['gap'])<1e-6 and not f['bad_sign'] and not b['bad_sign'],'preflight')
    wr=csv.DictWriter(sys.stdout,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
if __name__=='__main__':main()
