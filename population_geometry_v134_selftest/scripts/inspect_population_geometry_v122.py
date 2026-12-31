#!/usr/bin/env python3
"""Implicit ordered-root jets and signed normal curvature in normalized arc."""
import sys,math,csv,json,platform,statistics as st
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from bisect import bisect_right
from pathlib import Path
import inspect_population_geometry_v119 as v
R=v.R
need=v.need
def dot(x,y):return (x.conjugate()*y).real
def cross(x,y):return (x.conjugate()*y).imag
def jet(terms,p):
    # q and coefficient, first and second time derivatives. Include zero-weight terms.
    rows=[(q,a*e,b*e,c*e) for q,a,b,c in terms for e in [math.exp(q*p)]]
    def F(i,j):return math.fsum(r[1+j]*r[0]**i for r in rows)
    d=F(1,0);rel=abs(d)/math.fsum(abs(q*a) for q,a,b,c in rows)
    residual=abs(F(0,0))/math.fsum(abs(a) for q,a,b,c in rows)
    need(rel>1e-12 and residual<1e-9,'root conditioning or residual')
    a=-F(0,1)/d
    b=-(F(0,2)+2*F(1,1)*a+F(2,0)*a*a)/d
    c=-(3*F(1,2)*a+3*F(2,1)*a*a+F(3,0)*a**3+3*b*(F(1,1)+F(2,0)*a))/d
    return (p,a,b,c),rel,residual
def law(L,A,x,y,partner,diag):
    h={1<<L.index('DE'):1,1<<L.index(partner):-1}
    def fn(t):
        _,roots,err,_=v.point(A,x,y,h,t)
        need(err>=0,'two ordered simple roots required')
        terms=[]
        for i,(q,c) in A[0].items():
            l=int(bool(x&i));d=int(bool(y&i))-l;k=h.get(i,0)
            terms.append((q,c*(l+d*(t+k*t*(1-t))),c*d*(1+k*(1-2*t)),-2*c*d*k))
        result=[]
        for p in roots:
            j,r,e=jet(terms,p);result.append(j)
            diag[0]=min(diag[0],r);diag[1]=max(diag[1],e)
        return tuple(complex(a,b) for a,b in zip(*result))
    return fn
def demo_curve(side):
    def fn(t):
        a=2*math.pi
        return tuple(complex(.2+.3*t if k==0 else .3 if k==1 else 0,
            (.65+.18*t if k==0 else .18 if k==1 else 0)+side*.012*a**k*math.sin(a*t+k*math.pi/2)) for k in range(4))
    return fn
def normjet(d,e,g):
    r=abs(d);need(r>1e-13,'degenerate speed or blended tangent')
    u=d/r;rp=dot(u,e);rpp=(dot(e,e)+dot(d,g)-rp**2)/r
    w=(e-rp*u)/r
    return u,w,(g-rpp*u-2*rp*w)/r,r,rp,rpp
class Arc:
    def __init__(self,fun,n):
        self.fun=fun;self.n=n
        speeds=[abs(fun(i/(2*n))[1]) for i in range(2*n+1)]
        self.low=min(speeds);need(self.low>1e-13,'stationary arc')
        self.cum=[0.];self.poly=[]
        for i in range(n):
            a,b,c=speeds[2*i:2*i+3]
            l=4*b-3*a-c;q=2*(a+c-2*b)
            if q>0 and 0<-l/(2*q)<1:need(a-l*l/(4*q)>0,'nonmonotone arc')
            self.poly.append((a,l,q))
            self.cum.append(self.cum[-1]+(a+4*b+c)/(6*n))
        self.length=self.cum[-1];self.err=0
    def at(self,s):
        need(0<=s<=1,'arc domain')
        z=s*self.length;j=min(self.n-1,bisect_right(self.cum,z)-1)
        a,b,c=self.poly[j];target=(z-self.cum[j])*self.n
        lo=0.;hi=1.;u=(z-self.cum[j])/(self.cum[j+1]-self.cum[j])
        for _ in range(45):
            e=u*(a+u*(b/2+u*c/3))-target
            if abs(e)<2e-15*self.length*self.n:break
            if e>0:hi=u
            else:lo=u
            w=u-e/(a+b*u+c*u);u=w if lo<w<hi else (lo+hi)/2
        self.err=max(self.err,abs(e)/(self.length*self.n))
        need(self.err<1e-12,'arc inverse')
        p,d,g,h=self.fun((j+u)/self.n)
        T,Tp,Tpp,r,rp,_=normjet(d,g,h)
        k=self.length/r
        return p,self.length*T,self.length*k*Tp,self.length*k*k*(Tpp-Tp*rp/r)
def profile(pair,f):
    a,b=pair
    u,w,h,*_=normjet(*[(1-f)*a[j]+f*b[j] for j in (1,2,3)])
    d,e,g=[a[j]-b[j] for j in range(3)]
    return cross(u,d),cross(w,d)+cross(u,e),cross(h,d)+2*cross(w,e)+cross(u,g)
def refine(fun,f,l,r,sg):
    a=profile(fun(l),f)[1]*sg;b=profile(fun(r),f)[1]*sg
    need(a>=0>=b,'stationary bracket')
    for _ in range(38):
        s=(l+r)/2
        if sg*profile(fun(s),f)[1]>0:l=s
        else:r=s
    s=(l+r)/2;z,d,h=profile(fun(s),f)
    need(sg*z>0 and sg*h<0,'non-simple crest')
    return s,z,d,-sg*h
def audit(job):
    L,A,x,y,m,demo=job
    tag=dict(x=x,y=y,model=m);out=defaultdict(list)
    ns=[32,64,128] if demo else [1024,2048,4096]
    metrics=[[1.,0.],[1.,0.]]
    funcs=[lru_cache(maxsize=24000)(demo_curve(2*i-1) if demo else law(L,A,x,y,k,metrics[i])) for i,k in enumerate(('CF','EF'))]
    prev={}
    for n in ns:
        arcs=[Arc(fn,n) for fn in funcs]
        @lru_cache(maxsize=30000)
        def pair(s):return tuple(q.at(s) for q in arcs)
        samples=[pair(i/n) for i in range(n+1)]
        for j in range(17):
            f=j/16;key=dict(**tag,n=n,frame=f)
            vals=[profile(q,f) for q in samples];peaks=[];counts=[]
            for sg in (1,-1):
                candidates=[]
                for i in range(n):
                    if sg*vals[i][1]>0>=sg*vals[i+1][1] and max(sg*vals[i][0],sg*vals[i+1][0])>0:
                        candidates.append(refine(pair,f,i/n,(i+1)/n,sg))
                need(candidates,'no signed interior crest')
                peaks.append(max(candidates,key=lambda q:sg*q[1]));counts.append(len(candidates))
            (s,z,d,k),(a,b,da,ka)=peaks
            need(min(s,a,1-s,1-a,abs(a-s)/2)>.02,'mirror window')
            def N(q):return profile(pair(q),f)[0]
            diffs=[[],[],[]]
            for i in range(-50,51):
                u=i*.02/50;p=N(a+u)/b;direct=N(s+u)/z;mirror=N(s-u)/z
                for vec,value in zip(diffs,(direct,mirror,1)):vec.append((p-value)**2)
                if n==ns[-1]:out['shapes'].append(dict(**key,offset=u,negative=p,direct=direct,mirror=mirror))
            direct,mirror,flat=[math.sqrt(math.fsum(q)/101) for q in diffs]
            old=prev.get(j)
            out['crests'].append(dict(**key,position=s,height=z,curvature=k,negative_at=a,negative_height=b,negative_curvature=ka,
                positive_count=counts[0],negative_count=counts[1],stationarity=max(abs(d),abs(da)),position_delta=abs(s-old[0]) if old else None,
                curvature_delta=abs(k-old[1]) if old else None,direct=direct,mirror=mirror,flat=flat,margin=min(direct,flat)-mirror))
            prev[j]=s,k
            for step in (.002,.001,.0005):
                est=(N(s+2*step)-16*N(s+step)+30*z-16*N(s-step)+N(s-2*step))/(12*step**2)
                out['checks'].append(dict(**key,step=step,estimate=est,relative_error=abs(est-k)/k))
        for i,q in enumerate(arcs):
            out['arcs'].append(dict(**tag,n=n,partner=('CF','EF')[i],length=q.length,min_speed=q.low,inverse_error=q.err,
                min_slope_ratio=metrics[i][0] if not demo else None,max_residual=metrics[i][1] if not demo else None))
    return out
def controls():
    # exp(p) - (1+t+t²)=0
    for t in (.1,.3,.6):
        w=1+t+t*t;g=(1+2*t)/w
        z,_,_=jet([(1.,1.,0.,0.),(0.,-w,-1-2*t,-2.)],math.log(w))
        need(max(abs(a-b) for a,b in zip(z[1:],(g,2/w-g*g,2*g**3-6*g/w)))<1e-12,'implicit test')
    # circular arc of radius one, nonuniform clock
    def circle(t):
        a=1+t;u=complex(math.cos(t+t*t/2),math.sin(t+t*t/2))
        return u,1j*a*u,(1j-a*a)*u,(-3*a-1j*a**3)*u
    c=Arc(circle,32)
    for s in (.13,.67):
        q=c.at(s)
        need(max(abs(z-q[0]*(1.5j)**k) for k,z in enumerate(q))<1e-12,'arc chain')
def compare(out,demo):
    if demo:
        import inspect_population_geometry_v121 as h
        def rows():
            for n in (32,64,128):
                for a,b in h.phases:
                    t=h.grid(n,b)
                    curves=[[(p.real,p.imag) for u in h.grid(n,a) for p in [demo_curve(i)(u)[0]]] for i in (-1,1)]
                    fn=h.projector(curves,t,'hermite')
                    for j in range(17):
                        z=fn(j/16);p=h.peaks(z,t)[0];neg=h.peaks(z,t,-1)[0]
                        d,m,c=h.mirror(z,t,neg,p)
                        yield dict(x=1,y=2,model='demo',n=n,frame=j/16,source=a,observer=b,position=p[0],height=p[1],curvature=p[2],margin=min(d,c)-m)
        src=rows()
    else:
        src=(r for r in v.read(R/'inputs','envelope') if r['method']=='hermite' and float(r['radius'])==0)
    def key(r):return int(r['x']),r['model'],int(r['n']),float(r['frame'])
    lookup={key(r):r for r in out['crests']};seen=set()
    for r in src:
        q=lookup[key(r)];a=float(r['source']);b=float(r['observer'])
        seen.add((key(r),a,b))
        out['comparison'].append(dict(**{k:q[k] for k in ('x','y','model','n','frame')},source=a,observer=b,
            hermite=float(r['curvature']),relative_bias=float(r['curvature'])/q['curvature']-1,
            position_bias=float(r['position'])-q['position'],height_bias=float(r['height'])-q['height'],
            hermite_margin=float(r['margin']),same_verdict=int((float(r['margin'])>0)==(q['margin']>0))))
    need(len(seen)==len(out['comparison'])==10*len(lookup),'Hermite pairing')
def main():
    demo='--self-test' in sys.argv;dest=Path(sys.argv[sys.argv.index('--out-dir')+1])
    controls()
    if demo:jobs=[(None,None,1,2,'demo',True)]
    else:
        L,M=v.load()
        need(v.sha(R/'inputs/envelope.csv')==next(line.split()[0] for line in (R/'inputs/output_sha256.txt').read_text().splitlines() if line.endswith('./envelope.csv')),'v121 envelope')
        jobs=[(L,A,x,y,m,False) for x,y in v.D['bridges'] for m,A in M.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for i,chunk in enumerate(pool.map(audit,jobs)):
            for k,rows in chunk.items():out[k].extend(rows)
            print('V122 BRIDGE/MODEL',i+1,'/',len(jobs),flush=True)
    compare(out,demo)
    if demo:
        need(max(r['relative_error'] for r in out['checks'] if r['n']==128)<1e-5,'curvature check')
        need(max(r['mirror'] for r in out['crests'])<1e-10,'reflection control')
    from report122 import save
    save(out,dest,demo)
    print('V122 COMPLETE',dest)
if __name__=='__main__':main()
