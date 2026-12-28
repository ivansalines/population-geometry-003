#!/usr/bin/env python3
"""Population Geometry v132 | Paired angular areas and finite-width events."""
import argparse,sys,math,json
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import inspect_population_geometry_v131 as parent
from inspect_population_geometry_v131 import R,v,need,rule,bisect,Geometry,key
H=R/'inputs/v131'
WIDTHS=tuple(i/1000 for i in range(13,74,2))
ORDERS=(16,32)
BANDS=((.013,.061),(.021,.069),(.029,.073))
STEPS=(.002,.003,.004)
def load():
    digests={s.split(maxsplit=1)[1]:s.split()[0] for s in (H/'SHA256SUMS').read_text().splitlines()}
    for name in ['local_law.csv','local_law.py','population_geometry_v131/scan.csv','population_geometry_v131/summary.csv','population_geometry_v131/run_report.json','population_geometry_v131/output_sha256.txt']:
        need(v.sha(H/Path(name).name)==digests['./'+name],name)
    need(not json.loads((H/'run_report.json').read_text())['synthetic'],'synthetic parent')
    return parent.parents()
def references():
    return {key(q):tuple(float(q[j]) for j in 'KQUV') for q in v.read(H,'local_law') if float(q['radius'])==.125}
def cubic_shift(K,Q,U):
    return -U*K/(8*Q*Q) if K>0 and Q<0 else None
class Control:
    fc=0.;lc=0.
    def __init__(self,m):
        self.B,E,F,G={'central':(-.064,1.6,-.1,2.4),'mirror':(.064,1.6,.1,2.4),
             'flipped':(-.064,1.6,-.4,2.4),'symmetric':(0.,1.6,0.,.2),
             'positive_even':(.064,-.6,-.1,-1.)}[m]
        self.poly=(1.,self.B,E,F,G)
        B=self.B;K=-3*B/16;Q=4*K*K-3*E/20
        U=-(2*K*Q+K**3/3+B*(.75*Q+11*K**2/8)+E*.75*K+F*27/256)/.75
        V=-(2*K*U+Q**2+K*K*Q+B*(.75*U+2.75*K*Q+K**3)+E*(.75*Q+1.75*K*K)+.75*K*F+G*207/2240)/.75
        self.law=K,Q,U,V
    def level(self,f):return -f*f
    def rate(self,f,lam):return (f*f+lam)*sum(z*f**i for i,z in enumerate(self.poly))
    def exact(self,w,sg):
        def net(r):
            t=.5+r
            return math.fsum(c*(sg*w)**i*((t**(i+3)-(-.5)**(i+3))/(i+3)-.25*(t**(i+1)-(-.5)**(i+1))/(i+1)) for i,c in enumerate(self.poly))
        return sum(bisect(net,.2,.8,1e-14))/2

def evaluator(field):
    @lru_cache(None)
    def window(w):
        need(.005<=w<=.075,'domain')
        fc=field.fc
        fn=lambda l:field.level(l)-field.level(l+w)
        a,b=bisect(fn,fc-w,fc,5e-13)
        l=min((a,b,(a+b)/2),key=lambda x:abs(fn(x)));r=l+w
        lam=(field.level(l)+field.level(r))/2
        need(l<fc<r and lam<field.lc,'straddling')
        def g(t):return field.rate(l+w*(.5+t),lam)/w**2
        return dict(entry=l,exit=r,delta=field.lc-lam,drift=lam,level_gap=abs(fn(l)),
            bad_sign=sum(g(t)>=0 for t in [-.45,-.25,0,.25,.45])+sum(g(s*t)<=0 for s in (-1,1) for t in [.55,.75,1,1.25]),
            edge=max(abs(g(.5)),abs(g(-.5)))),g
    @lru_cache(None)
    def point(w,n,sg):
        meta,g=window(w)
        def area(r):
            return (1+r)*math.fsum(b*g(sg*(-.5+x*(1+r))) for x,b in rule(n))
        C=-area(0)
        need(C>0 and area(.8)>0,'balance bracket')
        r=.46;best=(math.inf,None)
        for i in range(8):
            f=area(r);best=min(best,(abs(f)/C,r))
            if abs(f)/C<1e-10:break
            d=g(sg*(.5+r));need(d>0,'nonpositive return rate')
            r-=f/d;need(0<r<.8,'return range')
        err,r=best
        if isinstance(field,Control):need(abs(field.exact(w,sg)-r)<1e-10,'exact control')
        return dict(**meta,width=w,order=n,side=sg,ratio=r,balance=area(.5)/C,error=err,edge_norm=meta['edge']/C)
    return point

def regress(xs,ys,degree):
    # Small centered least squares on x = w². Reorthogonalized modified Gram-Schmidt.
    mid=(max(xs)+min(xs))/2;scale=(max(xs)-min(xs))/2
    dot=lambda a,b:math.fsum(x*y for x,y in zip(a,b))
    cols=[];upper=[[0.]*(degree+1) for _ in range(degree+1)]
    for j in range(degree+1):
        a=[((x-mid)/scale)**j for x in xs]
        for _ in range(2):
            for i,b in enumerate(cols):
                u=dot(a,b);upper[i][j]+=u;a=[s-u*t for s,t in zip(a,b)]
        upper[j][j]=math.sqrt(dot(a,a));cols.append([s/upper[j][j] for s in a])
    c=[dot(q,ys) for q in cols]
    for j in range(degree,-1,-1):
        c[j]=(c[j]-dot(upper[j][j+1:],c[j+1:]))/upper[j][j]
    pred=lambda z:sum(a*((z-mid)/scale)**i for i,a in enumerate(c))
    return pred(0),sum(i*c[i]*(-mid/scale)**(i-1)/scale for i in range(1,len(c))),max(abs(pred(x)-y) for x,y in zip(xs,ys))
def sign(x):return 1 if x>0 else -1 if x<0 else 0
def theory(law,d):
    k,q,u,t=law;u=u if d>=3 else 0;t=t if d>=4 else 0
    derivative=lambda x:k+2*q*x+3*u*x*x+4*t*x**3
    zero=lambda x:k+q*x+u*x*x+t*x**3
    if not all(fn(.013)>0>fn(.073) for fn in [derivative,zero]):return None
    return tuple(sum(bisect(fn,.013,.073,1e-13))/2 for fn in [derivative,zero])
def attribution(p,c,pm,cm):
    # (p/c) - (pm/cm) = (p-pm)/c - (pm/cm)(c-cm)/c.
    a=(p-pm)/c;b=-(pm/cm)*(c-cm)/c
    damage=abs(a)+abs(b);gap=p/c-pm/cm
    need(abs(a+b-gap)<1e-14,'decomposition')
    return dict(pred_peak=pm,pred_cross=cm,pred_rho=pm/cm,peak_error=p-pm,cross_error=c-cm,rho_error=gap,
        peak_term=a,cross_term=b,cancel=1-abs(a+b)/damage if damage>1e-15 else None)
def stencil(fn,x,h):
    a,b,c,d,e=[fn(x+i*h) for i in (-2,-1,0,1,2)]
    return (a-8*b+8*d-e)/(12*h),(-a+16*b-30*c+16*d-e)/(12*h*h)

def study(tag,field,law,prev,out):
    base=evaluator(field)
    pts={}
    def point(w,n,sg=1):
        r=base(w,n,sg);pts[w,n,sg]=r;return r
    K,Q,U,V=law;fitrows=[];events=[];by={};counts=[]
    for n in ORDERS:
        rows=[]
        for w in WIDTHS:
            p,m=point(w,n),point(w,n,-1)
            F=p['ratio'];B=m['ratio'];odd=(F-B)/2;even=(F+B-1)/2
            q=dict(**tag,width=w,order=n,entry=p['entry'],exit=p['exit'],delta=p['delta'],drift=p['drift'],
                forward=F,backward=B,odd=odd,even=even,odd_scaled=odd/w,even_scaled=even/w**2,
                odd_res=odd-K*w-U*w**3,even_res=even-Q*w*w-V*w**4,
                f_error=p['error'],b_error=m['error'],level_gap=p['level_gap'],bad_sign=p['bad_sign'])
            rows.append(q);out['paired'].append(q);by[n,w]=q
        for lo,hi in BANDS:
            band=[r for r in rows if lo<=r['width']<=hi]
            for deg in (1,2):
                k,u,eo=regress([r['width']**2 for r in band],[r['odd_scaled'] for r in band],deg)
                q,t,ee=regress([r['width']**2 for r in band],[r['even_scaled'] for r in band],deg)
                fit=dict(**tag,order=n,lower=lo,upper=hi,degree=deg,count=len(band),K=k,Q=q,U=u,V=t,odd_max=eo,even_max=ee)
                fitrows.append(fit);out['fits'].append(fit)
        crossings=[(a['width'],b['width']) for a,b in zip(rows,rows[1:]) if point(a['width'],n)['balance']*point(b['width'],n)['balance']<0]
        crossings.extend((w,w) for w in WIDTHS if point(w,n)['balance']==0)
        peaks=[p['width'] for a,p,b in zip(rows,rows[1:],rows[2:]) if a['forward']<=p['forward']>b['forward']]
        counts.append((len(peaks),len(crossings)))
        if counts[-1]!=(1,1):continue
        lo,hi=bisect(lambda w:point(w,n)['balance'],*crossings[0],8e-9)
        c=(lo+hi)/2
        y=lambda w:point(w,n)['ratio']-.5
        for step in STEPS:
            slope,curv=stencil(y,c/2,step)
            p,curvature=parent.vertex(y,peaks[0],step)
            r=dict(**tag,order=n,step=step,peak=p,cross=c,lower=lo,upper=hi,rho=p/c,shift=p/c-.5,
                displacement=p-c/2,half_slope=slope,half_curvature=curv,curvature=curvature,
                peak_R=.5+y(p),cross_gap=y(c),rho_newton=.5-slope/(c*curv) if curv else None,
                cross_slope=stencil(y,c,.001)[0],cubic_shift=cubic_shift(K,Q,U))
            events.append(r);out['events'].append(r)
            for d in (2,3,4):
                z=theory(law,d)
                if z:
                    out['compensation'].append(dict(**tag,order=n,step=step,degree=d,**attribution(p,c,*z)))
    pat=[]
    for name,ref in zip('KQUV',law):
        values=[r[name] for r in fitrows]
        mn,mx=min(values),max(values)
        code='mixed' if mn<=0<=mx else 'agree' if sign(mn)==sign(ref) else 'opposite'
        pat.append(code)
        out['signs'].append(dict(**tag,term=name,prior=ref,minimum=mn,maximum=mx,status=code))
    gap=max(abs(by[16,w][t]-by[32,w][t]) for w in WIDTHS for t in ('forward','backward'))
    err=max(q['error'] for q in pts.values());edge=max(q['edge_norm'] for q in pts.values());bad=sum(q['bad_sign'] for q in pts.values())
    flagged=gap>1e-7 or err>1e-6 or edge>1e-5 or bad>0 or counts[0]!=counts[1] or counts[1] not in [(0,0),(1,1)]
    extra={k:None for k in 'peak cross rho rho_min rho_max slope_min slope_max peak_span cross_span rho_diff'.split()}
    if len(events)==6:
        center=events[4];p=center['peak'];c=center['cross']
        span=lambda k:max(q[k] for q in events)-min(q[k] for q in events)
        extra.update(peak=p,cross=c,rho=p/c,rho_min=min(q['peak']/q['upper'] for q in events),
            rho_max=max(q['peak']/q['lower'] for q in events),slope_min=min(q['half_slope'] for q in events),
            slope_max=max(q['half_slope'] for q in events),peak_span=span('peak'),cross_span=span('cross'),
            rho_diff=p/c-float(prev['rho']) if prev and prev['rho'] else None)
        flagged=flagged or span('peak')>5e-5 or span('cross')>5e-6 or any(q['curvature']>=0 or q['cross_slope']>=0 or q['peak']>=q['cross'] for q in events)
    summary=dict(**tag,K=K,Q=Q,U=U,V=V,peaks=counts[1][0],crossings=counts[1][1],**extra,
        agreement=pat.count('agree'),order_gap=gap,max_error=err,max_edge=edge,bad_signs=bad,evaluations=len(pts),
        prior_review=int(prev['review']) if prev else None,review=int(flagged))
    out['summary'].append(summary)
    if isinstance(field,Control):
        need(not flagged and all(p=='agree' for p,r in zip(pat,law) if r),'control signs or flags')
        if K>0:need(len(events)==6 and (p/c-.5)*U<0,'control shift')
        else:need(not events,'control topology')
    return summary

CONTROLS=['central','mirror','flipped','symmetric','positive_even']
def run(job):
    L,A,x,y,m=job;out=defaultdict(list)
    if L is None:
        z=Control(m);study(dict(x=x,y=y,model=m,n=0),z,z.law,None,out)
    else:
        anchors,crit,_=parent.read_inputs(x,y,m)
        law=references();prev={key(q):q for q in v.read(H,'summary')}
        for n in v.D['grids']:
            tag=dict(x=x,y=y,model=m,n=n);k=(x,y,m,n)
            need(len(anchors[n])==2433,'grid coverage')
            field=Geometry(L,A,tag,anchors[n],crit[n])
            print('V132 PAIRED SCAN',x,m,n,flush=True)
            a=study(tag,field,law[k],prev[k],out)
            out['guards'].append(dict(**tag,**field.guards()))
            print('V132 DONE',x,m,n,'signs',a['agreement'],'/4','rho',a['rho'],'review',a['review'],flush=True)
    return out
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--out-dir',type=Path,required=True)
    parser.add_argument('--self-test',action='store_true')
    args=parser.parse_args();demo=args.self_test
    if demo:jobs=[(None,None,1,2,m) for m in CONTROLS]
    else:
        L,M=load()
        jobs=[(L,A,x,y,m) for x,y in v.D['bridges'] for m,A in M.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for data in pool.map(run,jobs):
            for name,rows in data.items():out[name].extend(rows)
    total=len(CONTROLS) if demo else 27
    need(len(out['summary'])==total and len(out['paired'])==total*len(ORDERS)*len(WIDTHS),'coverage')
    if demo:
        a,b=[[r for r in out['paired'] if r['model']==m] for m in ('central','mirror')]
        need(all(abs(i['forward']-j['backward'])<1e-11 and abs(i['even']-j['even'])<1e-11 for i,j in zip(a,b)),'mirror test')
    from report132 import save
    save(out,args.out_dir,demo)
    print('V132 COMPLETE',args.out_dir)
if __name__=='__main__':main()
