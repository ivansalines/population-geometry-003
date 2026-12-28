#!/usr/bin/env python3
"""Off-grid recovery by balanced angular areas. Use scripts/run_verified.sh."""
import argparse, json, math, sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from decimal import Decimal as Dec,localcontext
from inspect_population_geometry_v129 import (h,v,R,prev,need,solve,pair_row,DELTAS,PIVOT,LOW,HIGH,D,fit)

ORDERS=(12,24,36)
BANDS=((1e-4,.1),(1e-5,.001),(1e-6,.0001),(1e-7,.0001))
def parent():
    for manifest,names in [('output_sha256.txt',['birth.csv','critical.csv','stress.csv','run_report.json']),
                           ('v128_sha256.txt',['path.csv']),('v129_review.sha256',['recovery_check.csv'])]:
        items={s.split()[1].removeprefix('./'):s.split()[0] for s in (R/'inputs'/manifest).read_text().splitlines()}
        for name in names:need(v.sha(R/'inputs'/name)==items[name],name)
    need(json.loads((R/'inputs/run_report.json').read_text())['synthetic'] is False,'synthetic parent')
    return v.load()

@lru_cache(None)
def rule(n):
    # Gauss-Legendre on (0,1).
    def leg(z):
        a,b=1.,z
        for j in range(2,n+1):a,b=b,((2*j-1)*z*b-(j-1)*a)/j
        return b,n*(a-z*b)/(1-z*z)
    nodes=[]
    for j in range(1,n+1):
        z=math.cos(math.pi*(j-.25)/(n+.5))
        for _ in range(20):
            p,g=leg(z);z-=p/g
            if abs(p/g)<2e-16:break
        p,g=leg(z)
        nodes.append(((1+z)/2,1/((1-z*z)*g*g)))
    for k in (0,1,2,2*n-1):
        need(abs(math.fsum(w*x**k for x,w in nodes)-1/(k+1))<2e-14,'quadrature moment')
    return tuple(nodes)

def rotation(q,lam):
    a,b=q['vp'],q['vm'];r=math.exp(lam*(q['frame']-PIVOT))
    # Preserve the small numerator of the transformed derivative. Inputs are binary64.
    with localcontext() as ctx:
        ctx.prec=50
        u,w=Dec.from_float(a),Dec.from_float(b)
        det=u*Dec.from_float(q['km'])-w*Dec.from_float(q['kp'])
        need(det>0 and math.hypot(a,b)>1e-12,'baseline orientation')
        num=det+Dec.from_float(lam)*u*w
    return D*r*float(num)/(a*a+(r*b)**2)

def balance(fun,n):
    # z=0 at exit, z=-1 at entry. Integrate F/w² over z to estimate physical loss/w³.
    def area(a,b):
        return (b-a)*math.fsum(w*fun(a+(b-a)*x) for x,w in rule(n))
    A=-area(-1.,0.)
    need(A>0 and math.isfinite(A),'lost reversal area')
    lo,hi=0.,1.5
    need(area(0.,hi)>A,'return beyond tested interval')
    z=.8
    best=None
    for it in range(1,13):
        residual=area(0.,z)/A-1.
        vel=fun(z)
        need(vel>0,'nonpositive return velocity')
        if best is None or abs(residual)<best[0]:best=(abs(residual),z)
        if abs(residual)<5e-12:break
        if residual>0:hi=z
        else:lo=z
        candidate=z-A*residual/vel
        if not lo<candidate<hi:break
        if abs(candidate-z)<2e-12:break
        z=candidate
    return A,best[1],best[0],it

def local(tag,fn,fc,lam,out):
    results=[]
    for d in (1/32,1/64,1/128,1/256):
        def derivatives(s):
            m,l,c,r,p=[fn(fc+j*s,lam) for j in (-2,-1,0,1,2)]
            return ((-m+16*l-30*c+16*r-p)/(12*s*s),(p-2*r+2*l-m)/(2*s**3))
        k,j=derivatives(d);k2,j2=derivatives(d/2)
        A=(16*k2-k)/30;B=(4*j2-j)/18
        need(A>0,'nonquadratic fold')
        t=dict(**tag,step=d,A=A,B=B,cubic_prediction=A/6,asym_prediction=-3*B/(16*A))
        results.append(t);out['local'].append(t)
    return results[1]

def measure(tag,p,fn,jet,out):
    l,r,lam=p['entry'],p['exit'],p['drift'];w=r-l
    need(LOW<=l<r and r+1.5*w<=HIGH,'window domain')
    @lru_cache(None)
    def scaled(z):return fn(r+z*w,lam)/(w*w)
    vals=[]
    def evaluate(n):
        C,H,res,it=balance(scaled,n)
        vals.append((C,H,res))
        out['quadrature'].append(dict(**tag,delta=p['delta'],order=n,cubic=C,ratio=H,residual=res,iterations=it))
    for n in ORDERS:evaluate(n)
    basegap=abs(vals[2][1]-vals[1][1])
    if max(basegap,vals[-1][2],abs(vals[-1][0]/vals[-2][0]-1))>1e-6:
        evaluate(60);evaluate(96)
    C,H,res=vals[-1];pred=jet['asym_prediction'];theta=C*w**3
    gap=abs(H-vals[-2][1])
    old=p.get('lag_ratio');interp=p.get('integral')
    signs=[scaled(j/32) for j in range(-31,49) if j!=0]
    sign_errors=sum(z>=0 for z in signs[:31])+sum(z<=0 for z in signs[31:])
    ends=max(abs(scaled(-1)),abs(scaled(0)))/C
    rec=r+H*w
    out['recovery'].append(dict(**tag,delta=p['delta'],drift=lam,entry=l,exit=r,width=w,return_f=rec,
        loss=theta,cubic=C,cubic_prediction=jet['cubic_prediction'],cubic_rel=C/jet['cubic_prediction']-1,
        ratio=H,half_error=H-.5,linear=(H-.5)/w,asym_prediction=pred,linear_residual=H-.5-pred*w,
        old_ratio=old,interpolated=interp,old_gap=H-old if old is not None else None,
        interp_gap=H-interp if interp is not None else None,
        loss_rel=theta/p['loss']-1 if p.get('loss') else None,
        gap_12_24=abs(vals[1][1]-vals[0][1]),gap_24_36=basegap,order=96 if len(vals)>3 else 36,last_gap=gap,cubic_gap=abs(C-vals[-2][0])/C,
        residual=res,endpoint=ends,sign_errors=sign_errors,grid_ratio=None,
        review=int(res>1e-6 or gap>1e-6 or ends>1e-3 or abs(C-vals[-2][0])/C>1e-5 or sign_errors>0)))
    # Normalized rate samples for the browser. The numerical fit only uses the direct quadrature.
    for j in range(-32,33):
        z=j/32
        out['shape'].append(dict(**tag,delta=p['delta'],z=z,scaled_rate=scaled(z),unit_rate=scaled(z)/C))

def regress(rows):
    x=[q['width'] for q in rows];y=[q['ratio'] for q in rows]
    m=sum(x)/len(x);v=sum(y)/len(y)
    beta=math.fsum((t-m)*(u-v) for t,u in zip(x,y))/math.fsum((t-m)**2 for t in x)
    return v-beta*m,beta
def study(tag,fn,critical,birth,out):
    jet=local(tag,fn,critical['critical_f'],critical['critical'],out)
    begin=len(out['recovery'])
    for i,p in enumerate(birth,1):
        measure(tag,p,fn,jet,out)
        if tag['n'] and i in (1,5,9,13):
            print('V130 WINDOW',tag['x'],tag['model'],tag['n'],i,'/',len(birth),flush=True)
    batch=out['recovery'][begin:]
    for lo,hi in BANDS:
        a=[q for q in batch if lo<=q['delta']<=hi]
        need(len(a)>=5,'missing band')
        intercept,slope=regress(a)
        out['fits'].append(dict(**tag,lower=lo,upper=hi,count=len(a),review=sum(q['review'] for q in a),
            exponent=fit([q['width'] for q in a],[q['loss'] for q in a]),
            intercept=intercept,slope=slope,asym_prediction=jet['asym_prediction'],
            slope_gap=slope-jet['asym_prediction'],max_cubic_rel=max(abs(q['cubic_rel']) for q in a)))

def fixture(model,out):
    beta={'symmetric':0.,'positive':.4,'negative':-.4}[model]
    tag=dict(x=1,y=2,model=model,n=0)
    # Exact angular rate in degrees per f. At threshold the double zero is f=0.
    fn=lambda f,lam: (f*f+lam)*(1+beta*f)
    birth=[dict(delta=d,drift=-d,entry=-math.sqrt(d),exit=math.sqrt(d)) for d in DELTAS]
    study(tag,fn,dict(critical_f=0.,critical=0.),birth,out)
    for q in out['recovery']:
        w=q['width'];H=q['ratio'];u=1+2*H
        need(abs(q['cubic']-1/6)<1e-12,'exact coefficient')
        need(abs((u**3/3-u-2/3)+beta*w/2*(u**4/4-u*u/2+.25))<1e-9,'return residual')
        if beta==0:need(abs(H-.5)<1e-10,'symmetric control')
        else:need((H-.5)*beta<0,'asymmetry sign')
    need(abs(out['recovery'][-1]['linear']+3*beta/16)<5e-5,'asymmetric coefficient')

def run(job):
    L,A,x,y,m=job;out=defaultdict(list)
    if L is None:fixture(m,out);return out
    def rows(name):
        return [r for r in v.read(R/'inputs',name) if int(r['x'])==x and int(r['y'])==y and r['model']==m]
    crit={int(r['n']):r for r in rows('critical')}
    anchors=defaultdict(dict)
    for r in rows('path'):
        anchors[int(r['n'])][float(r['frame'])]=[float(r[k]) for k in ('sp','sm','up','um')]
    history={(int(r['n']),float(r['delta'])):float(r['integral']) for r in rows('recovery_check')}
    cases=defaultdict(list)
    for r in rows('birth'):
        p={k:float(r[k]) if r[k] else None for k in ('delta','drift','entry','exit','lag_ratio','loss')}
        n=int(r['n']);p['integral']=history[n,p['delta']];cases[n].append(p)
    for n in v.D['grids']:
        tag=dict(x=x,y=y,model=m,n=n);old=anchors[n]
        need(len(old)==2433 and sorted(q['delta'] for q in cases[n])==sorted(DELTAS),'coverage')
        funcs=[lru_cache(maxsize=24000)(h.law(L,A,x,y,k,[1.,0.])) for k in ('CF','EF')]
        arcs=[h.Arc(fn,n) for fn in funcs]
        @lru_cache(maxsize=32000)
        def pair(s):return tuple(q.at(s) for q in arcs)
        diag=[]
        @lru_cache(maxsize=None)
        def fresh(f):
            need(LOW<=f<=HIGH,'domain')
            a=round(512*f)/512
            sp,sm,up,um=old[a]
            states,d=solve(pair,f,[sp+(f-a)*up,sm+(f-a)*um])
            diag.extend(d)
            return pair_row({},f,*states)
        def fn(f,lam):return rotation(fresh(f),lam)
        study(tag,fn,{u:float(crit[n][u]) for u in ('critical_f','critical')},cases[n],out)
        out['guards'].append(dict(**tag,solves=fresh.cache_info().misses,max_prediction=max(q[0] for q in diag),
            max_stationarity=max(q[1] for q in diag),min_speed=min(q[2] for q in diag),
            min_curvature=min(q[3] for q in diag),max_law=max(q[4] for q in diag)))
        print('V130',x,m,'panels',n,'pairs',fresh.cache_info().misses,flush=True)
    by={(r['n'],r['delta']):r for r in out['recovery']}
    for r in out['recovery']:
        z=by.get((r['n']//2,r['delta']))
        if z:r['grid_ratio']=abs(r['ratio']-z['ratio'])
    return out
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true')
    parser.add_argument('--out-dir',type=Path,required=True)
    args=parser.parse_args();demo=args.self_test
    prev.controls()
    if demo:jobs=[(None,None,1,2,m) for m in ['positive','symmetric','negative']]
    else:
        L,M=parent()
        jobs=[(L,A,x,y,m) for x,y in v.D['bridges'] for m,A in M.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for data in pool.map(run,jobs):
            for k,rows in data.items():out[k].extend(rows)
    need(len(out['recovery'])==(39 if demo else 351),'incomplete')
    from report130 import save
    save(out,args.out_dir,demo)
    print('V130 COMPLETE',args.out_dir)
if __name__=='__main__':main()
