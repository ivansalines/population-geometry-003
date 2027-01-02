#!/usr/bin/env python3
"""Population Geometry v131. Launch with scripts/run_verified.sh."""
import math,sys,json,argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import inspect_population_geometry_v130 as old
from inspect_population_geometry_v130 import v,h,need,R,solve,pair_row,rule,rotation,Dec,localcontext
HIST=R/'inputs/history'
WIDTHS=tuple(i/1000 for i in range(12,65,2))
ORDERS=(12,24)
STEPS=(.003,.002,.001)
KEY=('x','y','model','n')
def key(q):return (int(q['x']),int(q['y']),q['model'],int(q['n']))
def parents():
    hashes={l.split(maxsplit=1)[1]:l.split()[0] for l in (HIST/'SHA256SUMS').read_text().splitlines()}
    for name in ['second_order.csv','review_v130.py','population_geometry_v130/recovery.csv','population_geometry_v130/output_sha256.txt','population_geometry_v130/run_report.json']:
        need(v.sha(HIST/Path(name).name)==hashes['./'+name],name)
    need(not json.loads((HIST/'run_report.json').read_text())['synthetic'],'synthetic v130')
    return old.parent()
def bisect(fn,a,b,tol):
    l,r=fn(a),fn(b)
    need(l*r<=0 and math.isfinite(l+r),'missing bracket')
    if not l:return a,a
    if not r:return b,b
    for _ in range(55):
        if b-a<=tol:break
        x=(a+b)/2;y=fn(x)
        if not y:return x,x
        if l*y>0:a=x;l=y
        else:b=x
    return a,b

class Geometry:
    def __init__(self,L,A,tag,anchors,c):
        self.fc=float(c['critical_f']);self.lc=float(c['critical'])
        self.diag=[]
        functions=[lru_cache(12000)(h.law(L,A,tag['x'],tag['y'],k,[1.,0.])) for k in ('CF','EF')]
        arcs=[h.Arc(fn,tag['n']) for fn in functions]
        @lru_cache(16000)
        def pair(s):return tuple(q.at(s) for q in arcs)
        @lru_cache(20000)
        def get(f):
            a=round(512*f)/512;sp,sm,up,um=anchors[a]
            states,d=solve(pair,f,[sp+(f-a)*up,sm+(f-a)*um])
            self.diag.extend(d)
            return pair_row({},f,*states)
        self.get=get
    def level(self,f):
        q=self.get(f)
        with localcontext() as ctx:
            ctx.prec=50
            a,b,k,j=[Dec.from_float(q[z]) for z in ('vp','vm','kp','km')]
            need(a*b>0 and a*j-b*k>0,'wrong sector')
            return float(k/a-j/b)
    def rate(self,f,lam):return rotation(self.get(f),lam)
    def guards(self):
        d=self.diag
        return dict(solves=len(d)//2,max_prediction=max(x[0] for x in d),max_stationarity=max(x[1] for x in d),
            min_speed=min(x[2] for x in d),min_curvature=min(x[3] for x in d),max_law=max(x[4] for x in d))

class Control:
    fc=0.;lc=0.
    def __init__(self,m):
        self.K=-.01 if m=='decreasing' else .012
        self.Q=-.24
        self.U={'quadratic':0.,'cubic_plus':.4,'cubic_minus':-.4,'decreasing':0.}[m]
    def level(self,f):return -f*f
    def exact(self,w):return .5+w*(self.K+w*(self.Q+w*self.U))
    def rate(self,f,lam):
        # Linear multiplier calibrated by the exact antiderivative.
        w=2*math.sqrt(-lam);t=self.exact(w)+.5
        alpha=-(t**3/3-t/4-1/12)/(t**4/4-t*t/8+1/64)
        return (f*f+lam)*(1+alpha*f/w)

def evaluator(field):
    @lru_cache(None)
    def window(w):
        need(.005<=w<=.075,'width bound')
        fc=field.fc
        fn=lambda l:field.level(l)-field.level(l+w)
        a,b=bisect(fn,fc-w,fc,8e-13)
        l=min((a,b,(a+b)/2),key=lambda t:abs(fn(t)))
        r=l+w;lam=(field.level(l)+field.level(r))/2
        need(l<fc<r and lam<field.lc,'straddling')
        def u(z):return field.rate(r+z*w,lam)/w**2
        edge=max(abs(u(-1)),abs(u(0)))
        bad=sum(u(z)>=0 for z in (-.95,-.75,-.5,-.25,-.05))+sum(u(z)<=0 for z in (.05,.25,.5,.75,1.))
        return dict(entry=l,exit=r,drift=lam,delta=field.lc-lam,level_gap=abs(fn(l)),edge=edge,sign_errors=bad),u
    @lru_cache(None)
    def evaluate(w,n):
        info,u=window(w)
        def area(l,r):return (r-l)*math.fsum(b*u(l+(r-l)*x) for x,b in rule(n))
        C=-area(-1.,0.)
        need(C>0 and area(-1.,1.)>0,'return bracket')
        z=.45;best=(math.inf,None)
        for _ in range(8):
            err=area(-1.,z);best=min(best,(abs(err)/C,z))
            if abs(err)/C<1e-10:break
            speed=u(z);need(speed>0,'return derivative')
            z-=err/speed;need(0<z<1,'return outside interval')
        residual,z=best
        return dict(**info,width=w,order=n,ratio=z,offset=z-.5,cubic=C,residual=residual,
            return_f=info['exit']+w*z,half_balance=area(-1.,.5)/C)
    def check(w,n):
        p=evaluate(w,n);info,u=window(w)
        C,H,res,it=old.balance(u,36)
        return dict(split_ratio=H,split_gap=abs(p['ratio']-H),split_residual=res)
    return evaluate,check

def vertex(fn,x,h):
    # Local quartic through five free ordinates. Search its derivative only inside the stencil.
    a,b,c,d,e=[fn(x+i*h) for i in (-2,-1,0,1,2)]
    p=(a-8*b+8*d-e)/12;q=(-a+16*b-30*c+16*d-e)/24
    s=(-a+2*b-2*d+e)/12;t=(a-4*b+6*c-4*d+e)/24
    slope=lambda z:p+z*(2*q+z*(3*s+4*t*z))
    lo,hi=bisect(slope,-1.5,1.5,1e-11)
    u=(lo+hi)/2
    return x+h*u,(2*q+6*s*u+12*t*u*u)/h**2

def study(tag,field,K,Q,out):
    ev,check=evaluator(field)
    scans=[];peaks=[];roots=[];allpoints={}
    for n in ORDERS:
        def point(w):
            p=ev(w,n);allpoints[n,w]=p
            return p
        def value(w):return point(w)['offset']
        rows=[point(w) for w in WIDTHS]
        for p in rows:
            w=p['width']
            out['scan'].append(dict(**tag,**p,linear=K*w,quadratic=K*w+Q*w*w,Q_eff=(p['offset']-K*w)/w**2))
        ms=[p for a,p,b in zip(rows,rows[1:],rows[2:]) if a['ratio']<=p['ratio']>b['ratio']]
        bs=[(a,b) for a,b in zip(rows,rows[1:]) if a['half_balance']*b['half_balance']<0]
        bs.extend((p,p) for p in rows if p['half_balance']==0)
        scans.append((len(ms),len(bs)))
        for j,m in enumerate(ms):
            for h0 in STEPS:
                peak,curvature=vertex(value,m['width'],h0)
                p=point(peak)
                q=dict(**tag,**p,**check(peak,n),event=j,step=h0,seed=m['width'],curvature=curvature,
                    left_drop=p['ratio']-point(peak-h0)['ratio'],right_drop=p['ratio']-point(peak+h0)['ratio'])
                out['peaks'].append(q);peaks.append(q)
        for j,(a,b) in enumerate(bs):
            # Direct sign of area evaluated at half, independent of the peak fit.
            def test(w):return point(w)['half_balance']
            if a==b:lo=hi=a['width']
            else:lo,hi=bisect(test,a['width'],b['width'],1e-8)
            root=(lo+hi)/2;p=point(root)
            slope=(value(root+.00025)-value(root-.00025))/.0005
            q=dict(**tag,**p,**check(root,n),event=j,lower=lo,upper=hi,bal_lower=test(lo),bal_upper=test(hi),slope=slope)
            out['crossings'].append(q);roots.append(q)
    npk,ncr=scans[-1];paired=scans==[(1,1)]*2
    r={k:None for k in 'peak_w peak_delta peak_R curvature cross_w cross_delta slope rho deviation rho_min rho_max peak_span cross_span peak_pred cross_pred peak_gap cross_gap'.split()}
    if K>0 and Q<0:r.update(peak_pred=-K/(2*Q),cross_pred=-K/Q)
    if paired:
        pk=peaks[-2];cr=roots[-1]
        pw=pk['width'];cw=cr['width'];ratio=pw/cw
        bins=[a['width']/b[t] for a in peaks for b in roots for t in ('lower','upper')]
        r.update(peak_w=pw,peak_delta=pk['delta'],peak_R=pk['ratio'],curvature=pk['curvature'],
            cross_w=cw,cross_delta=cr['delta'],slope=cr['slope'],rho=ratio,deviation=ratio-.5,
            rho_min=min(bins),rho_max=max(bins),peak_span=max(z['width'] for z in peaks)-min(z['width'] for z in peaks),
            cross_span=max(z['width'] for z in roots)-min(z['width'] for z in roots))
        if r['peak_pred'] is not None:r.update(peak_gap=pw-r['peak_pred'],cross_gap=cw-r['cross_pred'])
    pts=list(allpoints.values())
    error=max(p['residual'] for p in pts);edge=max(p['edge']/p['cubic'] for p in pts)
    errors=sum(p['sign_errors'] for p in pts)
    split=max((p['split_gap'] for p in peaks+roots),default=None)
    splitres=max((p['split_residual'] for p in peaks+roots),default=None)
    gridgap=max(abs(ev(w,12)['ratio']-ev(w,24)['ratio']) for w in WIDTHS)
    bad=(scans[0]!=scans[1] or max(npk,ncr)>1 or error>1e-6 or errors>0 or edge>1e-5 or
        gridgap>1e-7 or (split or 0)>1e-7 or (splitres or 0)>1e-6 or
        any(z['curvature']>=0 or min(z['left_drop'],z['right_drop'])<=0 for z in peaks)
        or (paired and (r['peak_span']>5e-5 or r['cross_span']>5e-6 or r['slope']>=0 or pw>=cw)))
    out['summary'].append(dict(**tag,K=K,Q=Q,peaks=npk,crossings=ncr,paired=int(paired),**r,
        evaluations=len(pts),max_residual=error,max_edge=edge,sign_errors=errors,order_gap=gridgap,max_split=split,
        max_split_residual=splitres,review=int(bad)))
    if isinstance(field,Control):
        need(not bad and paired==(K>0),'control topology')
        need(max(abs(z['ratio']-field.exact(z['width'])) for z in pts)<2e-10,'analytic ratio')
        if paired:
            U=field.U
            z=lambda u:2*K/(-Q+math.sqrt(Q*Q-4*u*K))
            need(abs(cw-z(U))<2e-8 and abs(pw-z(.75*U)/2)<1e-8,'analytic event')
    return out['summary'][-1]

def read_inputs(x,y,m):
    def cases(dir,name):
        return [r for r in v.read(dir,name) if key(r)[:3]==(x,y,m)]
    anchors=defaultdict(dict)
    for r in cases(R/'inputs','path'):
        anchors[int(r['n'])][float(r['frame'])]=tuple(float(r[j]) for j in ('sp','sm','up','um'))
    crit={int(z['n']):z for z in cases(R/'inputs','critical')}
    theory={int(z['n']):z for z in cases(HIST,'second_order')}
    return anchors,crit,theory

def run(job):
    L,A,x,y,m=job;out=defaultdict(list)
    if L is None:
        z=Control(m);study(dict(x=x,y=y,model=m,n=0),z,z.K,z.Q,out)
    else:
        anchors,crit,theory=read_inputs(x,y,m)
        for n in v.D['grids']:
            tag=dict(x=x,y=y,model=m,n=n)
            need(len(anchors[n])==2433,'path coverage')
            field=Geometry(L,A,tag,anchors[n],crit[n])
            print('V131 SCAN',x,m,n,flush=True)
            z=study(tag,field,float(theory[n]['K']),float(theory[n]['Q']),out)
            out['guards'].append(dict(**tag,**field.guards()))
            print('V131 DONE',x,m,n,'events',z['peaks'],z['crossings'],'rho',z['rho'],'review',z['review'],flush=True)
    s=out['summary']
    if all(z['paired'] for z in s):
        lo=min(z['rho_min'] for z in s);hi=max(z['rho_max'] for z in s)
        if any(z['review'] for z in s):status='review'
        elif lo<=.5<=hi:status='overlap'
        elif lo>.5:status='above'
        else:status='below'
    else:
        lo=hi=None
        status='no_pair' if all(not z['peaks'] and not z['crossings'] and not z['review'] for z in s) else 'review'
    out['sensitivity'].append(dict(x=x,y=y,model=m,grids=len(s),rho_low=lo,rho_high=hi,status=status))
    return out

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true')
    parser.add_argument('--out-dir',type=Path,required=True)
    args=parser.parse_args();demo=args.self_test
    if demo:
        jobs=[(None,None,1,2,m) for m in ['quadratic','cubic_plus','cubic_minus','decreasing']]
    else:
        L,models=parents()
        jobs=[(L,A,x,y,m) for x,y in v.D['bridges'] for m,A in models.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for data in pool.map(run,jobs):
            for name,rows in data.items():out[name].extend(rows)
    count=4 if demo else 27
    need(len(out['summary'])==count and len(out['scan'])==count*len(WIDTHS)*len(ORDERS),'coverage')
    from report131 import save
    save(out,args.out_dir,demo)
    print('V131 COMPLETE',args.out_dir)
if __name__=='__main__':main()
