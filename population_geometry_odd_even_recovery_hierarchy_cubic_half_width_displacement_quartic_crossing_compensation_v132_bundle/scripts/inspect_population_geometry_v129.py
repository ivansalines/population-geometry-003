#!/usr/bin/env python3
"""Observer drift envelope and recovery. Use scripts/run_verified.sh."""
import argparse, csv, json, math
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from inspect_population_geometry_v128 import LOW,HIGH,h,v,R,prev,solve,regularity,checkpoint,pair_row,need,orient,D
PIVOT=1.625
DELTAS=[10**(-j/2) for j in range(2,15)]
def parent():
    for name in ['path.csv','summary.csv','run_report.json']:
        digest=next(q.split()[0] for q in (R/'inputs/output_sha256.txt').read_text().splitlines() if q.endswith('./'+name))
        need(v.sha(R/'inputs'/name)==digest,name)
    need(json.loads((R/'inputs/run_report.json').read_text())['synthetic'] is False,'parent provenance')
    return v.load()
def fixture(f):
    return dict(frame=f,vp=.001*(f-1),vm=-.001*(f+.4),kp=.001,km=-.001,G1=-.01)
def enrich(q):
    a,b=q['vp'],q['vm'];det=a*q['km']-b*q['kp']
    need(det>0 and math.hypot(a,b)>1e-12,'baseline orientation')
    return dict(frame=q['frame'],vp=a,vm=b,det=det,G1=q['G1'],E=-a*b/det)
def rate(q,lam):
    r=math.exp(lam*(q['frame']-PIVOT))
    return D*r*q['det']*(1-lam*q['E'])/(q['vp']**2+(r*q['vm'])**2)
def angle(q,lam):
    return D*math.atan2(-math.exp(lam*(q['frame']-PIVOT))*q['vm'],-q['vp'])
def difference(x,y):return (x-y+180)%360-180
def root(fn,a,b):
    l,r=fn(a),fn(b);need(l*r<=0,'root bracket')
    if not l:return a
    if not r:return b
    for _ in range(44):
        m=(a+b)/2;y=fn(m)
        if not y:return m
        if l*y>0:a=m;l=y
        else:b=m
    return (a+b)/2
def golden(fn,a,b):
    w=(math.sqrt(5)-1)/2
    for _ in range(40):
        l=b-w*(b-a);r=a+w*(b-a)
        if fn(l)<fn(r):b=r
        else:a=l
    return (a+b)/2
def fit(x,y):
    a=[math.log(t) for t in x];b=[math.log(t) for t in y]
    u=sum(a)/len(a);w=sum(b)/len(b)
    return sum((p-u)*(q-w) for p,q in zip(a,b))/sum((p-u)**2 for p in a)
def analyze(tag,seq,fetch,out,prior):
    E=lambda f:fetch(f)['E']
    step=seq[1]['frame']-seq[0]['frame']
    i=min(range(len(seq)),key=lambda j:seq[j]['E'])
    need(2<i<len(seq)-3 and seq[i]['E']<0<seq[0]['E']<seq[-1]['E'],'unexpected envelope topology')
    need(all((b['E']-a['E'])*(j-i+.5)>0 for j,(a,b) in enumerate(zip(seq,seq[1:]))),'multiple or unresolved folds')
    seed=seq[i]['frame']
    def jet(f,d):return prev.fd([E(f+j*d) for j in range(-2,3)],d)
    f=seed
    for s in (4,2,1,.5):
        d=s*step
        for _ in range(2):
            u,k=jet(f,d);need(k>0,'nonquadratic fold')
            f-=u/k
            need(abs(f-seed)<step,'fold correction outside bracket')
        u,k=jet(f,d)
        out['jets'].append(dict(**tag,step=d,critical_f=f,critical=1/E(f),slope=u,curvature=k))
    # Intermediate stencil avoids the noisiest second difference.
    mid=out['jets'][-3];fc=mid['critical_f'];k=mid['curvature'];mu=-1/E(fc)
    fg=golden(E,seed-step,seed+step)
    right=1/E(HIGH);left=1/E(LOW)
    grad=(25*E(HIGH)-48*E(HIGH-step)+36*E(HIGH-2*step)-16*E(HIGH-3*step)+3*E(HIGH-4*step))/(12*step)
    need(grad>0,'endpoint tangency')
    C=2*math.sqrt(2/(mu**2*k))
    q=fetch(fc);r=math.exp(-mu*(fc-PIVOT))
    M=D*r*q['det']/(mu*(q['vp']**2+(r*q['vm'])**2))
    edgeC=1/(right*right*grad)
    out['critical'].append(dict(**tag,critical_f=fc,critical=-mu,sampled=1/seq[i]['E'],right=right,left=left,
        curvature=k,width_C=C,loss_C=2*C*M/3,edge_C=edgeC,golden_f=fg,golden_gap=abs(fg-fc),
        golden_level=abs(1/E(fg)+mu),grid_f=None,grid_level=None))
    def margin(x,lam):return 1-lam*E(x)
    def crossing(lam,a,b):return root(lambda f:margin(f,lam),a,b)
    def window(lam):
        return crossing(lam,LOW,fc),crossing(lam,fc,HIGH)
    def recovery(lam,l,r):
        # Both endpoints lie within the same-sign sector. Track angular deficit by quadrature.
        def area(n):
            return -(r-l)/(3*n)*math.fsum((1 if j in (0,n) else 4 if j%2 else 2)*rate(fetch(l+(r-l)*j/n),lam) for j in range(n+1))
        A=area(32);err=abs(A-area(16))
        need(A>0,'unresolved negative area')
        theta=angle(fetch(l),lam)
        gap=lambda f:difference(angle(fetch(f),lam),theta)
        endpoint=abs(gap(r)+A)
        stop=min(HIGH,r+2*(r-l))
        while stop<HIGH and gap(stop)<0:stop=min(HIGH,stop+2*(r-l))
        rec=root(gap,r,stop) if gap(r)<0<=gap(stop) else None
        return dict(loss=A,area_diff=err,angle_diff=endpoint,recover=rec,lag_ratio=(rec-r)/(r-l) if rec is not None else None)
    folds=[]
    for delta in DELTAS:
        lam=-mu-delta;l,r=window(lam);w=r-l
        z=recovery(lam,l,r)
        e=crossing(right+delta,fc,HIGH)
        need(margin(fc,-mu+delta)>0,'subcritical check')
        row=dict(**tag,delta=delta,drift=lam,entry=l,exit=r,width=w,midshift=(l+r)/2-fc,
                 scaled_width=w/math.sqrt(delta),scaled_loss=z['loss']/delta**1.5,
                 edge_width=HIGH-e,scaled_edge=(HIGH-e)/delta,
                 max_residual=max(abs(margin(l,lam)),abs(margin(r,lam))),**z)
        folds.append(row);out['birth'].append(row)
    for lower,upper in [(1e-4,1e-1),(1e-6,1e-3),(1e-7,1e-4)]:
        sel=[q for q in folds if lower<=q['delta']<=upper]
        def power(name):return fit([p['delta'] for p in sel],[p[name] for p in sel])
        out['fits'].append(dict(**tag,lower=lower,upper=upper,count=len(sel),width_power=power('width'),
                                loss_power=power('loss'),edge_power=power('edge_width')))
    for lam in (-2,2):
        count=sum(1-lam*p['E']<0 for p in seq)
        if prior:need(count==prior[lam],'parent count')
        spans=[]
        if lam<-mu:spans=[('interior',*window(lam))]
        if lam>left:spans.append(('left',LOW,crossing(lam,LOW,fc)))
        if lam>right:spans.append(('right',crossing(lam,fc,HIGH),HIGH))
        for kind,l,r in spans or [('none',None,None)]:
            extra=recovery(lam,l,r) if kind=='interior' else {}
            out['stress'].append(dict(**tag,drift=lam,kind=kind,entry=l,exit=r,negative=count,**extra))
    out['profile'].extend(dict(**tag,**p) for p in seq)

def scan(tag,L,A,old,prior,out,demo):
    n=tag['n'];S=64 if demo else 512;diag=[];errors=[]
    if not demo:
        funcs=[lru_cache(maxsize=24000)(h.law(L,A,tag['x'],tag['y'],k,[1.,0.])) for k in ('CF','EF')]
        arcs=[h.Arc(fn,n) for fn in funcs]
        @lru_cache(maxsize=36000)
        def pair(s):return tuple(q.at(s) for q in arcs)
        samples=[pair(i/n) for i in range(n+1)]
        floor=min(regularity(q)[0] for q in samples)
        need(floor>1e-9,'singular blended tangent')
    @lru_cache(maxsize=None)
    def fetch(f):
        need(LOW<=f<=HIGH,'frame range')
        if demo:return enrich(fixture(f))
        ref=old[round(f*S)/S]
        pred=[ref[k]+(f-ref['frame'])*ref[u] for k,u in [('sp','up'),('sm','um')]]
        states,checks=solve(pair,f,pred);diag.extend(checks)
        q=pair_row(tag,f,*states)
        if f in old:
            err=max(abs(q[k]-ref[k]) for k in ('vp','vm','kp','km','sp','sm','G1'))
            need(err<1e-8,'v128 replay');errors.append(err)
        return enrich(q)
    seq=[fetch(i/S) for i in range(int(LOW*S),int(HIGH*S)+1)]
    analyze(tag,seq,fetch,out,prior)
    if not demo:
        need(len(errors)==2433,'parent coverage')
        out['guards'].append(dict(**tag,rows=len(errors),max_replay=max(errors),blend_min=floor,
            max_prediction=max(q[0] for q in diag),max_stationarity=max(q[1] for q in diag),
            min_speed=min(q[2] for q in diag),min_curvature=min(q[3] for q in diag),max_law=max(q[4] for q in diag)))
def run(job):
    L,A,x,y,m,demo=job
    out=defaultdict(list);old=defaultdict(dict);prior={}
    if not demo:
        def rows(table):
            return (r for r in v.read(R/'inputs',table) if int(r['x'])==x and int(r['y'])==y and r['model']==m)
        for q in rows('path'):
            old[int(q['n'])][float(q['frame'])]={k:float(q[k]) for k in 'frame vp vm kp km sp sm up um G1'.split()}
        for q in rows('summary'):prior[int(q['n'])]={-2:int(q['moving_minus']),2:int(q['moving_plus'])}
    for n in ([32,64,128] if demo else v.D['grids']):
        if not demo:need(len(old[n])==2433 and n in prior,'v128 count')
        scan(dict(x=x,y=y,model=m,n=n),L,A,old[n],prior.get(n),out,demo)
        print('V129',x,m,'panels',n,flush=True)
    for p,q in zip(out['critical'],out['critical'][1:]):
        q['grid_f']=abs(p['critical_f']-q['critical_f']);q['grid_level']=abs(p['critical']-q['critical'])
    return out
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true')
    parser.add_argument('--out-dir',type=Path,required=True)
    args=parser.parse_args();demo=args.self_test
    prev.controls()
    if demo:jobs=[(None,None,1,2,'analytic',True)]
    else:
        L,M=parent()
        jobs=[(L,A,x,y,m,False) for x,y in v.D['bridges'] for m,A in M.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for data in pool.map(run,jobs):
            for k,rows in data.items():out[k].extend(rows)
    if demo:
        for q in out['critical']:
            need(abs(q['critical_f']-.3)<1e-10 and abs(q['critical']+4/1.4)<1e-10,'analytic fold')
        for q in out['birth']:
            exact=2*math.sqrt(.49-1.4/abs(q['drift']))
            need(abs(q['width']-exact)<1e-9,'width check')
        for q in out['fits']:
            if q['lower']==1e-7:need(max(abs(q[k]-p) for k,p in [('width_power',.5),('loss_power',1.5),('edge_power',1)])<.002,'powers')
    from report129 import save
    save(out,args.out_dir,demo)
    print('V129 COMPLETE',args.out_dir)
if __name__=='__main__':main()
