#!/usr/bin/env python3
"""Population Geometry v133. Run through scripts/run_verified.sh."""
import math,json,sys,argparse
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import inspect_population_geometry_v132 as pg
from inspect_population_geometry_v132 import R,v,key,Geometry,bisect,rule,need,Control
H=R/'inputs/v132'
WIDTHS=tuple(j/2000 for j in list(range(6,39))+list(range(40,147,2)))
ORDERS=(16,32)
SIDES={1:'forward',-1:'backward'}
def load():
    digests={s.split(maxsplit=1)[1]:s.split()[0] for s in (H/'SHA256SUMS').read_text().splitlines()}
    for name in ['orientation.csv','review_v132.py','population_geometry_v132/paired.csv','population_geometry_v132/summary.csv','population_geometry_v132/run_report.json','population_geometry_v132/output_sha256.txt']:
        need(v.sha(H/Path(name).name)==digests['./'+name],name)
    need(not json.loads((H/'run_report.json').read_text())['synthetic'],'synthetic parent')
    return pg.load()

# A fresh copy of the v132 area evaluator with an extended width domain.
def evaluator(field):
    @lru_cache(None)
    def window(w):
        need(.003<=w<=.073,'domain')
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

def polyfit(xs,ys,degree):
    # Reorthogonalized modified Gram-Schmidt. Input centered at sampled peak.
    dot=lambda a,b:math.fsum(x*y for x,y in zip(a,b))
    cols=[];upper=[[0.]*(degree+1) for _ in range(degree+1)]
    for j in range(degree+1):
        a=[x**j for x in xs]
        for _ in range(2):
            for i,b in enumerate(cols):
                u=dot(a,b);upper[i][j]+=u;a=[s-u*t for s,t in zip(a,b)]
        upper[j][j]=math.sqrt(dot(a,a));need(upper[j][j]>1e-12,'fit rank')
        cols.append([s/upper[j][j] for s in a])
    c=[dot(q,ys) for q in cols]
    for j in range(degree,-1,-1):
        c[j]=(c[j]-dot(upper[j][j+1:],c[j+1:]))/upper[j][j]
    return c

def localfit(rows,side,seed,radius,degree,c):
    band=[q for q in rows if abs(q['width']-seed)<=radius+1e-12]
    if len(band)<=degree:return dict(radius=radius,degree=degree,count=len(band),seed=seed,peak=None,rho=None,midpoint_slope=None,curvature=None,fit_error=None)
    xs=[(q['width']-seed)/radius for q in band];ys=[q[side]-.5 for q in band]
    co=polyfit(xs,ys,degree)
    def val(x,j=0):
        return math.fsum(a*math.factorial(i)/math.factorial(i-j)*x**(i-j) for i,a in enumerate(co) if i>=j)/radius**j
    lo,hi=min(xs),max(xs)
    valid=val(lo,1)>0>val(hi,1) and all(val(lo+(hi-lo)*i/40,2)<0 for i in range(41))
    p=curv=mid=None
    if valid:
        a,b=bisect(lambda t:val(t,1),lo,hi,1e-12)
        t=(a+b)/2;p=seed+radius*t;curv=val(t,2)
        if lo<=(c/2-seed)/radius<=hi:mid=val((c/2-seed)/radius,1)
    return dict(radius=radius,degree=degree,count=len(xs),seed=seed,peak=p,rho=p/c if p else None,
                midpoint_slope=mid,curvature=curv,fit_error=max(abs(val(t)-y) for t,y in zip(xs,ys)))
def predict(law,sg):
    K,Q,U,V=law;K*=sg;U*=sg
    def solve(fn):
        if fn(.003)>0>fn(.073):return sum(bisect(fn,.003,.073,1e-13))/2
    p=solve(lambda w:K+2*Q*w+3*U*w*w+4*V*w**3)
    c=solve(lambda w:K+Q*w+U*w*w+V*w**3)
    return dict(leading_shift=pg.cubic_shift(K,Q,U),quartic_peak=p,quartic_cross=c,quartic_rho=p/c if p and c else None)
def study(tag,field,law,prior,history,out):
    base=evaluator(field)
    points={}
    def point(w,n,sg):
        if (w,n,sg) not in points:points[w,n,sg]=base(w,n,sg)
        return points[w,n,sg]
    grids={};found=[];est=[];top=[];pmax=0
    for n in ORDERS:
        rows=[]
        for w in WIDTHS:
            p,m=point(w,n,1),point(w,n,-1)
            F=p['ratio'];B=m['ratio'];odd=(F-B)/2;even=(F+B-1)/2
            old=history.get((w,n))
            if old:pmax=max(pmax,abs(F-float(old['forward'])),abs(B-float(old['backward'])))
            q=dict(**tag,order=n,width=w,entry=p['entry'],exit=p['exit'],delta=p['delta'],drift=p['drift'],
                   forward=F,backward=B,odd=odd,even=even,margin=abs(odd)+even,
                   forward_balance=p['balance'],backward_balance=m['balance'],
                   max_error=max(p['error'],m['error']),level_gap=p['level_gap'],bad_sign=p['bad_sign'])
            rows.append(q);out['paired'].append(q)
        grids[n]=rows
        for sg,side in SIDES.items():
            name=side+'_balance'
            hits=[(a['width'],b['width']) for a,b in zip(rows,rows[1:]) if a[name]*b[name]<0]
            hits.extend((q['width'],q['width']) for q in rows if q[name]==0)
            seed=max(rows,key=lambda a:a[side])['width']
            count=sum(a[side]<b[side]>=c[side] for a,b,c in zip(rows,rows[1:],rows[2:]))
            direction=dict(**tag,order=n,side=side)
            t=dict(**direction,brackets=len(hits),local_maxima=count,seed=seed,
                   sample_high=max(a[side] for a in rows),sample_low=min(a[side] for a in rows),
                   interior=int(seed not in (WIDTHS[0],WIDTHS[-1])))
            out['directions'].append(t);top.append(t)
            for j,(a,b) in enumerate(sorted(hits)):
                test=lambda w:point(w,n,sg)['balance']
                l,r=bisect(test,a,b,8e-9);c=(l+r)/2
                P=point(c,n,sg);M=point(c,n,-sg)
                F,B=(P['ratio'],M['ratio']) if sg==1 else (M['ratio'],P['ratio'])
                slope=(point(c+.0002,n,sg)['ratio']-point(c-.0002,n,sg)['ratio'])/.0004 if .0032<=c<=.0728 else None
                hist=prior.get(n)
                ok=None if not hist else int(hist['side']==side and float(hist['lo'])<=c<=float(hist['hi']))
                z=dict(**direction,event=j,scan_lo=a,scan_hi=b,lower=l,upper=r,cross=c,delta=P['delta'],drift=P['drift'],
                     bal_lower=test(l),bal_upper=test(r),balance=test(c),odd=(F-B)/2,even=(F+B-1)/2,
                     cross_gap=P['ratio']-.5,other_gap=M['ratio']-.5,cross_slope=slope,prior_match=ok)
                out['crossings'].append(z);found.append(z)
                if len(hits)!=1 or not t['interior']:continue
                radii=(.003,.004,.005) if seed<.015 else (.005,.007,.009)
                for frac in (.045,.075,.105):
                    h=frac*c
                    if .003<=c/2-2*h and c/2+2*h<=.073:
                        slope,curv=pg.stencil(lambda w:point(w,n,sg)['ratio']-.5,c/2,h)
                        out['midpoint'].append(dict(**direction,fraction=frac,step=h,cross=c,slope=slope,
                            curvature=curv,rho_newton=.5-slope/(c*curv) if curv else None))
                for radius in radii:
                    for degree in (3,4):
                        fit=localfit(rows,side,seed,radius,degree,c)
                        f=dict(**direction,**fit,cross=c,primary=int(n==32 and radius==radii[1] and degree==3))
                        out['vertices'].append(f);est.append(f)
    ev=[z for z in found if z['order']==32]
    ok=len(found)==2 and len(ev)==1 and len({z['side'] for z in found})==1
    side=ev[0]['side'] if ok else 'unresolved'
    good=[f for f in est if f['peak'] is not None and f['midpoint_slope'] is not None]
    primary=next((f for f in good if f['primary']),None)
    r={k:None for k in ('cross cross_span peak peak_R peak_span rho shift rho_min rho_max slope_min slope_max '
       'leading_shift quartic_peak quartic_cross quartic_rho prior_match selected_min opposite_max').split()}
    flags=[]
    if not ok:flags.append('topology')
    else:
        sg=1 if side=='forward' else -1
        c=ev[0]['cross']
        r.update(**predict(law,sg),cross=c,cross_span=abs(found[0]['cross']-found[1]['cross']),
                 prior_match=min(z['prior_match'] for z in found) if prior else None,
                 selected_min=min(sg*q['odd'] for grid in grids.values() for q in grid),
                 opposite_max=max(t['sample_high']-.5 for t in top if t['side']!=side))
        if r['prior_match']==0:flags.append('prior')
        if r['cross_span']>5e-6 or any(z['cross_slope'] is None or z['cross_slope']>=0 or abs(z['cross_gap'])>1e-6 for z in found):flags.append('cross')
        if r['selected_min']<=0 or r['opposite_max']>=0 or any(q['even']>=0 for grid in grids.values() for q in grid):flags.append('orientation')
        if any(t['local_maxima']!=1 for t in top if t['side']==side):flags.append('maxima')
        if len(good)!=12 or not primary:flags.append('fit')
        if primary:
            p=primary['peak'];low=min(z['lower'] for z in found);high=max(z['upper'] for z in found)
            r.update(peak=p,peak_R=point(p,32,sg)['ratio'],peak_span=max(z['peak'] for z in good)-min(z['peak'] for z in good),
                     rho=p/c,shift=p/c-.5,rho_min=min(z['peak'] for z in good)/high,rho_max=max(z['peak'] for z in good)/low,
                     slope_min=min(z['midpoint_slope'] for z in good),slope_max=max(z['midpoint_slope'] for z in good))
            if p>=c or r['peak_R']<=.5 or r['peak_span']>5e-5:flags.append('peak')
    gap=max(abs(a[k]-b[k]) for a,b in zip(grids[16],grids[32]) for k in SIDES.values())
    err=max(q['error'] for q in points.values());edge=max(q['edge_norm'] for q in points.values());bad=sum(q['bad_sign'] for q in points.values())
    if gap>1e-6 or err>1e-6 or edge>1e-4 or bad or pmax>1e-6:flags.append('numerics')
    mids=[z for z in out['midpoint'] if all(z[k]==tag[k] for k in tag)]
    r.update(direct_low=min((z['slope'] for z in mids),default=None),
             direct_high=max((z['slope'] for z in mids),default=None))
    status='unresolved'
    if r['rho'] is not None and len(mids)==6:
        status='above' if r['rho_min']>.5 and min(r['slope_min'],r['direct_low'])>0 else 'below' if r['rho_max']<.5 and max(r['slope_max'],r['direct_high'])<0 else 'mixed'
    result=dict(**tag,side=side,**r,valid_fits=len(good),order_gap=gap,max_error=err,max_edge=edge,
                bad_signs=bad,prior_gap=pmax if history else None,evaluations=len(points),status=status,review=int(bool(flags)),reasons=','.join(flags))
    out['summary'].append(result)
    return result

CONTROLS=['central','mirror','narrow','flipped','symmetric']
def run(job):
    L,A,x,y,m=job;out=defaultdict(list)
    if L is None:
        z=Control('mirror' if m=='narrow' else m)
        if m=='narrow':
            z.poly=tuple(t*3**i for i,t in enumerate(z.poly))
            z.law=tuple(t*3**(i+1) for i,t in enumerate(z.law))
        a=study(dict(x=x,y=y,model=m,n=0),z,z.law,{},{},out)
        if m=='symmetric':
            need(a['rho'] is None and not out['crossings'],'null topology')
        else:
            need(a['side']==('backward' if m in ('mirror','narrow') else 'forward'),'orientation')
            need(a['status']==('below' if m=='flipped' else 'above') and not a['review'],'control shift')
        return out
    anchors,crit,_=pg.parent.read_inputs(x,y,m)
    laws=pg.references()
    for n in v.D['grids']:
        tag=dict(x=x,y=y,model=m,n=n);k=(x,y,m,n)
        prior={int(r['order']):r for r in v.read(H,'orientation') if key(r)==k}
        history={(float(r['width']),int(r['order'])):r for r in v.read(H,'paired') if key(r)==k}
        need(len(anchors[n])==2433 and len(history)==62 and len(prior)==2,'input coverage')
        field=Geometry(L,A,tag,anchors[n],crit[n])
        print('V133 BOTH SIDES',x,m,n,flush=True)
        a=study(tag,field,laws[k],prior,history,out)
        out['guards'].append(dict(**tag,**field.guards()))
        print('V133 DONE',x,m,n,a['side'],'rho',a['rho'],a['status'],'review',a['review'],flush=True)
    return out

def compare(out):
    groups=defaultdict(list)
    for r in out['summary']:groups[r['x'],r['y'],r['model']].append(r)
    for (x,y,m),group in groups.items():
        valid=[r for r in group if r['rho'] is not None]
        sides=set(r['side'] for r in group)
        stable=len(sides)==1 and len(valid)==len(group)
        lo=min((r['rho_min'] for r in valid),default=None);hi=max((r['rho_max'] for r in valid),default=None)
        flag=any(r['review'] for r in group)
        result='unresolved'
        if stable and not flag:
            result='above' if all(r['status']=='above' for r in valid) else 'below' if all(r['status']=='below' for r in valid) else 'mixed'
        out['sensitivity'].append(dict(x=x,y=y,model=m,grids=len(group),resolved=len(valid),side=next(iter(sides)) if len(sides)==1 else 'mixed',rho_low=lo,rho_high=hi,status=result,review=int(flag)))
    for m in sorted(set(q['model'] for q in out['sensitivity'])):
        a=[r for r in out['sensitivity'] if r['model']==m]
        if len(a)!=3:continue
        ready=all(r['status']!='unresolved' for r in a)
        lo=max(r['rho_low'] for r in a) if ready else None;hi=min(r['rho_high'] for r in a) if ready else None
        out['comparison'].append(dict(model=m,all_above=int(all(r['status']=='above' for r in a)) if ready else None,
            common_low=lo,common_high=hi,overlap=int(lo<=hi) if ready else None,
            max_departure=max(max(abs(r['rho_low']-.5),abs(r['rho_high']-.5)) for r in a) if ready else None))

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
        a,b,c=out['summary'][:3]
        need(abs(a['rho']-b['rho'])<1e-9 and abs(c['cross']*3-b['cross'])<4e-8 and abs(c['rho']-b['rho'])<1e-5,'reflection and scale')
    compare(out)
    from report133 import save
    save(out,args.out_dir,demo)
    print('V133 COMPLETE',args.out_dir)
if __name__=='__main__':main()
