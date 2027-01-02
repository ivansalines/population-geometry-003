#!/usr/bin/env python3
"""Stationarity continuation and shifted width meshes. Execute via run_verified.sh."""
import argparse, csv, gc, hashlib, json, math, os, platform, sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
from pathlib import Path
import inspect_population_geometry_v133 as parent
import inspect_population_geometry_v127 as core
from inspect_population_geometry_v133 import v, R, need, key, Geometry, Control, ORDERS, SIDES
from inspect_population_geometry_v123 import refine as original_refine
from inspect_population_geometry_v122 import profile

PRIOR=R/'inputs/v133'
TOLS=(2e-13,5e-14,2e-14,2e-15)
BASE,MID,MAIN,FLOOR=TOLS
NATIVE=parent.WIDTHS
GRIDS={'native':NATIVE,'shifted':(NATIVE[0],)+tuple(round((a+b)/2,8) for a,b in zip(NATIVE,NATIVE[1:]))+(NATIVE[-1],)}
PROTOCOL='v134.1'
TITLE='Population Geometry v134 — Stationarity-Tolerance Continuation, Spurious Crest Discrimination & Intrinsic Half-Width Shift Resolution Audit'
CONTROLS=parent.CONTROLS
EVAL=parent.evaluator
def load():
    need(v.sha(PRIOR/'SHA256SUMS')=='82131a241047cae00288bc62f4387ec02bf4d705e8532658cabcc2fe0b27b44e','v133 archive identity')
    manifest={s.split(maxsplit=1)[1]:s.split()[0] for s in (PRIOR/'SHA256SUMS').read_text().splitlines()}
    for p in PRIOR.iterdir():
        if p.name=='SHA256SUMS':continue
        rel={'run_verified_v133.sh':'scripts/run_verified.sh','test_board_v133.cjs':'scripts/test_board.cjs'}.get(p.name,p.name)
        opts=['./'+rel,'./population_geometry_v133/'+rel]
        need(v.sha(p) in [manifest.get(name) for name in opts],p.name)
    need(json.loads((PRIOR/'run_report.json').read_text())['synthetic'] is False,'synthetic parent')
    return parent.load()

class Tracer:
    """Reproduce the v123 iteration until success. Return a checked best point on exhaustion."""
    def __init__(self,tol,profile_fn=profile):
        self.tol=tol
        self.fn=profile_fn
        self.stats={}
        self.recent=None
    def __call__(self,pair,f,sg,l,r):
        s=(l+r)/2
        best=None
        for it in range(1,45):
            z,d,c=self.fn(pair(s),f)
            if best is None or abs(d)<best[0]:best=(abs(d),s,z,c)
            if abs(d)<self.tol:
                stop='target'
                break
            if d*sg>0:l=s
            else:r=s
            t=s-d/c if c else l
            nxt=t if l<t<r else (l+r)/2
            if nxt==s:
                stop='stalled'
                break
            s=nxt
        else: stop='limit'
        res,s,z,c=best
        need(res<1e-9 and sg*z>0 and sg*c<0,'stationary refinement')
        a=self.stats.setdefault(sg,dict(calls=0,target=0,stalled=0,limit=0,iterations=0,
            max_iterations=0,worst=0.,worst_f=None,max_miss=0.))
        a['calls']+=1
        a[stop]+=1
        a['iterations']+=it
        a['max_iterations']=max(a['max_iterations'],it)
        if a['worst_f'] is None or res>a['worst']:a.update(worst=res,worst_f=f)
        if stop!='target':a['max_miss']=max(res,a['max_miss'])
        if self.recent is not None:
            b=self.recent
            b['solved']+=1
            b[stop]+=1
            b['worst']=max(b['worst'],res)
        return s,z,-sg*c,res

@contextmanager
def instrument(tag,trace,out):
    # A worker handles one setting at a time. Restore imported bindings on every exit.
    def wrapped(field):
        fn=EVAL(field)
        def measure(w,n,sg):
            d=dict(solved=0,target=0,stalled=0,limit=0,worst=0.)
            trace.recent=d
            try:q=fn(w,n,sg)
            finally:trace.recent=None
            out['evaluations'].append(dict(**tag,order=n,side=SIDES[sg],width=w,
                ratio=q['ratio'],balance=q['balance'],error=q['error'],edge_norm=q['edge_norm'],
                level_gap=q['level_gap'],bad_sign=q['bad_sign'],**d))
            return q
        return measure
    orig=core.refine,parent.WIDTHS,parent.evaluator
    try:
        core.refine=trace
        parent.WIDTHS=GRIDS[tag['phase']]
        parent.evaluator=wrapped
        yield
    finally:
        core.refine,parent.WIDTHS,parent.evaluator=orig

def narrow_control(m):
    z=Control('mirror' if m=='narrow' else m)
    if m=='narrow':
        z.poly=tuple(t*3**i for i,t in enumerate(z.poly))
        z.law=tuple(t*3**(i+1) for i,t in enumerate(z.law))
    return z

def dip_target(x,model):
    return (.007 if model=='back' else .006) if x==16001 else None

def peaks(rows,side):
    return [b for a,b,c in zip(rows,rows[1:],rows[2:]) if a[side]<b[side]>=c[side]]

def check_band(tag,out,s):
    for order in ORDERS:
        rows=[q for q in out['paired'] if q['order']==order]
        need(tuple(q['width'] for q in rows)==GRIDS[tag['phase']],'width coverage')
        side=s['side']
        active=side in SIDES.values()
        pt=dip_target(tag['x'],tag['model'])
        d=worst=loc=None
        if pt is not None:
            band=[r for r in rows if pt-.001-1e-12<=r['width']<=pt+.0005+1e-12]
            need(len(band)==(4 if tag['phase']=='native' else 3),'dip band')
            worst,loc=min((b['backward']-a['backward'],b['width']) for a,b in zip(band,band[1:]))
            if tag['phase']=='native':
                d=band[2]['backward']-band[1]['backward']
        mismatch=sum(int(r[sd+'_balance']*(r[sd]-.5)>0) for r in rows for sd in SIDES.values())
        out['features'].append(dict(**tag,order=order,side=side,probe=pt,dip_step=d,
            min_step=worst,step_end=loc,even_edge=rows[0]['even'],nonnegative_even=sum(q['even']>=0 for q in rows),
            sign_mismatch=mismatch,maxima=len(peaks(rows,side)) if active else None,
            seed=max(rows,key=lambda a:a[side])['width'] if active else None))
        for sd in SIDES.values():
            for j,q in enumerate(peaks(rows,sd)):
                out['crests'].append(dict(**tag,order=order,side=sd,event=j,width=q['width'],ratio=q[sd]))

def omissions(tag,out,s):
    """Fixed design, no change to the primary estimator."""
    cuts=[]
    if s['rho'] is not None:
        z=next(q for q in out['vertices'] if q['primary'] and q['peak'] is not None and q['midpoint_slope'] is not None)
        rows=[r for r in out['paired'] if r['order']==32 and abs(r['width']-z['seed'])<=z['radius']+1e-12]
        for j,q in enumerate(rows):
            fit=parent.localfit(rows[:j]+rows[j+1:],s['side'],z['seed'],z['radius'],3,s['cross'])
            rho=fit['rho'] if fit['midpoint_slope'] is not None else None
            cuts.append(dict(**tag,omitted=q['width'],rho_loo=rho,delta_rho=rho-s['rho'] if rho is not None else None))
    out['omissions'].extend(cuts)
    good=[q for q in cuts if q['rho_loo'] is not None]
    top=max(good,key=lambda a:abs(a['delta_rho'])) if good else None
    s.update(loo_attempts=len(cuts),loo_valid=len(good),loo_min=min((q['rho_loo'] for q in good),default=None),
        loo_max=max((q['rho_loo'] for q in good),default=None),influence_w=top['omitted'] if top else None,
        max_effect=abs(top['delta_rho']) if top else None)

def analyze(tag,field,law,prior,history,trace,demo):
    out=defaultdict(list)
    with instrument(tag,trace,out):
        s=parent.study(tag,field,law,prior,history,out)
    check_band(tag,out,s)
    omissions(tag,out,s)
    if not demo:
        g=field.guards()
        need(len(trace.stats)==2 and sum(a['calls'] for a in trace.stats.values())==2*g['solves'],'solver accounting')
        for sg,stat in sorted(trace.stats.items()):
            need(stat['calls']==sum(stat[k] for k in ('target','stalled','limit')),'stop count')
            out['stops'].append(dict(**tag,branch=sg,**stat))
        out['guards'].append(dict(**tag,**g))
    need(len(out['evaluations'])==s['evaluations'],'evaluation count')
    misses=sum(d['limit']+d['stalled'] for d in out['evaluations'])
    worst=max(d['worst'] for d in out['evaluations'])
    if not demo:
        need(sum(d['solved'] for d in out['evaluations'])==2*g['solves'],'probe count')
        need(misses==sum(a['calls']-a['target'] for a in trace.stats.values()),'miss accounting')
        need(worst==g['max_stationarity'],'returned stationarity')
    extras=[]
    if misses:extras.append('stop')
    if any(d['sign_mismatch'] for d in out['features']):extras.append('balance')
    if any(q['curvature']>=0 for q in out['midpoint']):extras.append('curvature')
    if s['loo_valid']!=s['loo_attempts']:extras.append('deletion')
    flags=[a for a in s['reasons'].split(',') if a]+extras
    # E >= 0 is tracked separately. A measured side inversion or inactive crossing is still a veto.
    veto=[r for r in flags if r!='orientation' or s['selected_min']<=0 or s['opposite_max']>=0]
    sign='unresolved'
    if not veto and s['loo_valid'] and len(out['midpoint'])==6:
        if s['status']=='above' and s['loo_min']>.5:sign='above'
        elif s['status']=='below' and s['loo_max']<.5:sign='below'
        else:sign='mixed'
    s.update(review=int(bool(flags)),reasons=','.join(flags),shift_status=sign,
        misses=misses,worst=worst if not demo else None,positive=sum(q['slope']>0 for q in out['midpoint']))
    return out

from functools import lru_cache
@lru_cache(None)
def history_for(x,y,m):
    def match(q):return key(q)[:3]==(x,y,m)
    anchors,crit,_=parent.pg.parent.read_inputs(x,y,m)
    pairs=defaultdict(dict)
    prior=defaultdict(dict)
    for r in v.read(PRIOR,'paired'):
        if match(r):pairs[int(r['n'])][float(r['width']),int(r['order'])]=r
    for r in v.read(PRIOR,'crossings'):
        if match(r):prior[int(r['n'])][int(r['order'])]=dict(side=r['side'],lo=r['scan_lo'],hi=r['scan_hi'])
    return anchors,crit,pairs,prior,parent.pg.references()

def run_one(job):
    L,A,x,y,m,n,tol=job
    tag=dict(x=x,y=y,model=m,n=n,tol=tol)
    demo=L is None
    merged=defaultdict(list)
    if not demo:
        anchors,crit,pairs,prior,laws=history_for(x,y,m)
        need(len(anchors[n])==2433 and len(pairs[n])==174 and len(prior[n])==2,'v133 coverage')
    for phase in GRIDS:
        mark=dict(**tag,phase=phase)
        trace=Tracer(tol)
        if demo:
            field=narrow_control(m)
            out=analyze(mark,field,field.law,{},{},trace,True)
        else:
            field=Geometry(L,A,mark,anchors[n],crit[n])
            # Historical agreement is a baseline diagnostic only. Varying tolerance can move samples.
            out=analyze(mark,field,laws[x,y,m,n],prior[n],pairs[n] if tol==BASE and phase=='native' else {},trace,False)
        for k,r in out.items():merged[k].extend(r)
        del field
        gc.collect()
    return dict(merged)

def low(xs):return min((q for q in xs if q is not None),default=None)
def high(xs):return max((q for q in xs if q is not None),default=None)
def span(xs):return max(xs)-min(xs) if xs and None not in xs else None
def direction(vals):
    ss=set(vals)
    if not ss or 'unresolved' in ss:return 'unresolved'
    if len(ss)==1:return next(iter(ss))
    return 'mixed'

def aggregate(out,demo,rollup=True):
    groups=defaultdict(list)
    features=defaultdict(list)
    for s in out['summary']:groups[key(s)].append(s)
    for f in out['features']:features[key(f)].append(f)
    for k,rows in groups.items():
        tag=dict(zip(('x','y','model','n'),k))
        need(len(rows)==(2 if demo else 8),'factorial coverage')
        by={(s['tol'],s['phase']):s for s in rows}
        fs=features[k]
        primary=by[MAIN,'native']
        contrast=[r for r in rows if r['tol'] in (MID,MAIN)]
        need(len(contrast)==(2 if demo else 4),'primary settings')
        lo=low([s[j] for s in contrast for j in ('rho_min','loo_min')])
        hi=high([s[j] for s in contrast for j in ('rho_max','loo_max')])
        verdict=direction(s['shift_status'] for s in contrast)
        sides={r['side'] for r in contrast}
        if len(sides)!=1 or 'unresolved' in sides:verdict='unresolved'
        tol_span=high([span([by[t,p]['rho'] for t in (MID,MAIN)]) for p in GRIDS]) if not demo else None
        phase_span=high([span([by[t,p]['rho'] for p in GRIDS]) for t in ([MAIN] if demo else [MID,MAIN])])
        usable=[s for s in rows if s['tol']==FLOOR]
        floor=direction(s['shift_status'] for s in usable)
        if any(s['misses'] for s in usable):floor='missed_target'
        if floor in ('above','below','mixed') and verdict in ('above','below') and verdict!=floor:verdict='mixed'
        checks=[f for f in fs if f['tol'] in (MID,MAIN)]
        dip='not_tested'
        if dip_target(k[0],k[2]) is not None:
            base=[f['dip_step'] for f in fs if f['tol']==BASE and f['phase']=='native']
            if any(s['misses'] for s in rows if s['tol'] in (BASE,MID,MAIN)):dip='unresolved'
            elif max(base)>=0:dip='baseline_not_repeated'
            elif min(f['min_step'] for f in checks)>0:dip='removed'
            elif max(f['min_step'] for f in checks)<0:dip='persistent'
            else:dip='mixed'
        e0=[f['even_edge'] for f in checks]
        edge='negative' if max(e0)<0 else 'positive' if min(e0)>0 else 'mixed'
        if any(s['misses'] for s in contrast):edge='unresolved'
        q=dict(**tag,side=primary['side'],cross=primary['cross'],peak=primary['peak'],rho=primary['rho'],
            envelope_low=lo,envelope_high=hi,phase_span=phase_span,tol_span=tol_span,
            cross_range=span([s['cross'] for s in contrast]),shift_status=verdict,
            stress_status=floor,dip=dip,edge=edge,phase_cases=len(contrast),
            review_cases=sum(s['review'] for s in contrast),misses=sum(s['misses'] for s in contrast))
        out['resolution'].append(q)
        if not demo:
            for phase in GRIDS:
                for t0,t1 in zip(TOLS,TOLS[1:]):
                    a,b=by[t0,phase],by[t1,phase]
                    def diff(q):return b[q]-a[q] if None not in (a[q],b[q]) else None
                    out['continuation'].append(dict(**tag,phase=phase,previous=t0,tol=t1,d_cross=diff('cross'),
                        d_peak=diff('peak'),d_rho=diff('rho'),d_worst=diff('worst'),
                        achieved=int(not (a['misses'] or b['misses']))))
    if not demo and rollup:
        for x,y in v.D['bridges']:
            a=[s for s in out['resolution'] if s['x']==x]
            need(len(a)==9,'bridge coverage')
            out['bridges'].append(dict(x=x,y=y,cases=len(a),above=sum(s['shift_status']=='above' for s in a),
                below=sum(s['shift_status']=='below' for s in a),mixed=sum(s['shift_status']=='mixed' for s in a),
                unresolved=sum(s['shift_status']=='unresolved' for s in a),
                shift_status=direction(s['shift_status'] for s in a),
                envelope_low=low([s['envelope_low'] for s in a]),envelope_high=high([s['envelope_high'] for s in a]),
                dip_removed=sum(s['dip']=='removed' for s in a),dip_persistent=sum(s['dip']=='persistent' for s in a)))

def solver_controls():
    # Test the actual stop instrumentation with a regular root and an unreachable tolerance.
    for sign in (-1,1):
        def regular(s,f):return sign,sign*(.42-s),-sign
        obj=Tracer(MAIN,regular)
        s,_,_,rr=obj(lambda q:q,0.,sign,.3,.6)
        need(abs(s-.42)<1e-14 and rr<MAIN and obj.stats[sign]['target']==1,'target control')
        def step(s,f):return sign,sign*(1e-12 if s<.42 else -1e-12),-sign
        miss=Tracer(FLOOR,step)
        ss,_,_,rr=miss(lambda q:q,0.,sign,.3,.6)
        need(rr>=FLOOR and miss.stats[sign]['target']==0 and miss.stats[sign]['limit']+miss.stats[sign]['stalled']==1,'missed control')
        near=Tracer(MAIN,step)
        near(lambda q:q,0.,sign,.42,math.nextafter(.42,1.))
        need(near.stats[sign]['stalled']==1,'stalled control')
    need(len(GRIDS['native'])==87 and len(GRIDS['shifted'])==88 and
        set(NATIVE)&set(GRIDS['shifted'])=={.003,.073},'mesh design')

def validate_tests(out):
    for phase in GRIDS:
        d={s['model']:s for s in out['summary'] if s['phase']==phase}
        for m,s in d.items():
            if m=='symmetric':
                need(s['rho'] is None and s['shift_status']=='unresolved' and
                    not any(q['model']==m for q in out['crossings']),'null topology')
                continue
            need(s['side']==('backward' if m in ('mirror','narrow') else 'forward'),'orientation')
            need(s['shift_status']==('below' if m=='flipped' else 'above') and not s['review'],'sign')
        a,b,c=(d[k] for k in ('central','mirror','narrow'))
        need(abs(a['rho']-b['rho'])<1e-9 and abs(3*c['cross']-b['cross'])<4e-8 and abs(c['rho']-b['rho'])<1e-5,'reflection and scale')
    # Explicitly exercise all three dip classifications with numeric sentinel data.

    z=[r for r in out['summary'] if r['model']=='narrow']
    ff=[r for r in out['features'] if r['model']=='narrow']
    for label,signs in [('removed',(1,1)),('persistent',(-1,-1)),('mixed',(-1,1))]:
        fixture=defaultdict(list)
        for t in TOLS:
            for s in z:
                fixture['summary'].append(dict(s,x=16001,tol=t,worst=0.))
            for f in ff:
                fixture['features'].append(dict(f,x=16001,tol=t,dip_step=-1.,min_step=signs[int(f['phase']=='shifted')]))
        # Test via an isolated single synthetic group, bypassing only real bridge rollup.
        aggregate(fixture,False,rollup=False)
        need(fixture['resolution'][0]['dip']==label,'dip control')

def fingerprint():
    return (v.sha(R/'SOURCE_SHA256.txt'),sys.version,platform.machine(),platform.system(),platform.libc_ver(),PROTOCOL)

def cache_run(arg):
    job,folder,stamp=arg
    _,_,x,y,m,n,tol=job
    name=f'{x}_{y}_{m}_{n}_{tol:.0e}'
    fn=folder/(name+'.json')
    dg=folder/(name+'.sha256')
    if fn.is_file() and dg.is_file() and v.sha(fn)==dg.read_text():
        data=json.loads(fn.read_text())
        if data['stamp']==stamp and data['name']==name:
            print('V134 REUSE',name,flush=True)
            return name
    print('V134 START',name,flush=True)
    records=run_one(job)
    tmp=fn.with_suffix('.part')
    tmp.write_text(json.dumps(dict(stamp=stamp,name=name,data=records),allow_nan=False,separators=(',',':')))
    tmp.replace(fn)
    dg.write_text(v.sha(fn))
    print('V134 DONE',name,*[s['shift_status'] for s in records['summary']],
          'misses',sum(q['misses'] for q in records['summary']),flush=True)
    return name

def main():
    parser=argparse.ArgumentParser(description=TITLE)
    parser.add_argument('--out-dir',type=Path,required=True)
    parser.add_argument('--cache',type=Path,default=Path('.v134-cache'))
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--self-test',action='store_true')
    a=parser.parse_args()
    need(1<=a.workers<=64,'workers')
    need(not a.out_dir.exists(),'output directory already exists')
    demo=a.self_test
    solver_controls()
    out=defaultdict(list)
    def extend(data):
        for name,rows in data.items():out[name].extend(rows)
    if demo:
        for model in CONTROLS:
            extend(run_one((None,None,1,2,model,0,MAIN)))
        validate_tests(out)
    else:
        L,M=load()
        stamp=json.dumps(fingerprint(),separators=(',',':'))
        cache=a.cache/hashlib.sha256(stamp.encode()).hexdigest()[:16]
        cache.mkdir(exist_ok=True,parents=True)
        jobs=[(L,A,x,y,m,n,tol) for tol in (BASE,MAIN,MID,FLOOR) for n in v.D['grids']
              for x,y in reversed(v.D['bridges']) for m,A in M.items()]
        need(len(jobs)==108,'factorial jobs')
        print('V134 JOBS',len(jobs),'WORKERS',a.workers,'CACHE',cache,flush=True)
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            future=[pool.submit(cache_run,(j,cache,stamp)) for j in jobs]
            for i,f in enumerate(as_completed(future),1):
                print('V134 PROGRESS',i,'/',len(jobs),f.result(),flush=True)
        for f in future:
            name=f.result()
            fn=cache/(name+'.json')
            need(v.sha(fn)==fn.with_suffix('.sha256').read_text(),'cache digest')
            obj=json.loads(fn.read_text())
            need(obj['name']==name and obj['stamp']==stamp,'cache identity')
            extend(obj['data'])
    aggregate(out,demo)
    need(len(out['summary'])==(10 if demo else 216) and len(out['paired'])==(1750 if demo else 37800),'scan coverage')
    from report134 import save
    save(out,a.out_dir,demo,a.workers if not demo else 1)
    print('V134 COMPLETE',a.out_dir,flush=True)
if __name__=='__main__':main()
