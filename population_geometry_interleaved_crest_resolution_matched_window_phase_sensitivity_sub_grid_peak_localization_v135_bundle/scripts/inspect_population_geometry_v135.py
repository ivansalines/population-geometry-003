#!/usr/bin/env python3
"""Population Geometry v135. Run via scripts/run_verified.sh. Python standard library."""
import argparse, csv, gc, hashlib, json, math, os, platform, sys
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
import inspect_population_geometry_v134 as old
from inspect_population_geometry_v134 import R, v, parent, need, key, Geometry, Tracer, ORDERS, SIDES, MID, MAIN

TITLE='Population Geometry v135 — Interleaved Crest Resolution, Matched-Window Phase Sensitivity & Sub-Grid Peak Localization Audit'
PROTOCOL='135.1'
REF=R/'inputs/v134'
TOLS=(MAIN,MID)
PH=('native','quarter','shifted','three_quarter')
POOL='pooled'
PAIRS=('even_pair','odd_pair')
MESH=old.NATIVE
GRIDS={p:(MESH if j==0 else (MESH[0],)+tuple(round(a+(b-a)*j/4,8) for a,b in zip(MESH,MESH[1:]))+(MESH[-1],)) for j,p in enumerate(PH)}
WIDTHS=sorted(set().union(*GRIDS.values()))
BASE='x y model n'.split()
def sub(q,fields=BASE):return {j:q[j] for j in fields}
def ident(t):return key(t)+(float(t['tol']),)
def check_grids():
    need(len(WIDTHS)==345 and GRIDS['shifted']==old.GRIDS['shifted'],'mesh or inherited identity')
    for j,k in enumerate(PH):
        need(len(GRIDS[k])==(87 if j==0 else 88),'mesh size')
        need(tuple(w for i,w in enumerate(WIDTHS) if i%4==j or i in (0,344))==GRIDS[k],'phase layout')
    need(min(WIDTHS)==.003 and max(WIDTHS)==.073,'mesh support')

def load():
    md=REF/'SHA256SUMS'
    need(v.sha(md)=='d77bd941afd2f24eb59b195b1e826cba562bc0e07def647082432decda40a18e','v134 source')
    hashes={l.split(maxsplit=1)[1]:l.split()[0] for l in md.read_text().splitlines()}
    for p in REF.iterdir():
        if p!=md:
            need(v.sha(p) in (hashes.get('./'+p.name),hashes.get('./population_geometry_v134/'+p.name)),p.name)
    meta=json.loads((REF/'run_report.json').read_text())
    need(meta['synthetic'] is False and meta['source_sha256']==v.sha(REF/'SOURCE_SHA256.txt'),'v134 identity')
    need(len(refs())==27 and len(baselines())==108,'v134 references')
    return old.load()

@lru_cache(None)
def refs():
    return {key(q):q for q in v.read(REF,'resolution')}
@lru_cache(None)
def baselines():
    return {ident(q)+(q['phase'],):q for q in v.read(REF,'summary') if float(q['tol']) in TOLS}
@lru_cache(None)
def replay():
    data=defaultdict(dict)
    for q in v.read(REF,'paired'):
        if float(q['tol']) in TOLS:
            data[ident(q)+(q['phase'],)][float(q['width']),int(q['order'])]={s:q[s] for s in SIDES.values()}
    return data

def make_field(job):
    L,A,x,y,m,n,tol=job
    tag=dict(x=x,y=y,model=m,n=n,tol=tol)
    if L is None:
        f=old.narrow_control(m)
        return tag,f,f.law,{}
    anchors,crit,_,_,laws=old.history_for(x,y,m)
    need(len(anchors[n])==2433,'anchors')
    field=Geometry(L,A,tag,anchors[n],crit[n])
    hist={}
    for q in v.read(REF,'crossings'):
        if ident(q)==ident(tag) and q['phase']=='native':
            hist[int(q['order'])]=dict(side=q['side'],lo=q['scan_lo'],hi=q['scan_hi'])
    need(len(hist)==2,'v134 coverage')
    return tag,field,laws[key(tag)],hist

def phase_run(job,phase):
    tag,field,law,prior=make_field(job)
    demo=job[0] is None
    mark=dict(**tag,phase=phase)
    hist={}
    if not demo and phase in ('native','shifted'):
        hist=replay()[ident(tag)+(phase,)]
        need(len(hist)==len(GRIDS[phase])*2,'replay samples')
    orig=old.GRIDS
    try:
        old.GRIDS=GRIDS
        out=old.analyze(mark,field,law,prior,hist,Tracer(tag['tol']),demo)
    finally:
        old.GRIDS=orig
    # Retain the v134 moving-seed diagnostics as a distinct comparison.
    s=out['summary'][0]
    if hist:
        for q in out['paired']:
            t=hist[q['width'],q['order']]
            out['replay'].append(dict(**mark,order=q['order'],width=q['width'],
               d_forward=q['forward']-float(t['forward']),d_backward=q['backward']-float(t['backward'])))
    need(len(out['paired'])==2*len(GRIDS[phase]),'scan count')
    return dict(out)

def merge(out,data):
    for k,r in data.items():out[k].extend(r)

def collect(out):
    by_order={i:{} for i in ORDERS}
    for r in out['paired']:
        d=by_order[r['order']]
        w=r['width']
        if w in d:
            need(w in (.003,.073) and all(v==d[w][k] for k,v in r.items() if k!='phase'),'endpoint mismatch')
        else:d[w]=r
    for i,rows in by_order.items():
        need(sorted(rows)==WIDTHS,'interleaved union')
        by_order[i]=[rows[w] for w in WIDTHS]
    return by_order

def low(a):return min((x for x in a if x is not None),default=None)
def high(a):return max((x for x in a if x is not None),default=None)
def span(a):
    a=list(a)
    return max(a)-min(a) if a and None not in a else None
def both(a):
    a=list(a)
    if not a or None in a or 'unresolved' in a:return 'unresolved'
    return a[0] if all(x==a[0] for x in a) else 'mixed'
def sign(a,center=.5):
    a=list(a)
    if not a or None in a:return 'unresolved'
    return 'above' if min(a)>center else 'below' if max(a)<center else 'mixed'
def fit(rows,side,center,rad,deg,c):
    """Polynomial projection on a fixed physical interval. Check exact curvature extrema."""
    subset=[q for q in rows if abs(q['width']-center)<=rad+1e-12]
    xs=[(q['width']-center)/rad for q in subset]
    z=dict(count=len(xs),lo=low(q['width'] for q in subset),hi=high(q['width'] for q in subset),
           peak=None,rho=None,midpoint_slope=None,curvature=None,fit_error=None,valid=0)
    if len(xs)<=deg or min(xs)>=0 or max(xs)<=0:return z,None
    ys=[q[side]-.5 for q in subset]
    co=parent.polyfit(xs,ys,deg)
    def val(t,j=0):
        return math.fsum(a*math.factorial(i)/math.factorial(i-j)*t**(i-j) for i,a in enumerate(co) if i>=j)/rad**j
    z.update(fit_error=max(abs(val(t)-y) for t,y in zip(xs,ys)))
    lo,hi=min(xs),max(xs)
    checks=[lo,hi]
    if deg==4 and co[4]:
        extremum=-co[3]/(4*co[4])
        if lo<extremum<hi:checks.append(extremum)
    mid=(c/2-center)/rad
    if not (lo<mid<hi and max(val(t,2) for t in checks)<0 and val(lo,1)>0>val(hi,1)):return z,None
    a,b=parent.bisect(lambda u:val(u,1),lo,hi,1e-13)
    t=(a+b)/2
    peak=center+rad*t
    z.update(peak=peak,rho=peak/c,curvature=val(t,2),midpoint_slope=val(mid,1),valid=1)
    return z,lambda w:val((w-center)/rad)+.5

def radii(narrow):return (.003,.004,.005) if narrow else (.005,.007,.009)

def features(out,tag,order,rows,side):
    qm={q['width']:q[side] for q in rows}
    special=tag['x']==16001
    d=old.dip_target(tag['x'],tag['model'])
    notch=coarse=step=None
    peaks=old.peaks(rows,side)
    if special:
        b=[q[side] for q in rows if d-.001-1e-12<=q['width']<=d+.0005+1e-12]
        need(len(b)==13,'dip samples')
        step=min(y-x for x,y in zip(b,b[1:]))
        coarse=min(qm[.00775],qm[.00825])-qm[.008]
        notch=min(qm[.007875],qm[.008125])-qm[.008]
    out['shape'].append(dict(**tag,order=order,side=side,maxima=len(peaks),
        seed=max(rows,key=lambda a:a[side])['width'],dip_step=step,notch_depth=coarse,fine_depth=notch,
        near_peaks=sum(.0075<=p['width']<=.0085 for p in peaks) if special else None))
    for j,p in enumerate(peaks):
        out['pooled_crests'].append(dict(**tag,order=order,event=j,width=p['width'],ratio=p[side]))

def design(out,demo):
    """Assemble four matched scans and freeze one center for both tolerances and orders."""
    s=out['summary']
    tag=dict(**sub(s[0]),tol=s[0]['tol'])
    need([r['phase'] for r in s]==list(PH) and all(ident(q)==ident(tag) for q in s),'job grouping')
    grids=collect(out)
    side=s[0]['side']
    if side=='unresolved' or any(a['side']!=side or not a['cross'] for a in s):
        return None
    # The denominator has no phase dependence by construction. The crossing range is retained.
    c=s[0]['cross']
    center=c/2 if demo else float(refs()[key(tag)]['cross'])/2
    rad=radii(center<.015)
    for k,rows in grids.items():
        features(out,tag,k,rows,side)
        for phase in PH+PAIRS+(POOL,):
            grid=rows if phase==POOL else [q for q in out['paired'] if q['order']==k and q['phase']==phase]
            if phase in PAIRS:
                grid=[r for i,r in enumerate(rows) if i%2==PAIRS.index(phase) or i in (0,344)]
            for radius in rad:
                for degree in (3,4):
                    f,_=fit(grid,side,center,radius,degree,c)
                    main=int(degree==3 and radius==rad[1] and k==32)
                    out['matched'].append(dict(**tag,order=k,phase=phase,center=center,radius=radius,degree=degree,
                                               cross=c,primary=main,**f))
                    if main and f['valid']:
                        band=[q for q in grid if abs(q['width']-center)<=radius+1e-12]
                        for j,z in enumerate(band):
                            omit,_=fit(band[:j]+band[j+1:],side,center,radius,3,c)
                            out['point_cuts'].append(dict(**tag,phase=phase,omitted=z['width'],rho_loo=omit['rho']))
        # Evaluate the cubic trained on three phases at each withheld interior sample of the fourth.
        for phase in PH:
            band=[r for r in rows if abs(r['width']-center)<=rad[1]+1e-12]
            test=[r for r in band if r['phase']==phase]
            train=[r for r in band if r['phase']!=phase]
            f,fn=fit(train,side,center,rad[1],3,c)
            need(test and train,'empty holdout')
            errors=[fn(q['width'])-q[side] for q in test] if fn else []
            out['holdout'].append(dict(**tag,order=k,phase=phase,held=len(test),count=len(train),rho=f['rho'],
                rmse=math.sqrt(math.fsum(e*e for e in errors)/len(test)) if errors else None,
                max_error=high(abs(e) for e in errors)))
    primary=[r for r in out['matched'] if r['primary']]
    need(len(primary)==7,'primary fits')
    return dict(**tag,side=side,center=center,cross=c,peak=primary[-1]['peak'],radius=rad[1])

def probe_run(job,plan):
    """Direct off-grid checks. The extra values never enter a fit."""
    if plan is None or not plan['peak']:return {}
    tag,field,_,_=make_field(job)
    demo=job[0] is None
    sg=1 if plan['side']=='forward' else -1
    trace=Tracer(tag['tol'])
    out=defaultdict(list)
    h=.000125 if plan['center']<.015 else .00025
    c,p=plan['cross'],plan['peak']
    with old.instrument(dict(**tag,phase='native'),trace,out):
        fn=parent.evaluator(field)
        for order in ORDERS:
            for origin,x in [('mid',c/2),('fit',p)]:
                # Close to the vertex, ask directly about the two flanks.
                for j in (-2,-1,0,1,2):
                    w=x+j*h
                    need(.003<=w<=.073,'probe bounds')
                    q=fn(w,order,sg)
                    a=out['evaluations'][-1]
                    a.update(phase='probe',origin=origin,offset=j,step=h)
    if not demo:
        guard=field.guards()
        need(sum(q['solved'] for q in out['evaluations'])==2*guard['solves'],'probe accounting')
        need(max(q['worst'] for q in out['evaluations'])==guard['max_stationarity'],'probe residual')
        for sg,stat in sorted(trace.stats.items()):
            out['stops'].append(dict(**tag,phase='probe',branch=sg,**stat))
        out['guards'].append(dict(**tag,phase='probe',**guard))
    out['probes']=out.pop('evaluations')
    return dict(out)

def probe_checks(out,plan,tag):
    flags=[]
    if not plan or not plan['peak'] or len(out['probes'])!=20:return ['missing_probe']
    for order in ORDERS:
        lookup={}
        for origin in ('mid','fit'):
            group=sorted([p for p in out['probes'] if p['order']==order and p['origin']==origin],key=lambda p:p['offset'])
            need([p['offset'] for p in group]==[-2,-1,0,1,2],'probe stencil')
            lookup[origin]=group
        gain=lookup['fit'][2]['ratio']-lookup['mid'][2]['ratio']
        for origin,group in lookup.items():
            a,b,c,d,e=[q['ratio'] for q in group]
            h=group[2]['step']
            slope=(a-8*b+8*d-e)/(12*h)
            curvature=(-a+16*b-30*c+16*d-e)/(12*h*h)
            out['flanks'].append(dict(**tag,order=order,origin=origin,width=group[2]['width'],
                 step=h,ratio=c,inner_drop=c-max(b,d),outer_drop=c-max(a,e),gain=gain,slope=slope,
                 curvature=curvature,rho_newton=(group[2]['width']-slope/curvature)/plan['cross'] if curvature<0 else None))
            if origin=='fit' and (c<=.5 or c<=max(a,e)):flags.append('outer_flank')
    if any(p['error']>1e-6 or p['edge_norm']>1e-4 or p['bad_sign'] or
           p['balance']*(p['ratio']-.5)>0 for p in out['probes']):flags.append('probe_numerics')
    return flags

def verdict(out,plan,demo):
    summaries=out['summary']
    tag=dict(**sub(summaries[0]),tol=summaries[0]['tol'])
    misses=sum(q['limit']+q['stalled'] for q in out['stops'])
    need(misses==sum(q['limit']+q['stalled'] for q in out['evaluations']+out['probes']),'stalled accounting')
    flags=probe_checks(out,plan,tag)
    if misses:flags.append('stop')
    for s in summaries:
        flags.extend(q for q in s['reasons'].split(',') if q in
           ('topology','prior','cross','orientation','numerics','stop','balance','curvature','maxima'))
    if plan and not demo and plan['side']!=refs()[key(tag)]['side']:flags.append('side_change')
    if not plan:flags.append('topology')
    roots=out['crossings']
    cmin=low(q['lower'] for q in roots)
    cmax=high(q['upper'] for q in roots)
    cspan=span(q['cross'] for q in roots)
    if cspan is not None and cspan>5e-6:flags.append('cross_spread')
    if any(q['maxima']!=1 for q in out['shape']):flags.append('pooled_maxima')
    fits=out['matched']
    by={q['phase']:q['rho'] for q in fits if q['primary']}
    every=[by.get(p) for p in PH]
    pairs=[by.get(p) for p in PAIRS]
    full=by.get(POOL)
    moving=[s['peak']/plan['cross'] if plan and s['peak'] else None for s in summaries]
    moving_gap=span(moving)
    gap=span(every)
    twogap=span(pairs)
    cut=out['point_cuts']
    good=[q for q in fits if q['valid']]
    if len(good)!=84 or len(out['holdout'])!=8:flags.append('fit')
    if len(cut)!=sum(t['count'] for t in fits if t['primary']) or any(t['rho_loo'] is None for t in cut):flags.append('deletion')
    peaks=[z['peak'] for z in good]
    if peaks and (max(peaks)>=cmin or span(peaks)>5e-5):flags.append('peak_spread')
    cuts=[q['rho_loo'] for q in cut]+[q['rho'] for q in out['holdout']]
    if any(r is None for r in cuts):flags.append('holdout_or_cut')
    locations=peaks+[p*plan['cross'] for p in cuts if p is not None]
    lo=low(locations)/cmax if locations else None
    hi=high(locations)/cmin if locations else None
    # Matched slope at each phase's own order-specific C/2 is a sensitivity guard, never a replicate.
    slopes=[q['slope'] for q in out['midpoint']]
    if len(slopes)!=24:flags.append('stencil')
    fit_slopes=[t['midpoint_slope'] for t in good]
    fine=[r['slope'] for r in out['flanks'] if r['origin']=='mid']
    signs=[sign([lo,hi]),sign(slopes+fit_slopes,0.)]
    raw=both(signs)
    probe_sign=sign(fine,0.)
    # Track disagreement at the smallest scale separately. Poorly conditioned small stencils
    # cannot create a sign and do veto the stricter corroboration grade.
    status='unresolved' if flags else raw
    fine_status=both([status,probe_sign])
    if any(q['curvature']>=0 or (q['origin']=='fit' and (q['inner_drop']<=0 or q['gain']<=0))
            for q in out['flanks']):fine_status='unresolved'
    q4=summaries[0]['quartic_rho']
    out['sensitivity'].append(dict(**tag,side=plan['side'] if plan else 'unresolved',
          center=plan['center'] if plan else None,cross=plan['cross'] if plan else None,
          lower=cmin,upper=cmax,cross_span=cspan,peak=plan['peak'] if plan else None,rho=full,
          rho_min=lo,rho_max=hi,peak_span=span(peaks),valid_fits=len(good),
          native=every[0],quarter=every[1],shifted=every[2],three_quarter=every[3],even_pair=pairs[0],odd_pair=pairs[1],
          phase_span=gap,pair_span=twogap,moving_span=moving_gap,phase_status=sign(every),pair_status=sign(pairs),
          moving_status=sign(moving),fixed_vs_moving=gap/moving_gap if gap is not None and moving_gap else None,
          pair_vs_phase=twogap/gap if twogap is not None and gap else None,quartic_rho=q4,
          relative_gap=gap/abs(q4-.5) if gap is not None and q4 is not None and q4!=.5 else None,
          prior_gap=high(q['prior_gap'] for q in summaries),misses=misses,
          direct_low=low(slopes),direct_high=high(slopes),fine_sign=probe_sign,
          shift_status=status,fine_status=fine_status,reasons=','.join(sorted(set(flags)))))
    return out['sensitivity'][0]

def analyze(job,fetch):
    out=defaultdict(list)
    for p in PH:merge(out,fetch(p,lambda:phase_run(job,p)))
    plan=design(out,job[0] is None)
    if plan and plan['peak']:merge(out,fetch('probe',lambda:probe_run(job,plan)))
    verdict(out,plan,job[0] is None)
    return dict(out)

def rollup(out,demo):
    cfg=defaultdict(list)
    for row in out['sensitivity']:cfg[key(row)].append(row)
    for k,rows in cfg.items():
        need(sorted(q['tol'] for q in rows)==sorted((MAIN,) if demo else TOLS),'tolerances')
        main=next(q for q in rows if q['tol']==MAIN)
        same=all(q['side']==main['side'] and q['center']==main['center'] for q in rows)
        shapes=[q for q in out['shape'] if key(q)==k]
        def decide(name):
            if k[0]!=16001:return 'outside'
            if not same or len(shapes)!=4 or any(q['misses'] for q in rows):return 'unresolved'
            return {'above':'positive','below':'negative','mixed':'mixed'}[sign((q[name] for q in shapes),0.)]
        out['resolution'].append(dict(**sub(main),side=main['side'] if same else 'unresolved',cross=main['cross'],
          center=main['center'],peak=main['peak'],rho=main['rho'],rho_min=low(q['rho_min'] for q in rows),
          rho_max=high(q['rho_max'] for q in rows),phase_span=high(q['phase_span'] for q in rows),
          pair_span=high(q['pair_span'] for q in rows),tol_span=span(q['rho'] for q in rows) if not demo else None,
          dip_band=decide('dip_step'),old_notch=decide('notch_depth'),new_notch=decide('fine_depth'),
          shift_status=both(q['shift_status'] for q in rows) if same else 'unresolved',
          fine_status=both(q['fine_status'] for q in rows) if same else 'unresolved',
          prior_status=None if demo else refs()[k]['shift_status'],misses=sum(q['misses'] for q in rows)))
    for x,y in sorted({k[:2] for k in cfg}):
        rows=[r for r in out['resolution'] if r['x']==x and r['y']==y]
        if not demo:need(len(rows)==9,'bridge coverage')
        counts={status:sum(q['shift_status']==status for q in rows) for status in ('above','below','mixed','unresolved')}
        out['bridges'].append(dict(x=x,y=y,cases=len(rows),**counts,
            shift_status=both(r['shift_status'] for r in rows),fine_status=both(r['fine_status'] for r in rows),
            rho_min=low(q['rho_min'] for q in rows),rho_max=high(q['rho_max'] for q in rows),
            old_positive=sum(r['old_notch']=='positive' for r in rows) if x==16001 else None,
            new_positive=sum(r['new_notch']=='positive' for r in rows) if x==16001 else None))
    for k in sorted({key(q)[:3] for q in out['resolution'] if q['x']==16001}):
        rows=sorted((r for r in out['resolution'] if key(r)[:3]==k),key=lambda q:q['n'])
        need([r['n'] for r in rows]==[1024,2048,4096],'arc coverage')
        bits=lambda f:'|'.join(q[f] for q in rows)
        notch='unresolved' if any('unresolved' in (q['old_notch'],q['new_notch']) for q in rows) else (
            'persistent' if all(q['old_notch']==q['new_notch']=='positive' for q in rows) else 'not_persistent')
        out['persistence'].append(dict(x=k[0],y=k[1],model=k[2],old_notch=bits('old_notch'),new_notch=bits('new_notch'),dip_band=bits('dip_band'),notch=notch))

def controls(out):
    s={a['model']:a for a in out['sensitivity']}
    for m in old.CONTROLS:
        q=s[m]
        if m=='symmetric':
            need(q['rho'] is None and q['shift_status']=='unresolved','symmetric null')
            continue
        need(q['side']==('backward' if m in ('mirror','narrow') else 'forward'),'analytic side')
        need(q['shift_status']==('below' if m=='flipped' else 'above'),'analytic shift '+str(q))
    a,b,c=[s[m] for m in ('central','mirror','narrow')]
    need(abs(a['rho']-b['rho'])<1e-9 and abs(c['rho']-b['rho'])<1e-5 and abs(3*c['cross']-b['cross'])<4e-8,'reflection, scale')

def job_id(job):
    _,_,x,y,m,n,tol=job
    return f'{x}_{y}_{m}_{n}_{tol:.0e}'

def disk_cache(folder,stamp,name):
    """Only reuse a complete entry with a matching identity, runtime and payload digest."""
    def fetch(phase,fn):
        p=folder/f'{name}_{phase}.json'
        dg=p.with_suffix('.sha256')
        if p.is_file() and dg.is_file() and v.sha(p)==dg.read_text():
            rec=json.loads(p.read_bytes())
            if (rec['stamp'],rec['name'],rec['phase'])==(stamp,name,phase):
                print(f'V135 REUSE {name} {phase}',flush=True)
                return rec['data']
        print(f'V135 START {name} {phase}',flush=True)
        data=fn()
        tmp=p.with_suffix('.part')
        tmp.write_text(json.dumps(dict(stamp=stamp,name=name,phase=phase,data=data),allow_nan=False,separators=(',',':')))
        tmp.replace(p)
        tmp=dg.with_suffix('.digestpart')
        tmp.write_text(v.sha(p));tmp.replace(dg)
        print(f'V135 DONE {name} {phase}',flush=True)
        return data
    return fetch

def execute(job,folder,stamp):
    name=job_id(job)
    # Probe values depend on all four phases. Reuse only with the same plan inputs.
    cached=disk_cache(folder,stamp,name)
    def fetch(phase,fn):
        if phase=='probe':
            guards=tuple((folder/f'{name}_{p}.sha256').read_text() for p in PH)
            return disk_cache(folder,stamp+''.join(guards),name)(phase,fn)
        return cached(phase,fn)
    out=analyze(job,fetch)
    gc.collect()
    return out

def main():
    parser=argparse.ArgumentParser(description=TITLE)
    parser.add_argument('--out-dir',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--cache',type=Path,default=Path('.v135-cache'))
    parser.add_argument('--self-test',action='store_true')
    a=parser.parse_args()
    need(1<=a.workers<=64 and not a.out_dir.exists(),'check worker count or output directory')
    old.solver_controls()
    check_grids()
    out=defaultdict(list)
    demo=a.self_test
    if demo:
        for m in old.CONTROLS:merge(out,analyze((None,None,1,2,m,0,MAIN),lambda p,f:f()))
        controls(out)
    else:
        L,M=load()
        stamp=json.dumps([v.sha(R/'SOURCE_SHA256.txt'),sys.version,platform.machine(),platform.system(),platform.libc_ver(),PROTOCOL])
        folder=a.cache/hashlib.sha256(stamp.encode()).hexdigest()[:16]
        folder.mkdir(parents=True,exist_ok=True)
        jobs=[(L,A,x,y,m,n,tol) for tol in TOLS for n in v.D['grids'] for x,y in reversed(v.D['bridges']) for m,A in M.items()]
        need(len(set(map(job_id,jobs)))==len(jobs)==54,'jobs')
        print(f'V135 JOBS {len(jobs)} WORKERS {a.workers} CACHE {folder}',flush=True)
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            tasks={pool.submit(execute,j,folder,stamp):job_id(j) for j in jobs}
            for i,future in enumerate(as_completed(tasks),1):
                group=future.result()
                merge(out,group)
                q=group['sensitivity'][0]
                print(f"V135 PROGRESS {i} / {len(jobs)} {tasks[future]} {q['shift_status']} {q['fine_status']} misses {q['misses']}",flush=True)
        for t in out.values():t.sort(key=ident)
    need(len(out['paired'])==(5 if demo else 54)*702,'sample count')
    rollup(out,demo)
    from report135 import save
    save(out,a.out_dir,demo,1 if demo else a.workers)
    print('V135 COMPLETE',a.out_dir,flush=True)
if __name__=='__main__':main()
