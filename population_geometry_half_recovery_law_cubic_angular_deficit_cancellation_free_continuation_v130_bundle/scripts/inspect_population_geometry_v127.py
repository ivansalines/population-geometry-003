#!/usr/bin/env python3
"""Population Geometry v127. Run with scripts/run_verified.sh."""
import argparse, json, math
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from inspect_population_geometry_v126 import h,v,R,prev,geometry,refine,state,pair_row,need

LOW,EDGE,HIGH=-.75,1.75,4.
# Event name, derivative, observable, second derivative and expected crossing direction.
EVENTS=[('trough','vm','hm','km',-1),('aperture','W1','W','W2',1),
        ('peak','vp','hp','kp',1),('center','Ch1','Ch','Ch2',1),('gap','G1','G',None,0)]
FIELDS='sp sm hp hm up um vp vm kp km G W G1 W1 W2 Cs Ch Cs1 Ch1'.split()
def parent():
    for name in ['paired.csv','turns.csv','run_report.json']:
        digest=next(q.split()[0] for q in (R/'inputs/output_sha256.txt').read_text().splitlines() if q.endswith('./'+name))
        need(v.sha(R/'inputs'/name)==digest,name)
    need(json.loads((R/'inputs/run_report.json').read_text())['synthetic'] is False,'parent provenance')
    return v.load()

def regularity(Q):
    t=Q[0][1];d=Q[1][1]-t
    f=max(LOW,min(HIGH,-prev.dot(t,d)/abs(d)**2)) if d else 0.
    return abs(t+f*d),f

def fixture(f,model):
    b=.00048 if model=='demo' else .0009
    d=.0035 if model=='control' else -.0006
    return ([.82-.026*f+d*f*f,.021+.00045*(f-.91)**2,-.026+2*d*f,.0009*(f-.91),.0009,0.,.0009],
            [.22-.009*f,-.018-b/2*(f+.44)**2,-.009,-b*(f+.44),-b,0.,-b])

def solve(pair,f,pred):
    states=[];diagnostics=[]
    for sg,hint in zip((1,-1),pred):
        a,b=hint-.001,hint+.001
        need(0<a<b<1,'endpoint guard')
        need(sg*h.profile(pair(a),f)[1]>0>sg*h.profile(pair(b),f)[1],'predictor bracket')
        s,_,k,res=refine(pair,f,sg,a,b)
        g=geometry(pair(s),f)
        need(g['speed']>1e-9 and k>1e-8 and res<1e-9 and g['stationarity']<1e-9,'regular crest')
        states.append(state(s,g))
        diagnostics.append((abs(s-hint),g['stationarity'],g['speed'],k,abs(g['residual'])))
    return states,diagnostics

def checkpoint(pair,samples,f,q):
    # Re-isolate the tracked extrema from a full arc mesh, irrespective of the predictor.
    ds=[h.profile(p,f)[1] for p in samples]
    n=len(ds)-1;counts=[];errors=[]
    for sg,key in [(1,'sp'),(-1,'sm')]:
        found=[]
        for i in range(n):
            if sg*ds[i]>0>=sg*ds[i+1]:
                a=i/n;b=(i+1)/n
                for _ in range(32):
                    m=(a+b)/2
                    if sg*h.profile(pair(m),f)[1]>0:a=m
                    else:b=m
                s=(a+b)/2
                if sg*h.profile(pair(s),f)[0]>0:found.append(s)
        counts.append(len(found))
        matches=[abs(z-q[key]) for z in found if abs(z-q[key])<1e-7]
        need(len(matches)==1,'arc re-identification')
        errors.extend(matches)
    return dict(positive=counts[0],negative=counts[1],arc_error=max(errors))

def analyze(tag,seq,fetch,prior,out):
    step=seq[1]['frame']-seq[0]['frame']
    turns=defaultdict(list)
    for name,slope,col,curv,want in EVENTS:
        for i in prev.brackets([p[slope] for p in seq]):
            a,b=seq[i]['frame'],seq[i+1]['frame']
            f=prev.bisect(lambda f:fetch(f)[slope],a,b)
            q=fetch(f);d=min(step/8,f-LOW,HIGH-f)
            l,r=fetch(f-d)[slope],fetch(f+d)[slope]
            direction=1 if l<0<r else -1 if l>0>r else 0
            ref=prior.get(name)
            event=dict(**q,event=name,left=a,right=b,direction=direction,residual=abs(q[slope]),
                       curvature=q[curv] if curv else None,parent_delta=f-ref if ref is not None else None,
                       grid_delta=None,value_delta=None)
            turns[name].append(event);out['events'].append(event)
            for delta in [step*2,step,step/2]:
                if LOW<=f-2*delta and f+2*delta<=HIGH:
                    points=[fetch(f+j*delta) for j in range(-2,3)]
                    z,k=prev.fd([p[col] for p in points],delta)
                    drift=prev.fd([p['G'] for p in points],delta)[0]
                    out['checks'].append(dict(**tag,event=name,frame=f,step=delta,slope_fd=z,
                        curvature_fd=k,slope_error=abs(z-q[slope]),curvature_error=abs(k-q[curv]) if curv else None,
                        gap_error=abs(drift-q['G1'])))
        # Observable-only seeds on the uniform grid. Refit without an analytic event seed.
        estimates=[]
        for i in range(2,len(seq)-2):
            l,m,r=[p[col] for p in seq[i-1:i+2]]
            if not (l>m<=r or l<m>=r):continue
            seed=f=seq[i]['frame']
            for level in range(3):
                delta=step/(2**level)
                z,k=prev.fd([fetch(f+j*delta)[col] for j in range(-2,3)],delta)
                if abs(k)<1e-13:break
                f-=z/k
                if abs(f-seed)>step:break
                out['fits'].append(dict(**tag,event=name,seed=seed,step=delta,estimate=f,curvature_fd=k))
                if level==2:estimates.append((f,1 if k>0 else -1))
        for t in turns[name]:
            hits=[t['frame']-f for f,d in estimates if abs(f-t['frame'])<step and d==t['direction']]
            if len(hits)==1:t['value_delta']=hits[0]
    def time(name,want):
        a=turns[name]
        if len(a)==1 and a[0]['direction']==want:return a[0]['frame']
    b,w,p,c=[time(name,want) for name,_,_,_,want in EVENTS[:4]]
    complete=None not in (b,w,p,c)
    valid=complete and b<w<p<c
    first=next((q['frame'] for q in seq if q['G1']>=0),None)
    last=next(q for q in seq if q['frame']==EDGE)
    after=[q for q in seq if c is not None and q['frame']>c]
    bad=sum(q['G1']>=0 for q in seq)
    steps=sum(l['G']<=r['G'] for l,r in zip(seq,seq[1:]))
    out['summary'].append(dict(**tag,samples=len(seq),trough=b,aperture=w,peak=p,center=c,
        center_count=len(turns['center']),ordered=int(valid),peak_delay=p-w if None not in (w,p) else None,
        center_delay=c-p if None not in (c,p) else None,edge_forecast=EDGE-last['Ch1']/last['Ch2'] if abs(last['Ch2'])>1e-12 else None,
        both_down=sum(q['W1']>0 and q['vp']<0 and q['vm']<0 for q in seq),
        min_Ch2=min(q['Ch2'] for q in seq),min_W2=min(q['W2'] for q in seq),
        min_G=min(q['G'] for q in seq),max_G1=max(q['G1'] for q in seq),gap_events=len(turns['gap']),
        first_nonnegative=first,noncontracting=bad,nondecreasing=steps,
        after_center=len(after) if c is not None else None,
        post_max_G1=max((q['G1'] for q in after),default=None),
        post_delta_G=seq[-1]['G']-turns['center'][0]['G'] if after else None,
        outer_min_Ch1=min(q['Ch1'] for q in seq if q['frame']>EDGE),
        final_Ch1=seq[-1]['Ch1']))
    out['path'].extend(seq)

def scan(tag,L,A,old,prior,out,demo):
    n=tag['n'];S=64 if demo else 256;diag=[];errors=[];seq=[]
    if not demo:
        funcs=[lru_cache(maxsize=24000)(h.law(L,A,tag['x'],tag['y'],k,[1.,0.])) for k in ('CF','EF')]
        arcs=[h.Arc(fn,n) for fn in funcs]
        @lru_cache(maxsize=36000)
        def pair(s):return tuple(q.at(s) for q in arcs)
        samples=[pair(i/n) for i in range(n+1)]
        floor,at,j=min((*regularity(q),i) for i,q in enumerate(samples))
        need(floor>1e-9,'singular blended tangent')
    @lru_cache(maxsize=None)
    def fetch(f):
        need(LOW<=f<=HIGH,'frame range')
        if demo:states=fixture(f,tag['model'])
        else:
            if f in old:r=old[f]
            elif len(seq)==int((HIGH-LOW)*S)+1:r=seq[round((f-LOW)*S)]
            else:r=seq[-1]
            pred=[r[k]+(f-r['frame'])*r[u] for k,u in [('sp','up'),('sm','um')]]
            states,checks=solve(pair,f,pred);diag.extend(checks)
        q=pair_row(tag,f,*states);q['Ch2']=(q['kp']+q['km'])/2
        if not demo and f in old:
            err=max(abs(q[k]-old[f][k]) for k in FIELDS)
            need(err<1e-8,'v126 mismatch');errors.append(err)
        return q
    for i in range(int(LOW*S),int(HIGH*S)+1):
        f=i/S
        try:
            q=fetch(f);seq.append(q)
            if not demo and i%(S//8)==0:out['mesh'].append(dict(**tag,frame=f,**checkpoint(pair,samples,f,q)))
        except Exception as e:raise RuntimeError(f'{tag} at f={f}') from e
    analyze(tag,seq,fetch,prior,out)
    if not demo:
        need(len(errors)==641,'v126 replay count')
        out['guards'].append(dict(**tag,rows=len(errors),max_replay=max(errors),blend_min=floor,blend_frame=at,
            blend_s=j/n,max_prediction=max(q[0] for q in diag),max_stationarity=max(q[1] for q in diag),
            min_speed=min(q[2] for q in diag),min_curvature=min(q[3] for q in diag),max_law=max(q[4] for q in diag)))

def run(job):
    L,A,x,y,model,demo=job
    out=defaultdict(list);old=defaultdict(dict);prior={}
    if not demo:
        def rows(table):
            return (r for r in v.read(R/'inputs',table) if int(r['x'])==x and int(r['y'])==y and r['model']==model)
        for r in rows('paired'):
            old[int(r['n'])][float(r['frame'])]={k:float(r[k]) for k in FIELDS+['frame']}
        for r in rows('turns'):
            prior[int(r['n'])]=dict(trough=float(r['negative_turn']),aperture=float(r['frame']),peak=float(r['positive_turn']))
    for n in ([32,64,128] if demo else v.D['grids']):
        if not demo:need(len(old[n])==641 and n in prior,'parent coverage')
        scan(dict(x=x,y=y,model=model,n=n),L,A,old[n],prior.get(n,{}),out,demo)
        print('V127',x,model,'panels',n,flush=True)
    for t in out['events']:
        a=[q for q in out['events'] if 2*q['n']==t['n'] and q['event']==t['event'] and
           q['direction']==t['direction'] and abs(q['frame']-t['frame'])<.01]
        if len(a)==1:t['grid_delta']=abs(t['frame']-a[0]['frame'])
    return out

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true')
    parser.add_argument('--out-dir',type=Path,required=True)
    args=parser.parse_args();demo=args.self_test
    prev.controls()
    if demo:jobs=[(None,None,1,2,m,True) for m in ['demo','control']]
    else:
        L,M=parent()
        jobs=[(L,A,x,y,m,False) for x,y in v.D['bridges'] for m,A in M.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for data in pool.map(run,jobs):
            for k,rows in data.items():out[k].extend(rows)
    if demo:
        truth=(.0009*.91+.00048*.44)/(.0009-.00048)
        for r in out['summary']:
            if r['model']=='demo':need(r['ordered'] and abs(r['center']-truth)<1e-10 and r['post_max_G1']<0,'ordered control')
            else:need(r['center_count']==0 and r['gap_events']==1 and r['nondecreasing']>0,'negative control')
        for q in out['events']:
            need(q['value_delta'] is not None and abs(q['value_delta'])<1e-7,'value fit')
            if q['event']=='gap':need(abs(q['frame']-.017/.007)<1e-10,'gap control')
    from report127 import save
    save(out,args.out_dir,demo)
    print('V127 COMPLETE',args.out_dir)

if __name__=='__main__':main()
