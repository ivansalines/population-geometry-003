#!/usr/bin/env python3
"""Signed velocity-plane transport. Launch with scripts/run_verified.sh."""
import argparse, json, math
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from inspect_population_geometry_v127 import (LOW,HIGH,h,v,R,prev,solve,regularity,checkpoint,pair_row,need,FIELDS)

D=180/math.pi
CURVES={'kp':'vp','km':'vm','W2':'W1','Ch2':'Ch1'}
RAYS={'vm':'trough','W1':'aperture','vp':'peak','Ch1':'center'}
RATIOS=(.25,.5,1.,2.,4.)
CLOCKS=(-.5,0.,.5)
def parent():
    for name in ['path.csv','events.csv','run_report.json']:
        digest=next(q.split()[0] for q in (R/'inputs/output_sha256.txt').read_text().splitlines() if q.endswith('./'+name))
        need(v.sha(R/'inputs'/name)==digest,name)
    need(json.loads((R/'inputs/run_report.json').read_text())['synthetic'] is False,'parent provenance')
    return v.load()

def fixture(f,model):
    z=f-1
    if model=='demo':b=-.16-.4*f+.08*f*f;k=-.4+.16*f;H=-.16*f-.2*f*f+.08*f**3/3
    else:b=-.25-.1*z*z;k=-.2*z;H=-.25*z-.1*z**3/3
    return ([.8-.02*f,.02+.0005*z*z,-.02,.001*z,.001,0.,.001],
        [.21-.006*f,-.02+.001*H,-.006,.001*b,.001*k,0.,.001*k])
def orient(q):
    a,b=q['vp'],q['vm'];u,w=q['kp'],q['km']
    norm=math.hypot(a,b);need(norm>1e-12,'slope direction unresolved')
    det=a*w-b*u
    q.update(speed=norm,det=det,angle=math.atan2(-b,-a)*D,rate=D*det/norm**2,
             signed_k=det/norm**3,Ch2=(u+w)/2)
    return q
def inc(l,r):
    return D*math.atan2(l['vp']*r['vm']-l['vm']*r['vp'],l['vp']*r['vp']+l['vm']*r['vm'])
def transformed(q,r,k):
    # dt/df = g > 0. Components in the new clock are df/dt times the old velocities.
    g=math.exp(k*(q['frame']-1.625))
    a,b=q['vp']/g,r*q['vm']/g
    u,w=(q['kp']-k*q['vp'])/g**2,r*(q['km']-k*q['vm'])/g**2
    return (a*w-b*u)*D/(a*a+b*b),q['det']*r*D/(g*(q['vp']**2+(r*q['vm'])**2))
def changes(values):
    vals=[u for u in values if u!=0]
    return sum(a*b<0 for a,b in zip(vals,vals[1:]))
def analyze(tag,seq,fetch,prior,out):
    step=seq[1]['frame']-seq[0]['frame']
    delta=[inc(p,q) for p,q in zip(seq,seq[1:])]
    need(max(map(abs,delta))<90,'angular alias guard')
    seq[0]['unwrapped']=seq[0]['angle']
    for p,q,d in zip(seq,seq[1:],delta):q['unwrapped']=p['unwrapped']+d
    out['path'].extend(seq)
    for r in RATIOS:
        for k in CLOCKS:
            z=[transformed(q,r,k) for q in seq]
            out['transport'].append(dict(**tag,ratio=r,clock=k,min_rate=min(x for x,y in z),max_rate=max(x for x,y in z),
                max_identity=max(abs(x-y) for x,y in z),disagreements=sum((x>0)!=(p['rate']>0) for (x,y),p in zip(z,seq)),
                **{field+'_changes':changes([q[field]-k*q[s] for q in seq]) for field,s in CURVES.items()}))
    for stride in (4,2,1):
        err=[];ed=[];fd=[];vs=[]
        for i in range(2*stride,len(seq)-2*stride,stride):
            q=seq[i];pts=[seq[i+j*stride] for j in range(-2,3)]
            def dif(k):return prev.fd([p[k] for p in pts],stride*step)
            a,u=dif('hp');b,w=dif('hm')
            need(math.hypot(a,b)>1e-12,'FD speed')
            rate=D*(a*w-b*u)/(a*a+b*b)
            fd.append(rate);err.append(abs(rate-q['rate']))
            ed.append(abs(dif('unwrapped')[0]-q['rate']))
            vs.append(math.hypot(a-q['vp'],b-q['vm']))
        out['checks'].append(dict(**tag,step=step*stride,count=len(fd),min_height_rate=min(fd),nonpositive=sum(r<=0 for r in fd),
            max_height_error=max(err),max_angle_error=max(ed),max_speed_error=max(vs)))
    for field in [*RAYS,*CURVES,'det','G1']:
        for i in prev.brackets([q[field] for q in seq]):
            a,b=seq[i]['frame'],seq[i+1]['frame']
            f=prev.bisect(lambda u:fetch(u)[field],a,b)
            q=fetch(f);d=min(step/8,f-LOW,HIGH-f)
            l,r=fetch(f-d)[field],fetch(f+d)[field]
            sign=1 if l<0<r else -1 if l>0>r else 0
            ref=prior.get(RAYS.get(field));e=dict(**tag,field=field,frame=f,left=a,right=b,direction=sign,
                residual=abs(q[field]),angle=q['angle'],rate=q['rate'],speed=q['speed'],G1=q['G1'],
                parent_delta=None if ref is None else f-ref,grid_delta=None)
            out['events'].append(e)
            if field in CURVES:
                for s in (step*2,step,step/2):
                    if LOW<=f-2*s and f+2*s<=HIGH:
                        pts=[fetch(f+j*s) for j in range(-2,3)]
                        sig=CURVES[field];col={'vp':'hp','vm':'hm','Ch1':'Ch','W1':'W'}[sig]
                        z=prev.fd([p[sig] for p in pts],s)[0]
                        k=prev.fd([p[col] for p in pts],s)[1]
                        m=prev.fd([p[field] for p in pts],s)[0]
                        out['zeros'].append(dict(**tag,field=field,frame=f,step=s,slope_fd=z,height_fd=k,
                            local_slope=m,offset=-k/m if abs(m)>1e-13 else None))
    # A moving axis may introduce a real change in the observed angular direction.
    drifts=[]
    for k in (-2.,2.):
        rates=[]
        for q in seq:
            r=math.exp(k*(q['frame']-1.625))
            rates.append(D*r*(q['det']+k*q['vp']*q['vm'])/(q['vp']**2+(r*q['vm'])**2))
        drifts.append(sum(a<=0 for a in rates))
    out['summary'].append(dict(**tag,samples=len(seq),min_speed=min(p['speed'] for p in seq),min_det=min(p['det'] for p in seq),
        min_rate=min(p['rate'] for p in seq),max_rate=max(p['rate'] for p in seq),min_increment=min(delta),
        nonpositive=sum(p['rate']<=0 for p in seq),back_steps=sum(d<=0 for d in delta),turn=math.fsum(delta),
        min_gap=min(p['G'] for p in seq),max_gap_rate=max(p['G1'] for p in seq),moving_minus=drifts[0],moving_plus=drifts[1]))
def scan(tag,L,A,old,prior,out,demo):
    n=tag['n'];S=64 if demo else 512;diag=[];errors=[];seq=[]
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
        q=pair_row(tag,f,*states);orient(q)
        if not demo and f in old:
            err=max(abs(q[k]-old[f][k]) for k in FIELDS)
            need(err<1e-8,'v127 mismatch');errors.append(err)
        return q
    for i in range(int(LOW*S),int(HIGH*S)+1):
        f=i/S
        try:
            q=fetch(f);seq.append(q)
            if not demo and i%(S//8)==0:out['mesh'].append(dict(**tag,frame=f,**checkpoint(pair,samples,f,q)))
        except Exception as e:raise RuntimeError(f'{tag} at f={f}') from e
    analyze(tag,seq,fetch,prior,out)
    if not demo:
        need(len(errors)==1217,'v127 replay count')
        out['guards'].append(dict(**tag,rows=len(errors),max_replay=max(errors),blend_min=floor,blend_frame=at,
            blend_s=j/n,max_prediction=max(q[0] for q in diag),max_stationarity=max(q[1] for q in diag),
            min_speed=min(q[2] for q in diag),min_curvature=min(q[3] for q in diag),max_law=max(q[4] for q in diag)))

def run(job):
    L,A,x,y,model,demo=job
    out=defaultdict(list);old=defaultdict(dict);prior={}
    if not demo:
        def rows(table):
            return (r for r in v.read(R/'inputs',table) if int(r['x'])==x and int(r['y'])==y and r['model']==model)
        for r in rows('path'):
            old[int(r['n'])][float(r['frame'])]={k:float(r[k]) for k in FIELDS+['frame']}
        for r in rows('events'):
            prior.setdefault(int(r['n']),{})[r['event']]=float(r['frame'])
    for n in ([32,64,128] if demo else v.D['grids']):
        if not demo:need(len(old[n])==1217 and len(prior.get(n,{}))==4,'parent coverage')
        scan(dict(x=x,y=y,model=model,n=n),L,A,old[n],prior.get(n,{}),out,demo)
        print('V128',x,model,'panels',n,flush=True)
    for t in out['events']:
        a=[q for q in out['events'] if 2*q['n']==t['n'] and q['field']==t['field'] and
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
        for s in out['summary']:
            if s['model']=='demo':need(s['min_rate']>0 and s['min_increment']>0,'forward control')
            else:need(s['min_rate']<0<s['max_rate'] and s['back_steps']>0,'reverse control')
        for s in out['transport']:need(s['max_identity']<1e-8 and s['disagreements']==0,'covariance')
        roots=[q for q in out['events'] if q['field']=='det' and q['model']=='control']
        need(len(roots)==6 and all(abs(abs(q['frame']-1)-math.sqrt(2.5))<1e-9 for q in roots),'turn roots')
        need(sum(q['field']=='km' and q['model']=='demo' and abs(q['frame']-2.5)<1e-10 for q in out['events'])==3,'handover')
    from report128 import save
    save(out,args.out_dir,demo)
    print('V128 COMPLETE',args.out_dir)

if __name__=='__main__':main()
