#!/usr/bin/env python3
"""Paired extrema on the extended reference interval."""
import sys
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import inspect_population_geometry_v124 as prev
from inspect_population_geometry_v124 import h,v,need,R,refine,geometry
lo,hi=-.75,1.75
def state(s,g):
    return [s,g['height'],g['drift'],g['direct'],g['Hff'],g['fixed_second'],g['motion_second']]
def pair_row(tag,f,p,b):
    s,H,u,a,k,F,M=p
    t,B,w,c,j,E,Q=b
    return dict(**tag,frame=f,sp=s,sm=t,hp=H,hm=B,up=u,um=w,vp=a,vm=c,kp=k,km=j,
        G=s-t,W=H-B,G1=u-w,W1=a-c,W2=k-j,Cs=(s+t)/2,Ch=(H+B)/2,Cs1=(u+w)/2,Ch1=(a+c)/2,
        fixed=F-E,motion=M-Q,plane_slope=(a-c)/(u-w) if abs(u-w)>1e-12 else None)
def toy(f):
    a,b=.91,-.44
    return ([.82-.026*f-.0006*f*f,.021+.00045*(f-a)**2,-.026-.0012*f,.0009*(f-a),.0009,0.,.0009],
            [.22-.009*f,-.018-.00024*(f-b)**2,-.009,-.00048*(f-b),-.00048,0.,-.00048])
def analyze(tag,seq,fetch,turns,out):
    step=seq[1]['frame']-seq[0]['frame']
    out['paired'].extend(seq)
    fits=[]
    for i in range(2,len(seq)-2):
        a,b,c=seq[i-1:i+2]
        if not a['W']>b['W']<=c['W']:continue
        seed=f=b['frame']
        for level in range(3):
            d=step/2**level
            slope,k=prev.fd([fetch(f+j*d)['W'] for j in range(-2,3)],d)
            if k<=1e-13:break
            f-=slope/k
            if abs(f-seed)>step:break
            out['height_fits'].append(dict(**tag,seed=seed,step=d,estimate=f,W2_fd=k))
            if level==2:fits.append(f)
    ev=[]
    for i in prev.brackets([q['W1'] for q in seq]):
        left,right=seq[i]['frame'],seq[i+1]['frame']
        f=prev.bisect(lambda u:fetch(u)['W1'],left,right)
        q=fetch(f);k=q['W2'];g=q['G1']

        ok=abs(g)>1e-12
        candidates=[u for u in fits if abs(u-f)<step]
        ev.append(dict(**q,left=left,right=right,kind='minimum' if k>0 else 'maximum' if k<0 else 'flat',
            negative_turn=turns[-1],positive_turn=turns[1],between=int(turns[-1]<f<turns[1]),
            inside=int(0<=f<=1),height_gap=f-candidates[0] if len(candidates)==1 and k>0 else None,
            plane_second=k/(g*g) if ok else None,grid_delta=None,motion_share=(k-q['fixed'])/k if k else None))
        for d in (step*2,step,step/2):
            if f-2*d<lo or f+2*d>hi:continue
            local=[fetch(f+j*d) for j in range(-2,3)]
            slope,second=prev.fd([u['W'] for u in local],d);drift,g2=prev.fd([u['G'] for u in local],d)
            plus=prev.fd([u['hp'] for u in local],d)[0];minus=prev.fd([u['hm'] for u in local],d)[0]
            out['checks'].append(dict(**tag,frame=f,step=d,W1_fd=slope,W2_fd=second,G1_fd=drift,vp_fd=plus,vm_fd=minus,
                W2_error=abs(k-second),G1_error=abs(g-drift),plane_fd=(second*drift-slope*g2)/drift**3 if abs(drift)>1e-12 else None))
    out['turns'].extend(ev)
    out['coverage'].append(dict(**tag,samples=len(seq),max_G1=max(q['G1'] for q in seq),min_G=min(q['G'] for q in seq),
        min_W2=min(q['W2'] for q in seq),min_W=min(q['W'] for q in seq),
        noncontracting=sum(q['G1']>=0 for q in seq),nonconvex=sum(q['W2']<=0 for q in seq),
        nondecreasing_steps=sum(a['G']<=b['G'] for a,b in zip(seq,seq[1:])),
        reversals=len(ev),reopening_while_contracting=sum(q['G1']<0<q['W1'] for q in seq),
        stationary_height_center=sum(abs(q['Ch1'])<1e-12 for q in seq)))
def run(job):
    L,A,x,y,m,demo=job
    out=defaultdict(list);S=64 if demo else 256
    grids=[32,64,128] if demo else v.D['grids']
    if not demo:
        def rows(k):return [r for r in v.read(R/'inputs',k) if int(r['x'])==x and r['model']==m]
        old={(int(r['n']),int(r['sign']),float(r['frame'])):r for r in rows('path')}
        events=rows('events')
        funcs=[lru_cache(maxsize=24000)(h.law(L,A,x,y,k,[1.,0.])) for k in ('CF','EF')]
    for n in grids:
        tag=dict(x=x,y=y,model=m,n=n);err=[];guards=[]
        if not demo:
            arcs=[h.Arc(fn,n) for fn in funcs]
            @lru_cache(maxsize=32000)
            def pair(s):return tuple(q.at(s) for q in arcs)
            turns={int(q['sign']):float(q['frame']) for q in events if int(q['n'])==n}
            need(len(events)==2*len(grids) and set(turns)=={-1,1},'parent turning points')
        else:turns={-1:-.44,1:.91}
        @lru_cache(maxsize=None)
        def fetch(f):
            need(lo<=f<=hi,'frame domain')
            if demo:return pair_row(tag,f,*toy(f))
            states=[]
            anchor=round(128*f)/128
            for sg in (1,-1):
                parent=old[n,sg,anchor]
                need(parent['count']==parent['rank']=='1','parent branch')
                s0=float(parent['position']);hint=s0+(f-anchor)*float(parent['drift'])
                a,b=max(0.,hint-.001),min(1.,hint+.001)
                need(sg*h.profile(pair(a),f)[1]>0>sg*h.profile(pair(b),f)[1],'local bracket')
                s,z,k,res=refine(pair,f,sg,a,b)
                g=geometry(pair(s),f)
                need(abs(s-s0)<.001 and g['speed']>1e-9 and k>1e-8 and res<1e-9,'continuation guard')
                states.append(state(s,g))
                guards.append((abs(s-hint),res,g['speed'],k,abs(g['residual'])))
                if anchor==f:
                    e=max(abs(u-float(parent[key])) for key,u in zip(('position','height','drift','Hf','Hff','fixed','motion'),states[-1]))
                    need(e<1e-8,'v125 mismatch');err.append(e)
            return pair_row(tag,f,*states)
        seq=[fetch(i/S) for i in range(-3*S//4,7*S//4+1)]
        analyze(tag,seq,fetch,turns,out)
        if not demo:
            need(len(err)==642,'replay count')
            out['guards'].append(dict(**tag,rows=len(err),max_replay=max(err),max_prediction=max(q[0] for q in guards),
                max_stationarity=max(q[1] for q in guards),min_speed=min(q[2] for q in guards),min_curvature=min(q[3] for q in guards),max_law=max(q[4] for q in guards)))
        print('V126',x,m,'panels',n,flush=True)
    for r in out['turns']:
        matches=[q for q in out['turns'] if q['n']==r['n']//2 and q['kind']==r['kind'] and abs(q['frame']-r['frame'])<.01]
        if len(matches)==1:r['grid_delta']=abs(r['frame']-matches[0]['frame'])
    return out
def main():
    demo='--self-test' in sys.argv;dest=Path(sys.argv[sys.argv.index('--out-dir')+1])
    prev.controls()
    if demo:jobs=[(None,None,1,2,'demo',True)]
    else:
        L,M=v.load()
        for name in ('path.csv','events.csv'):
            need(v.sha(R/'inputs'/name)==next(line.split()[0] for line in (R/'inputs/output_sha256.txt').read_text().splitlines() if line.endswith('./'+name)),'v125 checksum')
        jobs=[(L,A,x,y,m,False) for x,y in v.D['bridges'] for m,A in M.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for chunk in pool.map(run,jobs):
            for k,rows in chunk.items():out[k].extend(rows)
    if demo:
        truth=(.0009*.91-.00048*.44)/.00138
        need(len(out['turns'])==3 and all(abs(q['frame']-truth)<1e-10 and q['G1']<0 and q['between'] and abs(q['height_gap'])<1e-7 for q in out['turns']),'known quadratic minimum')
    from report126 import save
    save(out,dest,demo)
    print('V126 COMPLETE',dest)
if __name__=='__main__':main()
