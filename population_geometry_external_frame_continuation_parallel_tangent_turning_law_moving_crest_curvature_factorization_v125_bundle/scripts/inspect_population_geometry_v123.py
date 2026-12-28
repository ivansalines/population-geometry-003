#!/usr/bin/env python3
"""Signed crest transport and factor-resolved mixed zeros."""
import sys,math,csv,json
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import inspect_population_geometry_v122 as h
from inspect_population_geometry_v122 import v,need,dot,cross,R
def split(pair,f,sg):
    a,b=pair;d,e,g=[a[i]-b[i] for i in range(3)]
    p,q,r=[(1-f)*a[i]+f*b[i] for i in (1,2,3)]
    u,w,j,*_=h.normjet(p,q,r)
    rot=-sg*cross(j,d);mix=-2*sg*cross(w,e);acc=-sg*cross(u,g)
    omega=cross(u,w);slip=dot(u,e)
    alt=(abs(a[1])**2-abs(b[1])**2+(1-2*f)*abs(e)**2)/(2*abs(p))
    err=abs(mix-2*sg*omega*slip)
    need(err<1e-10 and abs(alt-slip)<1e-10,'factor identity')
    return rot,mix,acc,omega,slip,err,abs(alt-slip)
def refine(pair,f,sg,l,r):
    s=(l+r)/2
    for _ in range(44):
        z,d,c=h.profile(pair(s),f)
        if abs(d)<2e-13:break
        if d*sg>0:l=s
        else:r=s
        t=s-d/c if c else l
        s=t if l<t<r else (l+r)/2
    need(abs(d)<1e-9 and sg*z>0 and sg*c<0,'stationary refinement')
    return s,z,-sg*c,abs(d)
def locate(fn,l,r):
    a=fn(l);b=fn(r)
    need(a*b<=0,'bad sign bracket')
    if a==0:return l,l
    if b==0:return r,r
    for _ in range(24):
        m=(l+r)/2;c=fn(m)
        if c==0:return m,m
        if a*c>0:l=m;a=c
        else:r=m
    return l,r
def fixture(i):
    def curve(t):
        k=2*math.pi
        return tuple(complex(.2+.3*t if j==0 else .3 if j==1 else 0,
            (.65+.18*t if j==0 else .18 if j==1 else 0)+(i*.012+.003)*k**j*math.sin(k*t+j*math.pi/2)) for j in range(4))
    return curve
def run(job):
    L,A,x,y,m,demo=job
    out=defaultdict(list);S=32 if demo else 128
    grids=[32,64,128] if demo else v.D['grids']
    old={} if demo else {(int(r['n']),float(r['frame'])):r for r in v.read(R/'inputs','crests') if int(r['x'])==x and r['model']==m}
    funcs=[lru_cache(maxsize=24000)(fixture(2*i-1) if demo else h.law(L,A,x,y,k,[1.,0.])) for i,k in enumerate(('CF','EF'))]
    for n in grids:
        tag=dict(x=x,y=y,model=m,n=n)
        arcs=[h.Arc(fn,n) for fn in funcs]
        @lru_cache(maxsize=25000)
        def pair(s):return tuple(q.at(s) for q in arcs)
        samples=[pair(i/n) for i in range(n+1)]
        @lru_cache(maxsize=None)
        def crest(f,sg):
            values=[h.profile(q,f) for q in samples]
            br=[i for i in range(n) if sg*values[i][1]>0>=sg*values[i+1][1] and max(sg*values[i][0],sg*values[i+1][0])>0]
            need(br,'missing extremum')
            s,z,k,res=max((refine(pair,f,sg,i/n,(i+1)/n) for i in br),key=lambda q:sg*q[1])
            a,b,c,w,t,err,te=split(pair(s),f,sg)
            need(abs(a+b+c-k)<1e-10,'closure')
            return dict(**tag,frame=f,sign=sg,position=s,height=z,curvature=k,count=len(br),rotation=a,mixed=b,relative=c,
                        omega=w,slip=t,mixed_pct=100*b/k,offset_ratio=-b/a if abs(a)>1e-12 else None,
                        orientation='uncertain' if min(abs(a),abs(b))<=1e-12 else 'opposes' if a*b<0 else 'reinforces',closure=abs(a+b+c-k),
                        factor_error=err,slip_error=te,stationarity=res)
        for i in range(S+1):
            f=i/S
            p,b=[crest(f,sg) for sg in (1,-1)]
            out['components'].extend([p,b])
            if i%(S//16)==0:
                if demo:
                    def N(s):return h.profile(pair(s),f)[0]
                    vals=[]
                    for j in range(-50,51):
                        d=j*.02/50;u=N(b['position']+d)/b['height']
                        vals.append([u-N(p['position']+d)/p['height'],u-N(p['position']-d)/p['height'],u-1])
                    a1,a2,a3=[math.sqrt(sum(t*t for t in col)/101) for col in zip(*vals)]
                    margin=min(a1,a3)-a2;delta=None
                else:
                    ref=old[n,f];margin=float(ref['margin'])
                    delta=max(abs(q[k]-float(ref[key])) for q,keys in [(p,['position','height','curvature']),(b,['negative_at','negative_height','negative_curvature'])] for k,key in zip(['position','height','curvature'],keys))
                    need(delta<1e-8,'v122 replay')
                out['affinity'].append(dict(**tag,frame=f,margin=margin,positive_pct=p['mixed_pct'],negative_pct=b['mixed_pct'],opposite=int(p['mixed']*b['mixed']<0),replay_error=delta))
        for sg in (1,-1):
            seq=[crest(i/S,sg) for i in range(S+1)]
            closest=min(seq,key=lambda r:abs(r['mixed']))
            roots=[]
            for key in ('omega','slip'):
                for i,(a,b) in enumerate(zip(seq,seq[1:])):
                    if a[key]*b[key]>0 or (b[key]==0 and i<S-1):continue
                    if a[key]==b[key]==0:continue
                    l,r=a['frame'],b['frame']
                    if a['count']!=1 or b['count']!=1 or abs(a['position']-b['position'])>.02:
                        out['warnings'].append(dict(**tag,sign=sg,factor=key,left=l,right=r));continue
                    def val(f):
                        q=crest(f,sg)
                        need(q['count']==1 and abs(q['position']-a['position'])<.02,'branch discontinuity')
                        return q[key]
                    lo,hi=locate(val,l,r);f=(lo+hi)/2;q=crest(f,sg)
                    dl=max(0,f-1e-5);dr=min(1,f+1e-5)
                    ml=crest(dl,sg)['mixed'];mr=crest(dr,sg)['mixed']
                    roots.append(dict(**tag,sign=sg,factor=key,left=lo,right=hi,frame=f,position=q['position'],omega=q['omega'],slip=q['slip'],mixed=q['mixed'],
                        slope=(mr-ml)/(dr-dl),crossing=int(ml*mr<0 and min(abs(ml),abs(mr))>1e-12),mixed_left=ml,mixed_right=mr,grid_delta=None))
            out['zeros'].extend(roots)
            out['frontier'].append(dict(**tag,sign=sg,cf=seq[0]['mixed'],mid=seq[S//2]['mixed'],ef=seq[-1]['mixed'],nearest_frame=closest['frame'],nearest_mixed=closest['mixed'],
                factor_roots=len(roots),opposing=sum(q['orientation']=='opposes' for q in seq),reinforcing=sum(q['orientation']=='reinforces' for q in seq),max_count=max(q['count'] for q in seq)))
        print('V123',x,m,'panels',n,flush=True)
    for r in out['zeros']:
        def similar(a,n):return [b for b in out['zeros'] if b['n']==n and b['factor']==a['factor'] and b['sign']==a['sign'] and abs(b['frame']-a['frame'])<.02]
        cand=similar(r,r['n']//2)
        if len(cand)==1 and len(similar(cand[0],r['n']))==1:r['grid_delta']=abs(r['frame']-cand[0]['frame'])
    return out
def main():
    demo='--self-test' in sys.argv;dest=Path(sys.argv[sys.argv.index('--out-dir')+1])
    h.controls()
    l,r=locate(lambda f:f-.873,0,1);need(l<=.873<=r,'zero control')
    if demo:jobs=[(None,None,1,2,'demo',True)]
    else:
        L,M=v.load()
        need(v.sha(R/'inputs/crests.csv')==next(line.split()[0] for line in (R/'inputs/output_sha256.txt').read_text().splitlines() if line.endswith('./crests.csv')),'v122 hash')
        jobs=[(L,A,x,y,m,False) for x,y in v.D['bridges'] for m,A in M.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for chunk in pool.map(run,jobs):
            for k,rows in chunk.items():out[k].extend(rows)
    need(len(out['affinity'])==51*len(jobs),'paired frames')
    if demo:need(len(out['zeros'])==6 and all(q['crossing'] and .369<q['frame']<.370 for q in out['zeros']),'fixture crossings')
    from report123 import save
    save(out,dest,demo)
    print('V123 COMPLETE',dest)
if __name__=='__main__':main()
