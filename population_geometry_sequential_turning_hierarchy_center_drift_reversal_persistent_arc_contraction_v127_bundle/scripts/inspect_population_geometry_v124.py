#!/usr/bin/env python3
"""Stationary signed height, projection degeneracy and tangent alignment."""
import csv,math,sys
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from inspect_population_geometry_v123 import h,v,need,R,cross,dot,fixture,refine
def geometry(Q,f):
    a,b=Q
    d,e,g=[a[i]-b[i] for i in range(3)]
    p,q,r=[(1-f)*a[i]+f*b[i] for i in (1,2,3)]
    u,w,j,l,ls,_=h.normjet(p,q,r)
    N,Ns,Nss=h.profile(Q,f)
    need(abs(Nss)>1e-10,'singular stationary branch')
    P=dot(u,d);Ps=dot(w,d)+dot(u,e)
    omega=cross(u,w);alpha=-cross(u,e)/l
    alpha_s=-(cross(w,e)+cross(u,g)+alpha*ls)/l
    alpha_f=2*alpha*dot(u,e)/l
    Nf=-alpha*P;Nff=-alpha_f*P-alpha**2*N
    Nsf=-alpha_s*P-alpha*Ps
    drift=-Nsf/Nss
    Hff=Nff+Nsf*drift
    omega_path=alpha_s+cross(u,j)*drift
    factor=P*P/l
    rhs=omega*factor
    return dict(height=N,stationarity=abs(Ns),Nss=Nss,projection=P,speed=l,omega=omega,alpha=alpha,
                factor=factor,direct=Nf,predicted=rhs,residual=abs(Nf-rhs),
                drift=drift,fixed_second=Nff,motion_second=Nsf*drift,Hff=Hff,
                omega_path=omega_path,zero_second=omega_path*factor,
                tangent_det=cross(a[1],b[1]))
def bisect(fn,a,b):
    x=fn(a);y=fn(b);need(x*y<=0,'sign bracket')
    if x==0:return a
    if y==0:return b
    for _ in range(32):
        m=(a+b)/2;z=fn(m)
        if z==0:return m
        if x*z<0:b=m
        else:a=m;x=z
    return (a+b)/2
def brackets(vals):
    for i,(l,r) in enumerate(zip(vals,vals[1:])):
        if l*r<0 or l==0 or (r==0 and i==len(vals)-2):yield i
def alignments(pair,n,tag):
    def det(s):
        a,b=pair(s);return cross(a[1],b[1])
    vals=[det(i/n) for i in range(n+1)]
    for i in brackets(vals):
        s=bisect(det,i/n,(i+1)/n)
        a,b=pair(s);t=a[1]/abs(a[1]);d=a[0]-b[0]
        ca=cross(t,a[2]);cb=cross(t,b[2])
        along=dot(a[1],b[1])>0
        f=ca/(ca-cb) if along and abs(ca-cb)>1e-12 else None
        P=dot(t,d);N=cross(t,d)
        inside=f is not None and 0<=f<=1
        yield dict(**tag,position=s,sign=1 if N>0 else -1,height=N,projection=P,
                   tangent_det=det(s),codirected=int(along),ca=ca,cb=cb,frame=f,
                   inside=int(inside),stationarity=abs(h.profile((a,b),f)[1]) if inside else None,
                   degeneracy=int(along and abs(P)<=1e-9))
def fd(vals,step):
    a,b,c,d,e=vals
    return (a-8*b+8*d-e)/(12*step),(-a+16*b-30*c+16*d-e)/(12*step*step)
def probe_extrema(seq,S,fetch,tag,out):
    heights=[r['height'] for r in seq];df=1/S
    for i in range(2,S-1):
        a,b=fd(heights[i-2:i+3],df);r=seq[i]
        out['differences'].append(dict(**tag,frame=i/S,first=a,second=b,first_error=abs(a-r['direct']),second_error=abs(b-r['Hff'])))
    # Locate sampled height turns using H alone, never using omega to choose a center.
    for i in range(2,S-1):
        a,b,c=heights[i-1:i+2]
        if (b-a)*(c-b)>=0:continue
        slope,second=fd(heights[i-2:i+3],df)
        f=i/S
        for iteration in range(3):
            step=df/(2**iteration)
            if iteration:slope,second=fd([fetch(f+j*step)['height'] for j in range(-2,3)],step)
            if abs(second)<1e-12:break
            candidate=f-slope/second
            if abs(candidate-i/S)>df:break
            out['turns'].append(dict(**tag,seed=i/S,step=step,frame=candidate,second=second,kind='min' if second>0 else 'max'))
            f=candidate
def run(job):
    L,A,x,y,m,demo=job
    out=defaultdict(list);S=32 if demo else 128
    grids=[32,64,128] if demo else v.D['grids']
    old={} if demo else {(int(r['n']),int(r['sign']),float(r['frame'])):r for r in v.read(R/'inputs','components') if int(r['x'])==x and r['model']==m}
    prior=[] if demo else [r for r in v.read(R/'inputs','zeros') if int(r['x'])==x and r['model']==m and r['factor']=='omega']
    funcs=[lru_cache(maxsize=24000)(fixture(2*i-1) if demo else h.law(L,A,x,y,k,[1.,0.])) for i,k in enumerate(('CF','EF'))]
    for n in grids:
        tag=dict(x=x,y=y,model=m,n=n)
        arcs=[h.Arc(fn,n) for fn in funcs]
        @lru_cache(maxsize=32000)
        def pair(s):return tuple(q.at(s) for q in arcs)
        samples=[pair(i/n) for i in range(n+1)]
        align=list(alignments(pair,n,tag))
        out['alignment'].extend(align)
        for sg in (1,-1):
            t=dict(**tag,sign=sg)
            @lru_cache(maxsize=None)
            def fetch(f):
                need(0<=f<=1,'frame domain')
                if (n,sg,f) in old:
                    ref=old[n,sg,f];s=float(ref['position'])
                    need(ref['count']=='1','nonunique v123 branch')
                    r=geometry(pair(s),f)
                    replay=max(abs(r[k]-float(ref[k])) for k in ('height','omega'))
                    replay=max(replay,abs(-sg*r['Nss']-float(ref['curvature'])))
                    need(replay<1e-8,'v123 replay')
                else:
                    vals=[h.profile(q,f) for q in samples]
                    br=[i for i in range(n) if sg*vals[i][1]>0>=sg*vals[i+1][1] and max(sg*vals[i][0],sg*vals[i+1][0])>0]
                    need(len(br)==1,'ambiguous extremum')
                    i=br[0];s=refine(pair,f,sg,i/n,(i+1)/n)[0]
                    r=geometry(pair(s),f);replay=None
                need(r['stationarity']<1e-9 and -sg*r['Nss']>0 and sg*r['height']>0,'crest check')
                return dict(**t,frame=f,position=s,**r,replay=replay)
            seq=[fetch(i/S) for i in range(S+1)];out['law'].extend(seq)
            probe_extrema(seq,S,fetch,t,out)
            for key in ('omega','projection','direct'):
                for i in brackets([r[key] for r in seq]):
                    need(abs(seq[i]['position']-seq[i+1]['position'])<.02,'branch jump')
                    f=bisect(lambda z:fetch(z)[key],i/S,(i+1)/S);r=fetch(f)
                    need(abs(r['position']-seq[i]['position'])<.02,'off-grid jump')
                    row=dict(**t,factor=key,frame=f,position=r['position'],height=r['height'],projection=r['projection'],omega=r['omega'],direct=r['direct'],Hff=r['Hff'],zero_second=r['zero_second'],tangent_det=r['tangent_det'])
                    if key=='omega':
                        def delta(values):return f-values[0] if len(values)==1 else None
                        row['alignment_gap']=delta([q['frame'] for q in align if q['sign']==sg and q['inside'] and abs(q['position']-r['position'])<.01])
                        row['legacy_gap']=delta([float(q['frame']) for q in prior if int(q['sign'])==sg and int(q['n'])==n and abs(float(q['frame'])-f)<.01])
                        row['height_gap']=delta([q['frame'] for q in out['turns'] if q['sign']==sg and q['n']==n and q['step']==1/(4*S) and abs(q['frame']-f)<1/S])
                    out['events'].append(row)
            j=min(range(S+1),key=lambda j:abs(seq[j]['projection']))
            out['bounds'].append(dict(**t,min_projection=seq[j]['projection'],nearest_frame=j/S,min_factor=min(r['factor'] for r in seq),
                max_residual=max(r['residual'] for r in seq),min_speed=min(r['speed'] for r in seq),min_abs_Nss=min(abs(r['Nss']) for r in seq)))
        print('V124',x,m,'panels',n,flush=True)
    return out
def controls():
    h.controls()
    # Parallel unit tangents with perpendicular separation at a stationary point.
    # Both local jets have unit speed and different signed curvatures.
    def circle_jet(y,k):return (1j*y,1+0j,1j*k,-k*k+0j)
    q=circle_jet(.1,.2),circle_jet(0.,.6)
    for i in range(129):
        r=geometry(q,i/128)
        need(r['projection']==r['direct']==r['stationarity']==r['Hff']==0 and r['Nss']<0 and r['omega']>0,'persistent degeneracy')
def main():
    demo='--self-test' in sys.argv;dest=Path(sys.argv[sys.argv.index('--out-dir')+1])
    controls()
    if demo:jobs=[(None,None,1,2,'demo',True)]
    else:
        L,M=v.load()
        for name in ('components.csv','zeros.csv'):
            need(v.sha(R/'inputs'/name)==next(line.split()[0] for line in (R/'inputs/output_sha256.txt').read_text().splitlines() if line.endswith('./'+name)),'v123 manifest')
        jobs=[(L,A,x,y,m,False) for x,y in v.D['bridges'] for m,A in M.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for chunk in pool.map(run,jobs):
            for k,rows in chunk.items():out[k].extend(rows)
    need(len(out['law'])==(198 if demo else 6966),'frame count')
    if demo:
        events=[q for q in out['events'] if q['factor']=='omega']
        need(len(events)==6 and all(abs(q['alignment_gap'])<1e-8 and q['Hff']*q['sign']>0 and abs(q['Hff']-q['zero_second'])<1e-12 for q in events),'turning control')
    from report124 import save
    save(out,dest,demo)
    print('V124 COMPLETE',dest)
if __name__=='__main__':main()
