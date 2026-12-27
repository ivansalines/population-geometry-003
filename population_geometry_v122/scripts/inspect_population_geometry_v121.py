#!/usr/bin/env python3
"""Shift source and observation meshes independently. See README.md."""
import csv,math,json,platform,sys,statistics as st
from collections import defaultdict,Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from bisect import bisect_right
import inspect_population_geometry_v119 as v
import inspect_population_geometry_v120 as parent
R=v.R
phases=[(0.,0.)]+[(a,b) for h in (.25,.5,.75) for a,b in [(h,0.),(0.,h),(h,h)]]
methods=['linear2','linear4','hermite']
def grid(n,s):
    return [0.]+[(i+s)/n for i in range(1,n)]+[1.]
def slopes(x,y):
    sec=[(b-a)/(d-c) for a,b,c,d in zip(y,y[1:],x,x[1:])]
    return [sec[0]]+[(sec[j-1]*(x[j+1]-x[j])+sec[j]*(x[j]-x[j-1]))/(x[j+1]-x[j-1]) for j in range(1,len(x)-1)]+[sec[-1]]
def sample(x,y,t,cubic):
    m=slopes(x,y) if cubic else None
    z=[];der=[];j=0
    for q in t:
        while j<len(x)-2 and x[j+1]<q:j+=1
        h=x[j+1]-x[j];u=(q-x[j])/h;a=y[j];d=y[j+1]-a
        if cubic:
            b=h*m[j];c=3*d-2*b-h*m[j+1];e=b+h*m[j+1]-2*d
            z.append(a+u*(b+u*(c+u*e)));der.append((b+u*(2*c+3*u*e))/h)
        else:z.append(a+u*d)
    return z,der
def diff(z,t,four):
    n=len(z)-1
    return [(z[j-2]-8*z[j-1]+8*z[j+1]-z[j+2])*n/12 if four and 3<=j<=n-3 else
            (z[min(j+1,n)]-z[max(j-1,0)])/(t[min(j+1,n)]-t[max(j-1,0)]) for j in range(n+1)]
def projector(curves,t,method):
    lines=[]
    for c in curves:
        u=[0.]
        for a,b in zip(c,c[1:]):u.append(u[-1]+math.dist(a,b))
        u=[q/u[-1] for q in u]
        v.need(all(a<b for a,b in zip(u,u[1:])),'stationary arc segment')
        for col in zip(*c):
            y,d=sample(u,col,t,method=='hermite')
            lines.extend([y,d or diff(y,t,method=='linear4')])
    rows=[(a-b,c-d,i,j,k,l) for a,i,c,j,b,k,d,l in zip(*lines)]
    def raw(f):
        g=1-f
        return [(y*(g*i+f*k)-x*(g*j+f*l))/math.hypot(g*i+f*k,g*j+f*l) for x,y,i,j,k,l in rows]
    return raw
def smooth(z,k):
    if not k:return z
    for _ in range(3):
        q=z[k:0:-1]+z+z[-2:-2-k:-1];w=2*k+1
        a=math.fsum(q[:w]);out=[a/w]
        for j in range(w,len(q)):
            a+=q[j]-q[j-w];out.append(a/w)
        z=out
    return z
def peaks(z,t,sgn=1):
    out=[]
    for j in range(1,len(z)-1):
        a,b,c=sgn*z[j-1],sgn*z[j],sgn*z[j+1]
        if b>1e-12 and b>a and b>=c:
            l=t[j]-t[j-1];r=t[j+1]-t[j]
            A=((c-b)/r-(b-a)/l)/(l+r);B=(c-b)/r-A*r
            d=-B/(2*A)
            out.append((t[j]+d,sgn*(b+B*d/2),-2*A,j))
    return sorted(out,key=lambda q:-abs(q[1]))
def depth(z,a,b):
    i,j=sorted([a[3],b[3]])
    return max(0,1-min(z[i:j+1])/min(a[1],b[1]))
def refine(get,t,lo,hi,a,b,c,d):
    for _ in range(10):
        f=(lo+hi)/2;p=peaks(get(f),t)
        u=parent.link([a,b],p);w=parent.link([c,d],p)
        if len(u)!=2 or u!=w or 0 not in u.values():return None
        x,y=p[u[0]],p[u[1]]
        if x[1]>=y[1]:lo,a,b=f,x,y
        else:hi,c,d=f,x,y
    return lo,hi,(a[0]+b[0])/2,abs(a[0]-b[0]),depth(get(lo),a,b),int(b[0]>a[0])*2-1
def mirror(z,t,a,b):
    def at(x):
        j=bisect_right(t,x)-1
        return z[j]+(x-t[j])*(z[j+1]-z[j])/(t[j+1]-t[j])
    h=.02
    if min(a[0],b[0],1-a[0],1-b[0],abs(a[0]-b[0])/2)<h+.000001:return [None]*3
    err=[0.,0.,0.]
    for j in range(-50,51):
        d=h*j/50;p=at(a[0]+d)/a[1]
        for i,q in enumerate([at(b[0]+d)/b[1],at(b[0]-d)/b[1],1]):err[i]+=(p-q)**2
    return [math.sqrt(x/101) for x in err]
def fixture(t):
    def g(s,c):return math.exp(-((s-c)/.046)**2)
    return [[(s,sign*.014*(g(s,.73)-g(s,.27))) for s in t] for sign in (1,-1)]
def run(job):
    L,A,x,y,m,demo=job
    grids=[256,512,1024] if demo else v.D['grids']
    S=16 if demo else 128
    out=defaultdict(list)
    if not demo:
        master=v.traces(L,A,x,y,4*max(grids));v.need(master,'root isolation')
        baseline={(int(r['n']),float(r['frame'])):r for r in v.read(R/'inputs','leaders') if r['model']==m and int(r['x'])==x and r['mode']=='arc'}
        old=[r for r in v.read(R/'inputs','exchanges') if r['model']==m and int(r['x'])==x]
    for n in grids:
        for s,o in phases:
            t=grid(n,o);ts=grid(n,s)
            curves=fixture(ts) if demo else [[c[round(q*4*max(grids))] for q in ts] for c in master]
            for method in methods:
                base=projector(curves,t,method)
                for k in (0,n//256,n//128):
                    tag=dict(x=x,y=y,model=m,n=n,source=s,observer=o,method=method,radius=k/n)
                    replay=not demo and not (k or s or o) and method=='linear2'
                    def get(f):
                        z=base(f)
                        if demo:
                            z=[a*(1+4/n*math.cos(math.pi*(n*q-s)/2+7*f)) if a>0 else a for a,q in zip(z,t)]
                        return smooth(z,k)
                    prev=[];count=0;bad=0;matches=[]
                    for i in range(S+1):
                        f=i/S;z=get(f);p=peaks(z,t)
                        v.need(p,'missing positive peak')
                        if replay:
                            r=baseline[n,f]
                            v.need(abs(float(r['height'])-p[0][1])<1e-9 and abs(float(r['position'])-p[0][0])<1e-7,'v120 leader replay')
                        if i:
                            u=parent.link(prev,p);rev={b:a for a,b in u.items()}
                            if u.get(0)!=0:
                                count+=1
                                res=refine(get,t,(i-1)/S,f,prev[0],prev[rev[0]],p[u[0]],p[0]) if 0 in u and 0 in rev else None
                                if not res:bad+=1
                                lo,hi,center,sep,dep,sign=res or ((i-1)/S,f,None,None,None,None)
                                out['events'].append(dict(**tag,frame=f,left=lo,right=hi,center=center,separation=sep,cells=sep*n if res else None,depth=dep,direction=sign))
                                if replay:matches.append((f,lo))
                        prev=p
                        if i%(S//16)==0:
                            a=peaks(z,t,-1)[0];b=p[0];d,r,c=mirror(z,t,a,b)
                            out['envelope'].append(dict(**tag,frame=f,position=b[0],height=b[1],curvature=b[2],peaks=len(p),negative_at=a[0],direct=d,mirror=r,flat=c,margin=min(d,c)-r if r is not None else None))
                    if replay:
                        ref=[(float(r['frame']),float(r['left'])) for r in old if int(r['n'])==n]
                        v.need(len(ref)==len(matches) and all(a==b and abs(c-d)<2e-5 for (a,c),(b,d) in zip(matches,ref)),'v120 events')
                    out['runs'].append(dict(**tag,changes=count,unresolved=bad))
    return out
def summarize(out):
    groups=defaultdict(list);events=defaultdict(list)
    def key(r):return tuple(r[k] for k in ('x','model','method','radius'))
    for r in out['events']:
        if r['center'] is not None:events[key(r),r['n'],r['source'],r['observer']].append(r)
    for r in out['envelope']:groups[key(r),r['n'],r['frame']].append(r)
    for (q,n,f),rows in groups.items():
        first=rows[0];tag={k:first[k] for k in ('x','y','model','method','radius','n','frame')}
        rec=dict(tag)
        for k in ['position','height','curvature']:
            a=[r[k] for r in rows];rec[k]=st.median(a);rec[k+'_range']=max(a)-min(a)
            rec[k+'_delta']=abs(rec[k]-st.median(r[k] for r in groups[q,n//2,f])) if (q,n//2,f) in groups else None
        a=[r['margin'] for r in rows if r['margin'] is not None]
        rec.update(valid=len(a),wins=sum(x>0 for x in a))
        out['stability'].append(rec)
    def near(e,Q):
        return [r for r in Q if r['direction']==e['direction'] and abs((r['left']+r['right']-e['left']-e['right'])/2)<=1/64 and abs(r['center']-e['center'])<=.005]
    for e in out['events']:
        if e['source'] or e['observer'] or e['center'] is None:continue
        q=key(e);n=e['n'];origin=events[q,n,0,0]
        def mutual(target):
            cand=near(e,target)
            return len(cand)==1 and len(near(cand[0],origin))==1
        counts=[sum(mutual(events[q,n,s,o]) for s,o in phases[1:] if (s>0,o>0)==cond) for cond in [(True,False),(False,True),(True,True)]]
        grids=sorted(set(r['n'] for r in out['runs']))
        out['persistence'].append(dict(**e,source_hits=counts[0],observer_hits=counts[1],joint_hits=counts[2],other_grids=sum(mutual(events[q,h,0,0]) for h in grids if h!=n)))
def control():
    for n in (256,512,1024):
        for o in (0,.25,.5,.75):
            t=grid(n,o)
            def g(f):
                return [(1.2-.4*f)*math.exp(-((s-.64)/.032)**2)+(.79+.4*f)*math.exp(-((s-.94)/.025)**2) for s in t]
            a,b=peaks(g(.49),t);d,c=peaks(g(.54),t)
            r=refine(g,t,.49,.54,a,b,c,d)
            v.need(r and abs((r[0]+r[1])/2-.5125)<.0005,'known exchange')
            ripple=[1-(s-.6)**2+.04/n*math.cos(math.pi*n*s/2) for s in t]
            v.need(len(peaks(ripple,t))>len(peaks(smooth(ripple,n//128),t)),'ripple attenuation')
def main():
    demo='--self-test' in sys.argv;dest=Path(sys.argv[sys.argv.index('--out-dir')+1])
    control()
    if not demo:
        for line in (R/'inputs/output_sha256.txt').read_text().splitlines():
            h,k=line.split(maxsplit=1)
            if k in ('./leaders.csv','./exchanges.csv'):v.need(v.sha(R/'inputs'/k)==h,'v120 checksum')
    if demo:jobs=[(None,None,1,2,'demo',True)]
    else:
        L,M=v.load();jobs=[(L,A,x,y,m,False) for x,y in v.D['bridges'] for m,A in M.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for i,chunk in enumerate(pool.map(run,jobs)):
            for k,rows in chunk.items():out[k].extend(rows)
            print('V121 BRIDGE/MODEL',i+1,'/',len(jobs),flush=True)
    summarize(out)
    if not demo:v.need(sum(r['changes'] for r in out['runs'] if r['source']==r['observer']==r['radius']==0 and r['method']=='linear2')==70,'legacy count')
    from report121 import save
    save(out,dest,demo)
    print('V121 COMPLETE',dest)
if __name__=='__main__':main()
