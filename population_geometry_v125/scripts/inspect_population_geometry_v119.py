#!/usr/bin/env python3
"""VM entry point. See README for the timing protocol."""
import argparse,csv,hashlib,heapq,itertools,json,math,platform
from collections import defaultdict,deque
from functools import reduce
from operator import and_
from pathlib import Path
R=Path(__file__).resolve().parents[1]
P=R/'inputs/population_geometry_v118'
CFG=R/'design119.json'
D=json.loads(CFG.read_text())
def need(ok,msg):
    if not ok: raise ValueError(msg)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def read(d,n):
    with (d/(n+'.csv')).open(encoding='utf8',newline='') as f:yield from csv.DictReader(f)
def verify(folder,digest):
    f=folder/'output_sha256.txt'
    need(sha(f)==digest,'manifest identity')
    for line in f.read_text().splitlines():
        h,k=line.split(maxsplit=1);need(sha(folder/k)==h,k)
from continuation import val,isolate,evaluate,bracket
from collections import Counter
V=R/'inputs/population_geometry_v110'
def curve(A,x,y,h,s,t):
    # Polar form evaluated at (l,l), (l,r), (r,r) gives all three Bernstein controls.
    out=[]
    for i,(q,c) in A.items():
        w=(s+t)/2+h.get(i,0)*(s*(1-t)+t*(1-s))/2
        a=(1-w)*bool(i&x)+w*bool(i&y)
        if a:out.append((q,c*a))
    return sorted(out)
def point(model,x,y,h,t):
    A,sign,ref=model;v=curve(A,x,y,h,t,t)
    e,z,f=evaluate(v,sign,ref)
    return v,z,e,f
from concurrent.futures import ProcessPoolExecutor
def load():
    verify(P,D['v118']);verify(V,D['v110'])
    need(not json.loads((P/'run_report.json').read_text())['synthetic'],'synthetic parent')
    L=[''.join(p) for p in itertools.combinations('ABCDEF',2)]
    models={}
    for m in D['models']:
        A={1<<L.index(r['pair']):(float(r['q']),float(r['product'])) for r in read(V,'terms') if (r['case'],r['model'])==('shape4',m)}
        ref=sorted(float(r['p']) for r in read(V,'events') if (r['case'],r['model'])==('shape4',m))
        need(len(A)==len(set(q for q,v in A.values()))==15 and len(ref)==2,'model')
        sign=1 if val(sorted(A.values()),0)[0]>0 else -1
        models[m]=(A,sign,ref)
    return L,models
def align(z):
    n=len(z)-1;cum=[0.]
    for a,b in itertools.pairwise(z):cum.append(cum[-1]+math.dist(a,b))
    need(cum[-1]>0,'zero arclength')
    out=[z[0]];idx=1
    for j in range(1,n):
        q=cum[-1]*j/n
        while cum[idx]<q:idx+=1
        u=(q-cum[idx-1])/(cum[idx]-cum[idx-1])
        out.append(tuple(a+(b-a)*u for a,b in zip(z[idx-1],z[idx])))
    return out+[z[-1]],cum[-1]
def traces(L,A,x,y,n):
    curves=[]
    for k in ('CF','EF'):
        h={1<<L.index('DE'):1,1<<L.index(k):-1}
        points=[point(A,x,y,h,j/n) for j in range(n+1)]
        if any(v[2]<0 for v in points):return None
        curves.append([a[1] for a in points])
    return curves
def toy(n,s):
    a=[];b=[]
    for j in range(n+1):
        t=j/n;u=math.exp(-((t-.59)/.065)**2);v=math.exp(-((t-.905)/.065)**2)
        d=.02*((1.012-.024*s)*v-u)
        if j in (0,n):d=0
        a.append((t,d/2));b.append((t,-d/2))
    return a,b
def geometry(curves,n,mode):
    a,b=[z[::(len(z)-1)//n] for z in curves]
    if mode=='arc':a,b=align(a)[0],align(b)[0]
    rows=[]
    for j,((p,q),(u,v)) in enumerate(zip(a,b)):
        i=max(0,j-1);k=min(n,j+1)
        ax,ay=a[k][0]-a[i][0],a[k][1]-a[i][1]
        bx,by=b[k][0]-b[i][0],b[k][1]-b[i][1]
        dx,dy=ax+bx,ay+by;r=math.hypot(dx,dy)
        need(r>1e-13,'undefined midpoint tangent')
        x=p-u;y=q-v
        rows.append((x,y,ax,ay,bx,by,dx/r,dy/r,(x*dx+y*dy)/r,(y*dx-x*dy)/r))
    return rows
def projection(rows,w):
    z=[];err=0;rot=0
    for x,y,ax,ay,bx,by,u,v,t,h in rows:
        a=(1-w)*ax+w*bx;b=(1-w)*ay+w*by;r=math.hypot(a,b)
        need(r>1e-13,'undefined frame tangent')
        a/=r;b/=r;c=u*a+v*b;s=u*b-v*a
        g=y*a-x*b
        err=max(err,abs(g-(c*h-s*t)),abs((x*a+y*b)-(c*t+s*h)))
        rot=max(rot,abs(math.atan2(s,c)));z.append(g)
    need(err<1e-11,'rotation identity')
    return z,err,rot
def extrema(z,sign):
    n=len(z)-1;peaks=[]
    for j in range(1,n):
        b=sign*z[j]
        if b<=1e-12:continue
        a=sign*z[j-1];c=sign*z[j+1]
        if b>a and b>=c:
            den=a-2*b+c;d=.5*(a-c)/den
            peaks.append(((j+d)/n,sign*(b+.25*(c-a)*d)))
    return sorted(peaks,key=lambda p:-abs(p[1]))
def pick(z,prev):
    row={};tracks={};warnings=[]
    for name,sign in [('neg',-1),('pos',1)]:
        a=extrema(z,sign);row[name+'_count']=len(a)
        if not a:
            warnings.append(name+'_missing');row.update({name:None,name+'_at':None,name+'_rank':None})
            continue
        j=min(range(len(a)),key=lambda i:abs(a[i][0]-prev[name])) if name in prev else 0
        p,v=a[j];tracks[name]=p
        if name in prev and abs(p-prev[name])>D['jump']:warnings.append(name+'_jump')
        if j:warnings.append(name+'_not_largest')
        row.update({name:v,name+'_at':p,name+'_rank':j+1})
    row['balance']=(row['pos']+row['neg'])/(row['pos']-row['neg']) if len(tracks)==2 else None
    row['flag']='+'.join(warnings) or 'ok'
    return row,tracks
def affinity(z,row,tag,out):
    if row['balance'] is None:return
    n=len(z)-1;a=row['neg_at'];b=row['pos_at']
    def at(x):
        f=x*n;j=min(n-1,max(0,int(f)));return z[j]+(f-j)*(z[j+1]-z[j])
    for h in D['halfwidths']:
        use=min(h,.999*min(a,b,1-a,1-b,abs(b-a)/2))
        if use*n<4:continue
        samples=[]
        for j in range(-50,51):
            ds=j*use/50
            p=at(a+ds)/row['neg'];q=at(b+ds)/row['pos'];r=at(b-ds)/row['pos']
            samples.append((p,q,r))
            if tag['frame']==.5 and tag['n']==D['grids'][-1]:
                out['shapes'].append(dict(**tag,width=h,offset=ds,first=p,direct=q,mirror=r))
        rms=lambda seq:math.sqrt(math.fsum(v*v for v in seq)/len(samples))
        flat=rms(p-1 for p,q,r in samples);direct=rms(p-q for p,q,r in samples);mirror=rms(p-r for p,q,r in samples)
        out['affinity'].append(dict(**tag,width=h,used=use,clipped=int(use<h),direct=direct,mirror=mirror,flat=flat,
             beats_both=int(mirror<min(flat,direct)),flag=row['flag']))
def sweep_frames(rows,steps):
    result={};mid=steps//2
    for seq in (range(mid,steps+1),range(mid,-1,-1)):
        prev={}
        for i in seq:
            f=i/steps;z,e,angle=projection(rows,f)
            r,prev=pick(z,prev)
            result[f]=(dict(**r,rotation_error=e,max_angle=angle),z)
    return result
def base(job):
    L,A,x,y,m,old,demo=job
    out=defaultdict(list);N=D['grids'][-1];steps=D['frames']
    curves=toy(N,0) if demo else traces(L,A,x,y,N)
    need(curves,'root replay')
    for n in D['grids']:
        for mode in ('time','arc'):
            frames=sweep_frames(geometry(curves,n,mode),steps)
            if n==2048 and not demo:
                need(max(abs(i-j) for i,j in zip(frames[.5][1],old[mode],strict=True))<1e-9,'v118 profile')
            for f,(r,z) in sorted(frames.items()):
                tag=dict(x=x,y=y,model=m,mode=mode,n=n,frame=f)
                out['crests'].append(dict(**tag,**r))
                if f in (0,.5,1):
                    affinity(z,r,tag,out)
                    if n==N and f==.5:out['profiles'].extend(dict(**tag,position=j/n,normal=v) for j,v in enumerate(z))
            q=[r['balance'] for r,z in frames.values() if r['balance'] is not None]
            flags=sum(r['flag']!='ok' for r,z in frames.values())
            lower=min(q,default=None);upper=max(q,default=None)
            verdict='review' if flags else 'positive' if lower>0 else 'negative' if upper<0 else 'sensitive'
            out['envelope'].append(dict(x=x,y=y,model=m,mode=mode,n=n,lower=lower,upper=upper,flags=flags,verdict=verdict))
    return dict(out)
def mixture(job):
    L,M,x,y,s,demo=job
    N=D['grids'][-1]
    if demo:curves=toy(N,s)
    else:
        a=M['reference'][0];b=M['back'][0]
        A={i:tuple(u+s*(v-u) for u,v in zip(a[i],b[i])) for i in a}
        curves=traces(L,(A,M['reference'][1],M['reference'][2]),x,y,N)
    out={}
    for n in D['grids']:
        if curves:
            for f,(r,z) in sweep_frames(geometry(curves,n,'arc'),D['frames']).items():out[n,f]=r
        else:
            for i in range(D['frames']+1):
                r,_=pick([0.,0.,0.],{});out[n,i/D['frames']]=dict(**r,flag='invalid_roots',rotation_error=None,max_angle=None)
    return out
def run(demo):
    B=[];out=defaultdict(list)
    if demo:
        L=[];M={};x,y=7,56;B=[(L,None,x,y,'toy',{},True)]
    else:
        L,M=load();x,y=D['target'];old=defaultdict(lambda:defaultdict(list))
        for r in read(P,'profiles'):old[int(r['x']),int(r['y']),r['model']][r['mode']].append(float(r['normal']))
        B=[(L,M[m],a,b,m,dict(old[a,b,m]),False) for a,b in D['bridges'] for m in M]
    with ProcessPoolExecutor(max_workers=1 if demo else D['workers']) as pool:
        for j,d in enumerate(pool.map(base,B),1):
            for name,rows in d.items():out[name].extend(rows)
            print('V119 BASE',j,'/',len(B),flush=True)
        samples={}
        def add(vals):
            new=sorted(set(vals)-samples.keys())
            for s,rows in zip(new,pool.map(mixture,[(L,M,x,y,s,demo) for s in new])):
                samples[s]=rows
                if len(samples)%8==0:print('V119 MIX',len(samples),flush=True)
        K=4 if demo else D['mix_steps'];add([j/K for j in range(K+1)])
        def valid(a,b,k):
            u,v=samples[a][k],samples[b][k]
            return u['flag']==v['flag']=='ok' and max(abs(u[p]-v[p]) for p in ('neg_at','pos_at'))<=D['jump']
        def crossings(k):
            return [(a,b) for a,b in itertools.pairwise(sorted(samples)) if valid(a,b,k) and samples[a][k]['balance']*samples[b][k]['balance']<0]
        for _ in range(3 if demo else D['refine']):
            vals={(a+b)/2 for k in samples[0] if k[1] in (0,.5,1) for a,b in crossings(k)}
            if not vals:break
            add(vals)
        for k in samples[0]:
            n,f=k;tag=dict(x=x,y=y,n=n,frame=f)
            for s in sorted(samples):out['mix'].append(dict(**tag,mix=s,**samples[s][k]))
            breaks=sum(not valid(a,b,k) for a,b in itertools.pairwise(sorted(samples)))
            br=crossings(k)+[(s,s) for s in samples if samples[s][k]['flag']=='ok' and samples[s][k]['balance']==0]
            for j,(a,b) in enumerate(sorted(br) or [(None,None)]):
                out['handover'].append(dict(**tag,index=j,found=int(a!=None),left=a,right=b,breaks=breaks))
    if demo:
        need(all(r['found'] and r['left']<=.5<=r['right'] for r in out['handover']),'toy handover')
        need(all(r['neg_at']>.5 and r['pos_at']>.5 for r in out['crests']),'split-free')
        need(any(r['clipped'] for r in out['affinity']),'clipping test')
        r,_=pick([0.,-.9,0.,-1.,0.,1.,0.],{'neg':1/6})
        need(r['neg_rank']==2,'tracking')
    return out
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true');parser.add_argument('--out-dir',type=Path)
    opt=parser.parse_args();demo=opt.self_test
    o=opt.out_dir or Path('population_geometry_v119'+('_selftest' if demo else ''))
    need(not o.exists(),'choose an unused output path')
    out=run(demo);o.mkdir(parents=True)
    for name,rows in out.items():
        with (o/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    from report119 import export
    export(o,out,D,dict(synthetic=demo,python=platform.python_version(),design=sha(CFG),parent=None if demo else D['v118'],workers=1 if demo else D['workers'],rows={k:len(v) for k,v in out.items()}))
    print('V119 COMPLETE',o)
if __name__=='__main__':main()
