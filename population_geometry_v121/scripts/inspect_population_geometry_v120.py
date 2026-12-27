#!/usr/bin/env python3
"""Population Geometry v120. Run through scripts/run_verified.sh."""
import inspect_population_geometry_v119 as v
import math,csv,json,platform,sys
from collections import defaultdict,Counter
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
R=v.R
def link(a,b):
    # Reciprocal nearest positions, no forced assignments.
    def near(p,c):
        d=sorted((abs(p[0]-q[0]),j) for j,q in enumerate(c))
        if not d or d[0][0]>.04 or (len(d)>1 and d[1][0]-d[0][0]<1e-12):return None
        return d[0][1]
    return {i:j for i,p in enumerate(a) if (j:=near(p,b)) is not None and near(b[j],a)==i}
def valley(z,a,b):
    n=len(z)-1
    i,j=sorted(round(p[0]*n) for p in (a,b))
    return max(0,1-min(z[i:j+1])/min(a[1],b[1]))
def localize(get,l,r,a,b,c,d):
    # a,b are the two branches at l, c,d their continuations at r.
    for _ in range(10):
        m=(l+r)/2
        z=get(m);p=v.extrema(z,1)
        u=link([a,b],p);w=link([c,d],p)
        if len(u)!=2 or u!=w or 0 not in u.values():return None
        x,y=p[u[0]],p[u[1]]
        if x[1]>=y[1]:l,a,b=m,x,y
        else:r,c,d=m,x,y
    return l,r,abs(a[0]-b[0]),valley(get(l),a,b)
def score(z,a,b,h):
    n=len(z)-1
    def at(t):
        k=max(0,min(n-1,int(t*n)))
        return z[k]+(t*n-k)*(z[k+1]-z[k])
    e=[0.]*3
    for j in range(-50,51):
        t=h*j/50;p=at(a[0]+t)/a[1]
        for k,q in enumerate((at(b[0]+t)/b[1],at(b[0]-t)/b[1],1)):
            e[k]+=(p-q)**2
    return [math.sqrt(x/101) for x in e]
def synthetic(n,mode,f):
    def g(t,x,s):return math.exp(-((t-x)/s)**2)
    return [0. if j in (0,n) else .02*(-g(t,.24,.055)+(1.2-f*.4)*g(t,.625,.055 if mode=='arc' else .032)+(.79+.4*f)*g(t,.9375,.025)) for j in range(n+1) for t in [j/n]]
def audit(job):
    L,A,x,y,m,demo=job
    out=defaultdict(list)
    grids=[256,512,1024] if demo else v.D['grids']
    S=32 if demo else 128
    if not demo:
        curves=v.traces(L,A,x,y,grids[-1]);v.need(curves,'root replay')
        old={(int(r['n']),r['mode'],float(r['frame'])):r for r in v.read(R/'inputs','v119') if int(r['x'])==x and r['model']==m}
    for n in grids:
        tag=dict(x=x,y=y,model=m,n=n)
        cache={}
        for mode in ('time','arc'):
            if not demo: geo=v.geometry(curves,n,mode)
            def get(f):
                return synthetic(n,mode,f) if demo else v.projection(geo,f)[0]
            prev=[];ids=[];serial=0
            if not demo:
                for f,(r,z) in v.sweep_frames(geo,16).items():
                    o=old[n,mode,f]
                    v.need(o['flag']==r['flag'] and all(abs(float(o[k])-r[k])<1e-8 for k in ('pos_at','neg_at','balance','pos','neg')),'v119 mismatch')
            for i in range(S+1):
                f=i/S;z=get(f);p=v.extrema(z,1);a=v.extrema(z,-1)
                v.need(p and a,'missing signed peak')
                t=dict(**tag,mode=mode,frame=f)
                u=link(prev,p);rev={j:k for k,j in u.items()}
                new=[]
                for j,q in enumerate(p):
                    if j in rev:new.append(ids[rev[j]])
                    else:serial+=1;new.append(serial)
                    out['branches'].append(dict(**t,branch=new[j],rank=j+1,position=q[0],height=q[1],start=int(j not in rev)))
                if i and new[0]!=ids[0]:
                    l=(i-1)/S;res=None;before=after=None
                    if 0 in u and 0 in rev:
                        b=prev[rev[0]];c=p[u[0]]
                        before=abs(prev[0][0]-b[0]);after=abs(c[0]-p[0][0])
                        res=localize(get,l,f,prev[0],b,c,p[0])
                    lo,hi,sep,depth=res or (l,f,None,None)
                    out['exchanges'].append(dict(**t,former=ids[0],successor=new[0],left=lo,right=hi,before=before,after=after,separation=sep,depth=depth,status='bracket' if res else 'unresolved'))
                q=p[0];b=p[1] if len(p)>1 else None
                o=old[n,mode,f] if not demo and i%(S//16)==0 else None
                out['leaders'].append(dict(**t,leader=new[0],count=len(p),position=q[0],height=q[1],gap=(1-b[1]/q[1]) if b else None,cells=n*abs(q[0]-b[0]) if b else None,depth=valley(z,q,b) if b else None,legacy_rank=int(o['pos_rank']) if o else None,legacy_branch=new[int(o['pos_rank'])-1] if o else None))
                if i%(S//16)==0:cache[mode,f]=z,a[0],q
                prev,ids=p,new
        for i in range(17):
            f=i/16;cap=.1
            for mode in ('time','arc'):
                z,a,b=cache[mode,f]
                cap=min(cap,.999*min(a[0],b[0],1-a[0],1-b[0],abs(a[0]-b[0])/2))
            for h in (.01,.02,.05,.1):
                w=min(cap,h)
                for mode in ('time','arc'):
                    z,a,b=cache[mode,f]
                    ok=w*n>=4
                    d,r,c=score(z,a,b,w) if ok else (None,)*3
                    out['windows'].append(dict(**tag,frame=f,mode=mode,requested=h,used=w,full=int(w==h),eligible=int(ok),direct=d,mirror=r,flat=c,win=int(r<min(d,c)) if ok else None))
    return out
def compare(out):
    ev=out['exchanges']
    for e in ev:
        e.update(peer_count=0,grid_spread=None)
        if e['status']!='bracket':continue
        peers=[q for q in ev if q['status']=='bracket' and all(q[k]==e[k] for k in ('x','model','mode')) and abs(q['frame']-e['frame'])<=1/64 and abs(q['separation']-e['separation'])<=.01]
        e['peer_count']=len(set(q['n'] for q in peers))
        if len(peers)==e['peer_count']==3:
            mids=[(q['left']+q['right'])/2 for q in peers]
            e['grid_spread']=max(mids)-min(mids)
def main():
    demo='--self-test' in sys.argv
    dest=Path(sys.argv[sys.argv.index('--out-dir')+1])
    if demo:jobs=[(None,None,1,2,'demo',True)]
    else:
        L,models=v.load()
        jobs=[(L,models[m],x,y,m,False) for x,y in v.D['bridges'] for m in models]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for i,chunk in enumerate(pool.map(audit,jobs)):
            for k,rows in chunk.items():out[k].extend(rows)
            print('V120 BRIDGE/MODEL',i+1,'/',len(jobs),flush=True)
    compare(out)
    if demo:
        v.need(len(out['exchanges'])==6 and all(q['left']<=.5125<=q['right'] and q['grid_spread'] is not None for q in out['exchanges']),'known exchange')
        v.need(link([(0,1)],[(.1,1)])=={},'jump')
    else:
        v.need(sum((r['legacy_rank'] or 0)>1 for r in out['leaders'])==173,'v119 warnings')
    W=out['windows']
    v.need(all(a['used']==b['used'] for a,b in zip(W[::2],W[1::2])),'window parity')
    dest.mkdir()
    schema=json.loads((R/'csv_dictionary.json').read_text())
    for name,info in schema['tables'].items():
        with (dest/(name+'.csv')).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=info['columns']);wr.writeheader();wr.writerows(out[name])
    label='Synthetic control' if demo else 'VM measurements'
    report=['# Population Geometry v120 | '+label,'','## Matched windows','','Counts pair time and arc on the same normalized half-width. Repeated clipped widths are excluded here.','', '|Bridge|Requested|Valid full pairs|Time wins|Arc wins|Arc only|Time only|','|---|---|---|---|---|---|---|']
    for x in sorted(set(r['x'] for r in W)):
        for h in (.01,.02,.05,.1):
            pairs=[(a['win'],b['win']) for a,b in zip(W[::2],W[1::2]) if a['x']==x and a['requested']==h and a['full'] and a['eligible']]
            report.append(f"|{x}|{h}|{len(pairs)}|{sum(a for a,b in pairs)}|{sum(b for a,b in pairs)}|{pairs.count((0,1))}|{pairs.count((1,0))}|")
    E=out['exchanges']
    report+=['','## Leadership','',f"{len(E)} sampled changes, {sum(e['status']=='bracket' for e in E)} refined brackets, {sum(e['grid_spread'] is not None for e in E)} rows with unique three-grid neighborhoods. Counts include repeated observations across grids.",'','Inspect separation, valley depth and grid spread before interpreting an exchange. Unmatched peaks may reflect sampling. A normalized width does not enforce equal physical distance.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(report)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=platform.python_version(),rows={k:len(r) for k,r in out.items()},parent=v.sha(R/'inputs/v119.csv')),indent=2))
    board=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(out,separators=(',',':'),allow_nan=False)).replace('@PLOT@',(R/'inputs/plotly.min.js').read_text())
    (dest/'population_geometry_v120_exchange.html').write_text(board)
    print('V120 COMPLETE',dest)
if __name__=='__main__':main()
