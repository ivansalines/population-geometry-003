#!/usr/bin/env python3
"""External frame continuation. Run scripts/run_verified.sh from the bundle."""
import sys,math,csv
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import inspect_population_geometry_v124 as prev
from inspect_population_geometry_v124 import h,v,need,R,cross,dot,refine,geometry
def fixture(i):
    # Both bends are positive. Their difference makes two signed lobes.
    return prev.fixture((-0.003+(.015 if i==0 else .004))/.012)
def regularity(Q):
    a,b=Q
    t=a[1];r=b[1]-t
    f=min(1.75,max(-.75,-dot(t,r)/abs(r)**2)) if abs(r)>1e-14 else 0.
    return abs(t+f*r),f
def run(job):
    L,A,x,y,m,demo=job
    out=defaultdict(list);S=32 if demo else 128
    grids=[32,64,128] if demo else v.D['grids']
    def source(name):return [r for r in v.read(R/'inputs',name) if int(r['x'])==x and r['model']==m]
    anchors=[] if demo else source('alignment')
    old={} if demo else {(int(r['n']),int(r['sign']),float(r['frame'])):r for r in source('law')}
    funcs=[lru_cache(maxsize=24000)(fixture(i) if demo else h.law(L,A,x,y,k,[1.,0.])) for i,k in enumerate(('CF','EF'))]
    for n in grids:
        tag=dict(x=x,y=y,model=m,n=n)
        arcs=[h.Arc(fn,n) for fn in funcs]
        @lru_cache(maxsize=32000)
        def pair(s):return tuple(q.at(s) for q in arcs)
        samples=[pair(i/n) for i in range(n+1)]
        floor,at,j=min((*regularity(q),j) for j,q in enumerate(samples))
        out['guards'].append(dict(**tag,min_speed=floor,frame=at,position=j/n))
        if floor<1e-9:
            out['stops'].append(dict(**tag,sign=0,frame=at,reason='small_blend'));continue
        targets=list(prev.alignments(pair,n,tag)) if demo else [r for r in anchors if int(r['n'])==n]
        @lru_cache(maxsize=600)
        def all_peaks(f):
            vals=[h.profile(q,f) for q in samples]
            peaks={1:[],-1:[]}
            for sg in peaks:
                for i in range(n):
                    if sg*vals[i][1]>0>=sg*vals[i+1][1] and max(sg*vals[i][0],sg*vals[i+1][0])>0:
                        s,z,k,res=refine(pair,f,sg,i/n,(i+1)/n)
                        peaks[sg].append((s,z))
                peaks[sg].sort(key=lambda q:-sg*q[1])
            return peaks
        for sg in (1,-1):
            t=dict(**tag,sign=sg)
            def follow(f,hint,prior=None):
                a=all_peaks(f)[sg]
                if not a:return None,'missing'
                d=sorted((abs(s-hint),i) for i,(s,z) in enumerate(a))
                if d[0][0]>.02:return None,'jump'
                if len(d)>1 and d[1][0]-d[0][0]<1e-9:return None,'ambiguous'
                rank=d[0][1];s=a[rank][0]
                if prior is not None:
                    oldp=all_peaks(prior['frame'])[sg]
                    if any(abs(s-q[0])<=abs(s-prior['position'])+1e-9 for j,q in enumerate(oldp) if j+1!=prior['rank']):return None,'reverse_mismatch'
                if min(s,1-s)<1/n:return None,'endpoint'
                if abs(h.profile(pair(s),f)[2])<1e-8:return None,'flat'
                g=geometry(pair(s),f)
                err=None
                if not demo and (n,sg,f) in old:
                    r=old[n,sg,f]
                    err=max(abs(g[k]-float(r[k])) for k in ('height','omega','Nss','drift','Hff'))
                    err=max(err,abs(s-float(r['position'])))
                    need(err<1e-8,'v124 replay mismatch')
                return dict(**t,frame=f,position=s,rank=rank+1,count=len(a),height=g['height'],omega=g['omega'],projection=g['projection'],speed=g['speed'],Nss=g['Nss'],drift=g['drift'],Hf=g['direct'],Hff=g['Hff'],fixed=g['fixed_second'],motion=g['motion_second'],stationarity=g['stationarity'],law_error=g['residual'],replay=err),None
            center=all_peaks(.5)[sg][0][0]
            seed,reason=follow(.5,center);need(seed is not None,'missing anchor')
            track={S//2:seed}
            for direction in (-1,1):
                cur=seed
                for i in range(S//2+direction,(-3*S//4-1 if direction<0 else 7*S//4+1),direction):
                    r,reason=follow(i/S,cur['position'],cur)
                    if reason:
                        out['stops'].append(dict(**t,frame=i/S,reason=reason));break
                    track[i]=r;cur=r
            seq=[track[i] for i in sorted(track)]
            out['path'].extend(seq)
            def fetch(f):
                j=round(f*S)
                if j not in track:raise ValueError('outside continued branch')
                if j/S==f:return track[j]
                q,why=follow(f,track[j]['position'],track[j])
                if why:raise ValueError('off-grid '+why)
                return q
            # Independent frame seeds from sampled signed heights only.
            estimates=[]
            for j in range(2,len(seq)-2):
                block=seq[j-2:j+3];H=[q['height'] for q in block]
                if (H[2]-H[1])*(H[3]-H[2])>=0:continue
                center=block[2]['frame']
                at=center
                for level in range(3):
                    step=1/(S*2**level)
                    if level:
                        try:H=[fetch(at+j2*step)['height'] for j2 in range(-2,3)]
                        except ValueError:break
                    g,k=prev.fd(H,step)
                    if abs(k)<1e-13:break
                    at-=g/k
                    if abs(at-center)>1/S:break
                    record=dict(**t,seed=center,step=step,estimate=at,kind='minimum' if k>0 else 'maximum',second_fd=k)
                    out['height_turns'].append(record)
                    if level==2:estimates.append(record)
            roots=[]
            for j in prev.brackets([r['omega'] for r in seq]):
                lo,hi=seq[j]['frame'],seq[j+1]['frame']
                try:
                    f=prev.bisect(lambda u:fetch(u)['omega'],lo,hi)
                    q=fetch(f)
                    if f-1e-5<seq[0]['frame'] or f+1e-5>seq[-1]['frame']:raise ValueError('boundary zero')
                    lt,rt=fetch(f-1e-5),fetch(f+1e-5)
                except ValueError as ex:
                    out['stops'].append(dict(**t,frame=lo,reason=str(ex)));continue
                a,b=pair(q['position']);u=a[1]/abs(a[1]);ca=cross(u,a[2]);cb=cross(u,b[2])
                kk=q['Nss'];P=q['projection'];motion=-kk*q['drift']**2
                geometric=-(P*(cb-ca)/q['speed'])**2/kk
                event=dict(**t,frame=f,position=q['position'],height=q['height'],rank=q['rank'],omega=q['omega'],Hf=q['Hf'],Hff=q['Hff'],Nss=kk,drift=q['drift'],fixed=q['fixed'],factorized=motion,geometric=geometric,abs_error=abs(q['Hff']-motion),geom_error=abs(q['Hff']-geometric),projection=P,tangent_det=cross(a[1],b[1]),codirected=int(dot(a[1],b[1])>0),kind='minimum' if lt['Hf']<0<rt['Hf'] else 'maximum' if lt['Hf']>0>rt['Hf'] else 'uncertain',grid_delta=None)
                fits=[r for r in estimates if abs(r['estimate']-f)<1/S and r['kind']==event['kind']]
                event['height_gap']=f-fits[0]['estimate'] if len(fits)==1 else None
                roots.append(event);out['events'].append(event)
                for step in (1/S,.5/S,.25/S):
                    if f-2*step<seq[0]['frame'] or f+2*step>seq[-1]['frame']:continue
                    try:z=[fetch(f+k*step) for k in range(-2,3)]
                    except ValueError as ex:
                        out['stops'].append(dict(**t,frame=f,reason=str(ex)));continue
                    d=prev.fd([r['position'] for r in z],step)[0]
                    slope,second=prev.fd([r['height'] for r in z],step)
                    out['checks'].append(dict(**t,frame=f,step=step,drift_fd=d,second_fd=second,slope_fd=slope,from_drift=-kk*d*d,drift_error=abs(d-q['drift']),second_error=abs(second-q['Hff']),height_frame=f-slope/second if abs(second)>1e-12 else None))
            for anchor in targets:
                if int(anchor['sign'])!=sg or anchor['frame'] in ('',None):continue
                f=float(anchor['frame']);s=float(anchor['position'])
                match=[r for r in roots if abs(r['frame']-f)<.01 and abs(r['position']-s)<.005]
                status='outside_scan' if not -.75<=f<=1.75 else 'blocked' if not seq[0]['frame']<=f<=seq[-1]['frame'] else 'unmatched'
                if len(match)==1:
                    e=match[0];status='matched' if e['kind']!='uncertain' and e['codirected'] else 'review'
                out['predictions'].append(dict(**t,predicted=f,arc=s,external=int(not 0<=f<=1),status=status,observed=match[0]['frame'] if len(match)==1 else None,gap=match[0]['frame']-f if len(match)==1 else None))
        print('V125',x,m,'panels',n,flush=True)
    for r in out['events']:
        def near(q,n):return [e for e in out['events'] if e['n']==n and e['sign']==q['sign'] and abs(e['frame']-q['frame'])<.01 and abs(e['position']-q['position'])<.005]
        cand=near(r,r['n']//2)
        if len(cand)==1 and len(near(cand[0],r['n']))==1:r['grid_delta']=abs(r['frame']-cand[0]['frame'])
    return out
def main():
    demo='--self-test' in sys.argv;dest=Path(sys.argv[sys.argv.index('--out-dir')+1])
    prev.controls()
    need(regularity(((0,1+0j),(0,-1+0j)))[0]==0,'singular blend control')
    if demo:jobs=[(None,None,1,2,'demo',True)]
    else:
        L,M=v.load()
        for name in ('alignment.csv','law.csv'):
            need(v.sha(R/'inputs'/name)==next(line.split()[0] for line in (R/'inputs/output_sha256.txt').read_text().splitlines() if line.endswith('./'+name)),'v124 manifest')
        jobs=[(L,A,x,y,m,False) for x,y in v.D['bridges'] for m,A in M.items()]
    out=defaultdict(list)
    with ProcessPoolExecutor(max_workers=1 if demo else 4) as pool:
        for chunk in pool.map(run,jobs):
            for k,rows in chunk.items():out[k].extend(rows)
    if demo:
        need(len(out['events'])==6 and len(out['path'])==486 and not out['stops'],'synthetic continuity')
        need(all(q['status']=='matched' and abs(q['gap'])<1e-8 for q in out['predictions']),'synthetic alignment')
        need(all(q['Hff']*q['sign']>0 and q['geom_error']<1e-12 and q['abs_error']<1e-12 for q in out['events']),'factorization')
    from report125 import save
    save(out,dest,demo)
    print('V125 COMPLETE',dest)
if __name__=='__main__':main()
