#!/usr/bin/env python3
"""Read-only review of the v134 VM results. No geometry solver runs in this file."""
from pathlib import Path
import hashlib, json, re, sys, platform
from collections import Counter
import numpy as np
from numpy.polynomial import Polynomial
import pandas as pd

ROOT=Path(__file__).resolve().parent
VM=ROOT/'population_geometry_v134'
CONFIG=['x','y','model','n']
PAIR=CONFIG+['tol']
SET=PAIR+['phase']
SCAN=SET+['order']
BASE,MID,MAIN,STRESS=2e-13,5e-14,2e-14,2e-15
MIDDLE=[MID,MAIN]
MODELS=['reference','half_slope','back']
IDS=[14977,14979,16001]
def check(ok,why):
    if not ok: raise ValueError(why)
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    return pd.read_csv(p,float_precision='round_trip')
def read_all():
    schema=json.loads((VM/'csv_dictionary.json').read_text())['tables']
    meta=json.loads((VM/'run_report.json').read_text())
    check(not meta['synthetic'] and meta['source_sha256']==sha(VM/'SOURCE_SHA256.txt'),'provenance')
    for f in ('SOURCE_SHA256.txt','output_sha256.txt'):
        lines=(VM/f).read_text().splitlines()
        for line in lines:
            h,p=line.split(maxsplit=1)
            check(sha(VM/p)==h,p)
        print(f,len(lines),'entries verified')
    t={}
    for name,spec in schema.items():
        df=read(VM/name)
        check(list(df)==list(spec['columns']) and not df.duplicated(spec['key']).any(),name)
        check(len(df)==meta['rows'][name[:-4]],name+' rows')
        t[name[:-4]]=df
    print('VM',meta['python'].split()[0],'Review',platform.python_version(),'NumPy',np.__version__,'pandas',pd.__version__)
    print('Rows',meta['rows'])
    s=t['summary']
    jobs={f'{r.x}_{r.y}_{r.model}_{r.n}_{r.tol:.0e}' for r in s.itertuples()}
    log=(VM/'population_geometry_v134.log').read_text()
    # START and PROGRESS are occasionally interleaved by different worker processes.
    seen=re.findall(r'V134 (REUSE|DONE) (\d+_\d+_[a-z_]+_\d+_\de-\d+)',log)
    check(len(seen)==len(jobs)==108 and {j for _,j in seen}==jobs and 'V134 COMPLETE' in log,'jobs')
    print('Unique logged jobs',dict(Counter(a for a,k in seen)))
    for fn in ('paired','summary','crossings','vertices','midpoint'):
        old=read(VM/'inputs/v133'/(fn+'.csv'))
        cols=[k for k in schema[fn+'.csv']['key'] if k in old]
        new=t[fn].query('phase=="native" and tol==@BASE')[list(old)]
        pd.testing.assert_frame_equal(new.sort_values(cols).reset_index(drop=True),old.sort_values(cols).reset_index(drop=True),check_exact=True,check_dtype=False)
        print('v133 native baseline fields match',fn,len(old))
    return t

def accounting(t):
    s=t['summary'].set_index(SET).sort_index()
    a=t['stops']
    e=t['evaluations']
    g=t['guards'].set_index(SET).sort_index()
    check((a.calls==a.target+a.stalled+a.limit).all(),'stop counts')
    check((e.solved==e.target+e.stalled+e.limit).all(),'evaluation counts')
    b=a.groupby(SET)[['calls','stalled','limit','target']].sum()
    c=e.groupby(SET)[['solved','stalled','limit','target']].sum()
    check(np.array_equal(b.values,c.values) and (b.calls==2*g.solves).all(),'trace totals')
    check((s.misses==b.stalled+b.limit).all() and (s.worst==g.max_stationarity).all(),'achieved residual')
    check((s.worst==e.groupby(SET).worst.max()).all() and (s.worst==a.groupby(SET).worst.max()).all(),'max trace')
    check((s.evaluations==e.groupby(SET).size()).all(),'evaluation coverage')
    check((s.misses==0).equals(pd.Series(s.index.get_level_values('tol')!=STRESS,index=s.index)),'stress split')
    print('Total crest calls',a.calls.sum(),'stalled',a.stalled.sum(),'limit',a.limit.sum())
    print(a.groupby('tol').agg({'calls':'sum','stalled':'sum','limit':'sum','worst':'max'}).to_string())

def paired_views(df,extra=()):
    ix=PAIR+list(extra)
    a,b=[df[df.phase==ph].set_index(ix).sort_index() for ph in ['native','shifted']]
    check(a.index.is_unique and a.index.equals(b.index),'matched views')
    return a,b

def scan_review(t):
    p=t['paired']
    check(len(p)==37800 and (p.odd==(p.forward-p.backward)/2).all() and (p.even==(p.forward+p.backward-1)/2).all(),'parity')
    check((p.margin==p.odd.abs()+p.even).all() and not p.bad_sign.any(),'margin or signs')
    for side in ['forward','backward']:
        check(((p[side]-.5)*p[side+'_balance']<0).all(),side+' balance signs')
    ca,cb=paired_views(t['crossings'],['order'])
    check((ca.scan_lo!=cb.scan_lo).all() and (ca.scan_hi!=cb.scan_hi).all(),'distinct scan intervals')
    pd.testing.assert_frame_equal(ca.drop(columns=['phase','scan_lo','scan_hi']),cb.drop(columns=['phase','scan_lo','scan_hi']),check_exact=True)
    ma,mb=paired_views(t['midpoint'],['order','fraction'])
    pd.testing.assert_frame_equal(ma.drop(columns='phase'),mb.drop(columns='phase'),check_exact=True)
    print('Identical final brackets',len(ca),'and matched stencil rows',len(ma),'with distinct initial event intervals')
    events=t['crossings'].set_index(SCAN,verify_integrity=True)
    f=t['features'].set_index(SCAN,verify_integrity=True)
    ds=t['directions'].set_index(SCAN+['side'],verify_integrity=True)
    native=np.r_[np.arange(6,39),np.arange(40,147,2)]/2000
    meshes={'native':native,'shifted':np.r_[.003,np.round((native[:-1]+native[1:])/2,8),.073]}
    for k,g in p.groupby(SCAN):
        g=g.sort_values('width')
        w=g.width.to_numpy()
        check(np.array_equal(w,meshes[k[-2]]),'grid')
        z=events.loc[k]
        side='forward' if k[0]==14979 else 'backward'
        other='backward' if side=='forward' else 'forward'
        check(z.side==side and z.prior_match and z.cross_slope<0 and z.other_gap<0,'orientation and prior')
        check((g[other]<.5).all() and (g[side]>g[other]).all(),'inactive side')
        check(ds.loc[k+(other,)].brackets==0 and ds.loc[k+(side,)].brackets==1,'count')
        val=g[side].to_numpy()
        j=np.flatnonzero((val[:-1]-.5)*(val[1:]-.5)<0)
        check(len(j)==1 and val[j[0]]>.5 and w[j[0]]==z.scan_lo and w[j[0]+1]==z.scan_hi,'event')
        check(z.scan_lo<=z.lower<z.upper<=z.scan_hi and z.upper-z.lower<=8e-9 and z.cross==(z.lower+z.upper)/2 and z.bal_lower<0<z.bal_upper,'bisection')
        fe=f.loc[k]
        check(fe.maxima==len(peaks(val)) and fe.seed==w[val.argmax()] and fe.even_edge==g.even.iloc[0],'sample checks')
        if k[0]==16001:
            d=.007 if k[2]=='back' else .006
            band=(w>=d-.001-1e-12)&(w<=d+.0005+1e-12)
            steps=np.diff(val[band])
            check(fe.min_step==min(steps),'local dip')
            if k[-2]=='native':check(fe.dip_step==steps[1],'signed step')
    print('Selected directions',t['crossings'].groupby(['x','side']).size().to_dict())
    print('Nonnegative E',p[p.even>=0].groupby(['x','model','tol','phase','width']).size().to_dict())
    print('16001 dip diagnostics',t['features'].query('x==16001').groupby(['tol','phase']).agg({'min_step':['min','max'],'maxima':['min','max']}).to_string())
    print('Positive direct slopes with duplicate phase removed')
    print(ma.reset_index().assign(positive=lambda v:v.slope>0).groupby(['x','tol','fraction']).positive.sum().unstack().to_string())

def peaks(v):
    return 1+np.flatnonzero((v[:-2]<v[1:-1])&(v[1:-1]>=v[2:]))

def combined_mesh(t):
    """Keep distinct physical widths and interleave two scans, without smoothing."""
    result=[]
    for k,g in t['paired'].groupby(PAIR+['order']):
        for w in [.003,.073]:
            check(len(g[g.width==w].drop(columns='phase').drop_duplicates())==1,'endpoint identity')
        s=g.drop_duplicates('width').sort_values('width')
        v=s.forward.to_numpy() if k[0]==14979 else s.backward.to_numpy()
        w=s.width.to_numpy()
        check(len(w)==173,'pooled widths')
        ids=peaks(v)
        q=dict(zip(PAIR+['order'],k))
        q.update(maxima=len(ids),peaks_w='|'.join(f'{w[i]:.5f}' for i in ids),largest_w=w[v.argmax()],band_min=None,notch_depth=None)
        if k[0]==16001:
            d=.007 if k[2]=='back' else .006
            mask=(w>=d-.001-1e-12)&(w<=d+.0005+1e-12)
            check(mask.sum()==7,'seven point band')
            q['band_min']=min(np.diff(v[mask]))
            j=np.flatnonzero(w==.008)[0]
            q['notch_depth']=min(v[j-1],v[j+1])-v[j]
        result.append(q)
    pooled=pd.DataFrame(result)
    pooled.to_csv(ROOT/'interleaved.csv',index=False)
    print('Interleaved maxima counts',pooled.groupby(['x','tol','maxima']).size().to_dict())
    b=pooled[(pooled.x==16001)&pooled.tol.isin(MIDDLE)]
    print('Dip band, strictly increasing',sum(b.band_min>0),'of',len(b),'smallest individual increment',b.band_min.min())
    print('Additional pooled extrema',b[b.maxima>1].to_string(index=False))
    return pooled

def cubic(w,y,center,rad,cross):
    t=(w-center)/rad
    inside=np.abs(w-center)<=rad+1e-12
    z=t[inside]
    poly=Polynomial.fit(z,y[inside]-.5,3,domain=[-1,1])
    roots=[u.real for u in poly.deriv().roots() if abs(u.imag)<1e-12 and z.min()<u.real<z.max() and poly.deriv(2)(u.real)<0]
    check(len(roots)==1 and max(poly.deriv(2)(z.min()),poly.deriv(2)(z.max()))<0,'fit validity')
    check(w[inside].min()<=cross/2<=w[inside].max(),'midpoint outside fit')
    return (center+rad*roots[0])/cross

def contrast(t):
    """Counterfactual cubic fits on each mesh using both seed centers."""
    phases=['native','shifted']
    paired=t['paired'].query('order==32').groupby(SET)
    prim=t['vertices'].query('primary==1').set_index(SET,verify_integrity=True)
    groups=t['summary'].groupby(PAIR)
    rows=[]
    for k,g in groups:
        a,b=[g[g.phase==phase].iloc[0] for phase in phases]
        check(a.cross==b.cross and a.side==b.side and a.quartic_rho==b.quartic_rho,'matched events')
        c=a.cross
        data=[];seeds=[];radii=[]
        for phase in phases:
            group=paired.get_group(k+(phase,)).sort_values('width')
            w,y=group.width.to_numpy(),group[a.side].to_numpy()
            v=prim.loc[k+(phase,)]
            check(v.seed==w[y.argmax()] and v.degree==3 and v.order==32,'seeds')
            data.append((w,y))
            seeds.append(v.seed)
            radii.append(v.radius)
        check(radii[0]==radii[1],'fit radius')
        def fit(i,e):return cubic(*data[i],e,radii[0],c)
        if k[-1] in MIDDLE:
            aa,ab,ba,bb,ac,bc=[fit(i,e) for i,e in [(0,seeds[0]),(0,seeds[1]),(1,seeds[0]),(1,seeds[1]),(0,c/2),(1,c/2)]]
            grid=.5*((ba-aa)+(bb-ab))
            win=.5*((ab-aa)+(bb-ba))
            err=max(abs(aa-a.rho),abs(bb-b.rho))
            check(err<1e-11 and abs(grid+win-(bb-aa))<1e-15,'factorization')
        else:
            ab=ba=ac=bc=grid=win=err=None
        rows.append(dict(**dict(zip(PAIR,k)),side=a.side,cross=c,seed_native=seeds[0],seed_shifted=seeds[1],radius=radii[0],
             rho_native=a.rho,rho_shifted=b.rho,change=b.rho-a.rho,flip=int((a.rho-.5)*(b.rho-.5)<0),
             quartic_rho=a.quartic_rho,relative_gap=abs(b.rho-a.rho)/abs(a.quartic_rho-.5),
             native_other_center=ab,shifted_other_center=ba,native_half_center=ac,shifted_half_center=bc,
             grid_effect=grid,window_effect=win,refit_discrepancy=err))
    frame=pd.DataFrame(rows)
    frame.to_csv(ROOT/'phase_contrast.csv',index=False)
    middle=frame[frame.tol.isin(MIDDLE)].copy()
    middle['grid_larger']=middle.grid_effect.abs()>middle.window_effect.abs()
    middle['common_flip']=(middle.native_half_center-.5)*(middle.shifted_half_center-.5)<0
    print('VM cubic reproduction, largest ratio difference',middle.refit_discrepancy.max())
    print(middle.groupby(['x','tol']).agg({'flip':'sum','common_flip':'sum','grid_larger':'sum','relative_gap':['min','median','max']}).to_string())
    print('Median absolute contributions')
    print(middle[['x','tol','change','grid_effect','window_effect']].abs().groupby(['x','tol']).median().to_string())
    print('16001 at 2e-14')
    print(middle.query('x==16001 and tol==@MAIN').to_string(index=False,float_format=lambda x:f'{x:.10g}'))
    return frame

def decisions(t):
    """Reconstruct verdicts from detailed tables before comparing archived labels."""
    summaries=t['summary'].set_index(SET,verify_integrity=True).sort_index()
    res=t['resolution'].set_index(CONFIG,verify_integrity=True).sort_index()
    vs=t['vertices'].groupby(SET);ms=t['midpoint'].groupby(SET)
    cuts=t['omissions'].groupby(SET);roots=t['crossings'].groupby(SET)
    for k,s in summaries.iterrows():
        a=vs.get_group(k).dropna(subset=['peak','midpoint_slope'])
        b=ms.get_group(k);c=roots.get_group(k)
        o=cuts.get_group(k)
        check(len(a)==s.valid_fits and len(b)==6 and len(o)==s.loo_attempts,'fit coverage')
        check((b.slope>0).sum()==s.positive,'positive slopes')
        check(s.rho_min==a.peak.min()/c.upper.max() and s.rho_max==a.peak.max()/c.lower.min(),'fit range')
        check(s.loo_min==o.rho_loo.min() and s.loo_max==o.rho_loo.max(),'omission range')
        check(s.rho==s.peak/s.cross and s.rho==a[a.primary==1].rho.iloc[0],'main fit')
        above=s.rho_min>.5 and a.midpoint_slope.min()>0 and b.slope.min()>0
        below=s.rho_max<.5 and a.midpoint_slope.max()<0 and b.slope.max()<0
        check(s.status==('above' if above else 'below' if below else 'mixed'),'slope classification')
        if k[4] in MIDDLE:
            need_review=s.peak_span>5e-5
            check(need_review==bool(s.review) and (not need_review or s.reasons=='peak'),'middle flags')
            check(len(a)==12 and len(o)==s.loo_valid and b.curvature.max()<0,'shape guards')
            status='unresolved' if need_review else 'above' if above and s.loo_min>.5 else 'below' if below and s.loo_max<.5 else 'mixed'
            check(status==s.shift_status,'shift guard')
    for k,sub in t['summary'].groupby(CONFIG):
        g=sub[sub.tol.isin(MIDDLE)]
        z=res.loc[k]
        check(len(g)==4 and g.side.nunique()==1 and z.stress_status=='missed_target','resolution settings')
        pred='unresolved' if 'unresolved' in set(g.shift_status) else 'above' if all(g.shift_status=='above') else 'below' if all(g.shift_status=='below') else 'mixed'
        check(pred==z.shift_status,'resolution '+str(k))
        check(g[['rho_min','loo_min']].min().min()==z.envelope_low and g[['rho_max','loo_max']].max().max()==z.envelope_high,'resolution intervals')
        check(z.edge=='negative' and z.misses==0,'main stop and edge')
        if k[0]==16001:
            fs=t['features'].groupby(CONFIG).get_group(k)
            check(fs[(fs.tol==BASE)&(fs.phase=='native')].dip_step.max()<0 and fs[fs.tol.isin(MIDDLE)].min_step.min()>0 and z.dip=='removed','dip test')
    for b in t['bridges'].itertuples():
        g=t['resolution'][t['resolution'].x==b.x]
        for j in ('above','below','mixed','unresolved'):
            check(getattr(b,j)==(g.shift_status==j).sum(),'bridge sign')
        check(b.envelope_low==g.envelope_low.min() and b.envelope_high==g.envelope_high.max(),'bridge envelope')
    print(t['bridges'].to_string(index=False,float_format=lambda x:f'{x:.10f}'))

def board(t,contrast,pooled):
    # All data originate in the VM CSV files. No interpolation or new solver calls.
    idx=CONFIG+['tol','order']
    points={}; stats={}; orders={}
    for k,g in t['paired'].groupby(idx):
        g=g.drop_duplicates('width').sort_values('width')
        points[k]=g[['width','forward','backward']].values.tolist()
    for k,g in t['summary'].groupby(PAIR):
        a,b=[g[g.phase==p].iloc[0] for p in ['native','shifted']]
        stats[k]=dict(positive=int(a.positive),flags=[str(z.reasons) if z.review else '' for z in [a,b]],
           misses=int(a.misses+b.misses),status=[a.shift_status,b.shift_status])
    for q in t['crossings'].query('phase=="native"').to_dict('records'):
        orders[tuple(q[j] for j in idx)]=q['cross']
    res=t['resolution'].set_index(CONFIG).to_dict('index')
    cases=[]
    for q in contrast.to_dict('records'):
        k=tuple(q[j] for j in PAIR)
        rows=[points[k+(n,)] for n in [16,32]]
        check([r[0] for r in rows[0]]==[r[0] for r in rows[1]],'shared widths')
        d={j:(None if pd.isna(val) else val) for j,val in q.items()}
        d.update(**stats[k],joint=res[k[:4]]['shift_status'],dip=res[k[:4]]['dip'],
                 cross16=orders[k+(16,)],points=[[p[0],p[1],p[2],r[1],r[2]] for p,r in zip(*rows)])
        cases.append(d)
    case_json=json.dumps(cases,allow_nan=False,separators=(',',':'))
    raw=(ROOT/'board_template.html').read_text()
    check(len(cases)==108 and raw.count('@DATA@')==1,'board cases')
    (ROOT/'population_geometry_v134_stationarity_measured.html').write_text(raw.replace('@DATA@',case_json))
    print('Interactive cases',len(cases),'distinct width positions per case',len(cases[0]['points']),'orders 16 and 32')
if __name__=='__main__':
    data=read_all()
    accounting(data)
    scan_review(data)
    decisions(data)
    pooled=combined_mesh(data)
    matched=contrast(data)
    board(data,matched,pooled)
