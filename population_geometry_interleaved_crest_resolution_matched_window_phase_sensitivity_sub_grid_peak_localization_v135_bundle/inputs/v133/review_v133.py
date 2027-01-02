#!/usr/bin/env python3
"""Check v133 output, measure single-sample influence and rebuild the offline board.
No geometry is recomputed here. Run tolerance_probe.py separately to refresh its table.
"""
import json, hashlib, sys, platform
sys.dont_write_bytecode=True
from probe_plot import profiles
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial
import pandas as pd
BASE=Path(__file__).resolve().parent
VM=BASE/'population_geometry_v133'
TAG=['x','y','model','n']
SCAN=TAG+['order']
BOARD='population_geometry_v133_bidirectional'
def check(b,what):
    if not b: raise ValueError(what)
def verify(manifest):
    for line in (VM/manifest).read_text().splitlines():
        sha,path=line.split(maxsplit=1)
        check(hashlib.sha256((VM/path).read_bytes()).hexdigest()==sha,path)
def table(p):
    return pd.read_csv(p,float_precision='round_trip')
def read():
    for name in ('SOURCE_SHA256.txt','output_sha256.txt'): verify(name)
    schema=json.loads((VM/'csv_dictionary.json').read_text())
    meta=json.loads((VM/'run_report.json').read_text())
    check(not meta['synthetic'],'synthetic')
    tables={}
    for name,spec in schema['tables'].items():
        df=table(VM/name)
        t=name[:-4]
        check(list(df)==list(spec['columns']) and not df.duplicated(spec['key']).any(),name)
        check(len(df)==meta['rows'][t],name)
        tables[t]=df
    check((VM/'population_geometry_v133.log').read_text().splitlines()[-1]=='V133 COMPLETE population_geometry_v133','log')
    p=tables['paired']
    old=table(VM/'inputs/v132/paired.csv')
    same=p.merge(old,on=SCAN+['width'],suffixes=('_new','_old'),validate='1:1')
    check(len(same)==len(old)==1674,'coverage')
    for k in ('forward','backward'):
        check((same[k+'_new']==same[k+'_old']).all(),k)
        check(((p[k]-.5)*p[k+'_balance']<0).all(),k+' sign')
    check((p.odd==(p.forward-p.backward)/2).all() and (p.even==(p.forward+p.backward-1)/2).all(),'parity')
    check((p.margin-(p[['forward','backward']].max(axis=1)-.5)).abs().max()<2e-16,'active identity')
    check(not p.bad_sign.any(),'probes')
    err=p[p.even>=0]
    check(len(err)==6 and ((err.x==14977)&(err.model=='back')&(err.width==.003)).all(),'parity exceptions')
    print('Both manifests verified. VM',meta['python'].split()[0],'Review',platform.python_version(),'NumPy',np.__version__,'pandas',pd.__version__)
    print('Rows',meta['rows'],'v132 shared pairs exactly matched',len(same))
    print('E >= 0',len(err),'of',len(p),'all 14977 back, w=.003')
    return tables

def scan_checks(t):
    old=table(VM/'inputs/v132/orientation.csv').set_index(SCAN)
    hits=t['crossings'].set_index(SCAN,verify_integrity=True)
    directions=t['directions'].set_index(SCAN+['side'])
    scans=[]
    for key,g in t['paired'].groupby(SCAN):
        g=g.sort_values('width')
        w=g.width.to_numpy()
        check(np.array_equal(w,np.r_[np.arange(6,39),np.arange(40,147,2)]/2000),'widths')
        z=hits.loc[key]
        prev=old.loc[key]
        check(z.side==prev.side and prev.lo<=z.cross<=prev.hi and z.prior_match==1,'prior')
        check(z.bal_lower<0<z.bal_upper and 0<z.upper-z.lower<=8e-9 and z.cross==(z.lower+z.upper)/2,'bracket')
        check(z.other_gap<0 and z.cross_slope<0 and z.even<0,'root signs')
        check(((1 if z.side=='forward' else -1)*g.odd>0).all(),'orientation')
        for side in ['forward','backward']:
            d=directions.loc[key+(side,)]
            vals=g[side].to_numpy()
            A=g[side+'_balance'].to_numpy()
            changes=np.flatnonzero(A[1:]*A[:-1]<0)
            peaks=np.flatnonzero((vals[:-2]<vals[1:-1])&(vals[1:-1]>=vals[2:]))+1
            check(len(changes)==d.brackets==int(side==z.side),'events')
            check(len(peaks)==d.local_maxima and d.seed==w[np.argmax(vals)],'sample extrema')
            if side!=z.side:
                check(vals.max()<.5,'inactive')
                continue
            j=changes[0]
            check(w[j]==z.scan_lo<=z.lower and z.upper<=z.scan_hi==w[j+1] and vals[j]>.5>vals[j+1],'scan bracket')
            check(0<np.argmax(vals)<len(vals)-1,'interior')
            scans.append(dict(**dict(zip(SCAN,key)),side=side,cross=z.cross,seed=d.seed,
                maxima=len(peaks),peak_widths='|'.join(f'{w[i]:.4f}' for i in peaks),
                min_signed_odd=g.odd.abs().min(),max_even=g.even.max(),order32=int(key[-1]==32)))
    check(len(scans)==54,'scans')
    df=pd.DataFrame(scans)
    df.to_csv(BASE/'scan_check.csv',index=False)
    print(df.groupby('x').agg({'cross':['min','max'],'seed':['min','max'],'maxima':['min','max']}).to_string())
    print('Active seed counts',df.groupby(['x','seed']).size().to_dict())
    print('Maximum crossing spread between orders',t['summary'].groupby('x').cross_span.max().to_dict())
    print('Flagged cases',t['summary'].groupby('x').review.sum().to_dict())
    check(t['comparison'].drop(columns=['model']).isna().all().all(),'comparison suppressed')

def cubic(w,r,seed,radius):
    # Independent SVD-based fit, with the original seed and transformed abscissa.
    z=(w-seed)/radius
    poly=Polynomial.fit(z,r-.5,3,domain=[-1.,1.])
    d=poly.deriv()
    roots=[a.real for a in d.roots() if abs(a.imag)<1e-12 and z.min()<a.real<z.max() and d.deriv()(a.real)<0]
    check(len(roots)==1 and max(d.deriv()(z.min()),d.deriv()(z.max()))<0,'invalid refit')
    return seed+radius*roots[0]

def influence(t):
    paired=t['paired'].query('order==32').groupby(TAG)
    vs=t['vertices'].groupby(TAG)
    ms=t['midpoint'].groupby(TAG)
    cs=t['crossings'].groupby(TAG)
    rows=[]
    for key,sub in t['summary'].groupby(TAG):
        s=sub.iloc[0]
        vv=vs.get_group(key).dropna(subset=['peak','midpoint_slope'])
        mm=ms.get_group(key)
        cc=cs.get_group(key)
        v=vv[vv.primary==1].iloc[0]
        check(len(vv)==s.valid_fits and len(mm)==6 and len(cc)==2,'counts')
        check(v.peak==s.peak and v.cross==s.cross and v.rho==s.rho==s.peak/s.cross,'primary')
        check(s.rho_min==vv.peak.min()/cc.upper.max() and s.rho_max==vv.peak.max()/cc.lower.min(),'range')
        slopes=[*vv.midpoint_slope,*mm.slope]
        state='above' if min(slopes)>0 and s.rho_min>.5 else 'below' if max(slopes)<0 and s.rho_max<.5 else 'mixed'
        check(s.status==state,'sign')
        g=paired.get_group(key).sort_values('width')
        band=g[(g.width-v.seed).abs()<=v.radius+1e-12]
        w,r=band.width.to_numpy(),band[s.side].to_numpy()
        check(len(w)==v['count'] and v.degree==3 and v.order==32,'primary band')
        p=cubic(w,r,v.seed,v.radius)
        check(abs(p-v.peak)<1e-13,'cubic reproduction')
        for j,removed in enumerate(w):
            keep=np.arange(len(w))!=j
            pk=cubic(w[keep],r[keep],v.seed,v.radius)
            rows.append(dict(**dict(zip(TAG,key)),side=s.side,seed=v.seed,radius=v.radius,
               omitted=removed,original_return=r[j],cross=s.cross,primary_rho=s.rho,
               peak_loo=pk,rho_loo=pk/s.cross,delta_rho=pk/s.cross-s.rho,full_fit_error=p-v.peak))
    q=pd.DataFrame(rows)
    q['most_influential']=0
    q.loc[q.delta_rho.abs().groupby([q[x] for x in TAG]).idxmax(),'most_influential']=1
    print('Single deletions',len(q),'maximum full fit discrepancy',q.full_fit_error.abs().max())
    print(q.query('most_influential==1')[TAG+['omitted','primary_rho','rho_loo','delta_rho']].to_string(index=False))
    for k,sub in q.groupby('x'):
        b=t['midpoint'].query('x==@k')
        a=t['vertices'].query('x==@k').dropna(subset=['midpoint_slope'])
        print(k,'direct +',sum(b.slope>0),'/',len(b),'fitted +',sum(a.midpoint_slope>0),'/',len(a),
              'single deletions +',sum(sub.rho_loo>.5),'/',len(sub),'range',sub.rho_loo.min(),sub.rho_loo.max())
    q.to_csv(BASE/'influence.csv',index=False)
    return q

def probe_table(t):
    p=table(BASE/'tolerance_probe.csv')
    check(len(p)==36 and not p.duplicated(SCAN+['width','tol']).any(),'probe coverage')
    check(set(p.tol)=={2e-13,2e-14,2e-15} and set(p.n)=={1024} and set(p.order)=={32},'probe settings')
    merged=p.merge(t['paired'],on=SCAN+['width'],suffixes=('_local','_original'),validate='m:1')
    check(len(merged)==len(p),'probe widths')
    for k in ('forward','backward','even'):
        mask=merged['vm_'+k].notna()
        check((merged.loc[mask,'vm_'+k]==merged.loc[mask,k+'_original']).all(),k)
    rows=[]
    for x,m,lo,hi in [(16001,'reference',.0055,.006),(16001,'back',.0065,.007),(14977,'back',None,.003)]:
        sub=p[(p.x==x)&(p.model==m)]
        line=[f'{x} · {m}',f'R−({hi:.4f}) − R−({lo:.4f})' if lo else 'E(0.0030)']
        for tol,pre in [(2e-13,'vm_'),(2e-13,''),(2e-14,''),(2e-15,'')]:
            data=sub[sub.tol==tol].set_index('width')
            val=(data.at[hi,pre+'backward']-data.at[lo,pre+'backward']) if lo else data.at[hi,pre+'even']
            line.append(val*1e6)
        print('Probe ×1e6',line)
        rows.append('<tr><th>'+line[0]+'</th><td>'+line[1]+'</td>'+''.join(
            f'<td class="{"up" if v>0 else "down"}">{v:+.4f}</td>' for v in line[2:])+'</tr>')
    print('Maximum achieved stationarity residual',p.groupby('tol').worst_stationarity.max().to_dict())
    return '\n'.join(rows)

def board(t,loo,probe):
    html=(VM/(BOARD+'.html')).read_text()
    raw=html.split('const data=')[1].split(',mode=')[0]
    cases=json.loads(raw)
    check(len(cases)==len(t['summary']),'embedded cases')
    source=t['paired'].query('order==32').groupby(TAG)
    cases_seen=set()
    for c in cases:
        k=tuple(c[j] for j in TAG)
        cases_seen.add(k)
        a=source.get_group(k).sort_values('width')
        check(c['rows']==a[['width','forward','backward']].to_dict('records'),'embedded samples')
        s=t['summary'].set_index(TAG).loc[k]
        check(all(c[j]==s[j] for j in ['peak','cross','rho','review','status','side']),'embedded estimates')
        b=loo.groupby(TAG).get_group(k)
        c['drops']=b[['omitted','rho_loo','delta_rho','most_influential']].to_dict('records')
        c['plus']=int((t['midpoint'].groupby(TAG).get_group(k).slope>0).sum())
    check(len(cases_seen)==27,'case coverage')
    html=html.replace(raw,json.dumps(cases,allow_nan=False,separators=(',',':')),1)
    def replace(src,target):
        nonlocal html
        check(html.count(src)==1,src)
        html=html.replace(src,target)
    replace('</style>',(BASE/'board.css').read_text()+'</style>')
    replace('<h1>The three crossings</h1>', '<h1>One crossing in each scan</h1>')
    replace('Matched forward and backward recovery. The search tests both sides before selecting an orientation.',
            'All 54 paired scans select one side. Only 14979 clears every test for a peak beyond half the crossing width.')
    replace('Width ratio ρ', 'Primary ρ')
    replace("fill:'transparent'","fill:'white',opacity:0,'pointer-events':'all'")
    replace('Vertical markers · estimated peak and crossing','P · fitted peak    C · refined crossing')
    replace('Teal dot · measured peak.', 'Teal dot · fitted peak.')
    replace('111-23*Math.asinh(t/5)','117-21*Math.asinh(t/5)')
    replace('[-1500,-300,-50,-10,0,10,50]', '[-1500,-300,-50,-10,0,10,50,150]')
    replace('<footer>',(BASE/'review_panels.html').read_text().replace('@ROWS@',probe).replace('@CHART@',profiles(table(BASE/'tolerance_probe.csv')))+'<footer>')
    replace('function draw(){',(BASE/'review_plots.js').read_text()+'\nfunction draw(){')
    replace("let a=$('compare');a.replaceChildren();","sensitivity(c,r);let a=$('compare');a.replaceChildren();")
    replace("c.n===(old?1024:4096)", "c.n===4096")
    replace("textContent=c.model+' · '+c.n+' panels'", "textContent=c.model+' · '+c.n+' panels · order 32'")
    replace("Direct slope at half crossing", "Slope at C/2")
    replace("'ρ range '", "'Fit range for ρ '")
    replace('VM measurements</span>', 'VM data · reviewed</span>')
    (BASE/(BOARD+'_measured.html')).write_text(html)
    print('Board verified against CSV',len(cases),'cases',sum(len(q['rows']) for q in cases),'pairs')

if __name__=='__main__':
    data=read()
    scan_checks(data)
    loo=influence(data)
    board(data,loo,probe_table(data))
