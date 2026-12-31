"""Reproduce the v130 measured review with Python 3.10+, pandas and numpy."""
from pathlib import Path
import math, json, hashlib, sys, re
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
v=root/'population_geometry_v130'
def verify(manifest):
    for line in (v/manifest).read_text().splitlines():
        h,f=line.split(maxsplit=1)
        if hashlib.sha256((v/f).read_bytes()).hexdigest()!=h:raise ValueError(f)
verify('SOURCE_SHA256.txt')
verify('output_sha256.txt')
def csv(file,**kwargs):return pd.read_csv(v/(file+'.csv'),float_precision='round_trip',**kwargs)
r=csv('recovery')
g=csv('guards')
meta=json.loads((v/'run_report.json').read_text())
assert not meta['synthetic']
schema=json.loads((v/'csv_dictionary.json').read_text())
for name,s in schema['tables'].items():
    t=csv(name[:-4]); assert len(t)==meta['rows'][name] and not t.duplicated(s['key']).any()
    assert set(s['columns'])==set(t)
key=['x','y','model','n']
idx=key+['delta']
pairs={(int(x),m,int(n)):int(s) for x,m,n,s in re.findall(r'V130 (\d+) (\w+) panels (\d+) pairs (\d+)',(v/'population_geometry_v130.log').read_text())}
assert len(pairs)==27 and all(pairs[z.x,z.model,z.n]==z.solves for z in g.itertuples())
assert len(r)==351 and r.groupby(key).size().eq(13).all() and r.delta.nunique()==13
assert np.max(abs(r.width-(r.exit-r.entry)))<1e-15
assert np.max(abs(r.loss/(r.cubic*r.width**3)-1))<2e-15
assert np.max(abs(r.return_f-r.exit-r.width*r.ratio))<1e-15
assert np.max(abs(r.half_error-r.ratio+.5))<1e-15
assert ((r.residual.gt(1e-6)|r.last_gap.gt(1e-6)|r.endpoint.gt(1e-3)|r.cubic_gap.gt(1e-5)|r.sign_errors.gt(0))==r.review).all()
qd=csv('quadrature').sort_values('order').groupby(idx)
last=qd.tail(1).set_index(idx).sort_index()
for c in ['order','cubic','ratio','residual']:assert last[c].equals(r.set_index(idx).sort_index()[c])
assert all(z in [(12,24,36),(12,24,36,60,96)] for z in qd.order.agg(tuple))
crit=csv('inputs/critical').set_index(key)
orig=csv('inputs/birth').set_index(idx).sort_index()
for c in ['entry','exit','drift']:assert orig[c].equals(r.set_index(idx).sort_index()[c])
path=csv('inputs/path',usecols=key+['frame','vp','vm','kp','km'])
fit=csv('fits')
bands=fit.set_index(key)
d=[];checks=[]
for k,w in r.groupby(key):
    for h in bands.loc[[k]].itertuples():
        a=w.loc[w.delta.between(h.lower,h.upper)]
        p=np.polyfit(np.log(a.width),np.log(a.loss),1)[0]
        m,b=np.polyfit(a.width,a.ratio,1)
        assert len(a)==h.count and int(a.review.sum())==h.review
        assert np.allclose([p,m,b],[h.exponent,h.slope,h.intercept],rtol=0,atol=2e-11)
    u=path.set_index(key).loc[[k]]
    c=crit.loc[k]; lam=c.critical
    f=u.frame; t=f-c.critical_f; a=u.vp; b=u.vm
    gain=np.exp(lam*(f-1.625))
    om=np.degrees(gain*(a*u.km-b*u.kp+lam*a*b)/(a*a+(gain*b)**2))
    ts=[]
    for hw,degree in [(.0625,8),(.09375,10),(.125,12),(.15625,12)]:
        i=abs(t)<=hw
        e=np.polynomial.polynomial.polyfit(t[i]/hw,om[i],degree)/hw**np.arange(degree+1)
        K=-3*e[3]/(16*e[2]); Q=4*K*K-3*e[4]/(20*e[2])
        ts.append((K,Q))
        checks.append(dict(zip(key,k),radius=hw,degree=degree,points=int(i.sum()),A=e[2],B=e[3],E=e[4],K=K,Q=Q))
    K,Q=ts[2]
    a=w.loc[w.delta.between(.0001,.0032)]
    obs=a.half_error.to_numpy()
    linear=a.width.to_numpy()*K
    quadratic=linear+Q*a.width.to_numpy()**2
    def rmse(x):return np.mean(x*x)**.5
    kvm=w.asym_prediction.iloc[0]
    z=w[w.delta==.001].iloc[0];z2=w[(w.delta>.003)&(w.delta<.004)].iloc[0]
    pos=-K/Q if K>0 and Q<0 else None
    d.append(dict(zip(key,k),K=K,Q=Q,K_VM=kvm,K_span=np.ptp([x[0] for x in ts]),Q_span=np.ptp([x[1] for x in ts]),
        ratio_low=z.ratio,ratio_high=z2.ratio,cross=int(z.half_error*z2.half_error<0),
        predicted_width=pos,predicted_delta=(pos/c.width_C)**2 if pos else None,
        predicted_peak_width=pos/2 if pos else None,predicted_peak_ratio=.5-K*K/(4*Q) if pos else None,
        linear_rmse=rmse(obs-linear),quadratic_rmse=rmse(obs-quadratic),max_deviation=max(abs(obs-quadratic)),
        Q_observed_1e3=(z.half_error-K*z.width)/z.width**2))
d=pd.DataFrame(d)
d.to_csv(root/'second_order.csv',index=False)
pd.DataFrame(checks).to_csv(root/'jet_sensitivity.csv',index=False)
summary=[]
for delta,w in r.groupby('delta'):
    summary.append(dict(delta=delta,n_windows=len(w),review=int(w.review.sum()),extended=int(w.order.eq(96).sum()),
        below=int(w.ratio.lt(.5).sum()),above=int(w.ratio.gt(.5).sum()),ratio_min=w.ratio.min(),ratio_max=w.ratio.max(),
        max_last_gap=w.last_gap.max(),max_grid_ratio=w.grid_ratio.max(),max_abs_cubic_rel=w.cubic_rel.abs().max()))
pd.DataFrame(summary).to_csv(root/'resolution.csv',index=False)
b=fit[fit.lower==1e-6]
print(b[['intercept','exponent','slope_gap','max_cubic_rel']].agg(['min','max']).to_string())
print(d.groupby('x').agg({'Q':['min','max'],'K':['min','max'],'cross':'sum','predicted_delta':['min','max'],'predicted_peak_ratio':['min','max']}).to_string())
print(d.query('model=="reference" and n==4096').T)
print('absolute ranges',d[['linear_rmse','quadratic_rmse','max_deviation','Q_span','K_span']].agg(['min','max']).to_string())
print('min improvement',min(d.linear_rmse/d.quadratic_rmse),'max K diff',abs(d.K_VM-d.K).max())
print('review, errors, old missing, extended, guards',r.review.sum(),r.sign_errors.sum(),r.old_ratio.isna().sum(),r.order.eq(96).sum(),g.solves.sum())
print('v129 missing')
print(r[r.old_ratio.isna()][key+['delta','ratio','review','residual','last_gap']].to_string(index=False,float_format=lambda x:f'{x:.10g}'))
print('reviewed band, signs',(b.asym_prediction*b.slope>0).sum(),r.loc[r.delta.between(1e-6,1e-4)].eval('half_error*asym_prediction>0').sum())
print('Python',sys.version,'pandas',pd.__version__,'numpy',np.__version__)
# Keep the original VM viewer intact. Add a comparison on the measured width axis.
html=(v/'population_geometry_v130_half_recovery.html').read_text()
cases=json.loads(html.split('const cases=',1)[1].split(';\n',1)[0])
assert len(cases)==27
for case in cases:
    sub=d.set_index(key).loc[tuple(case[j] for j in key)]
    case.update(K=sub.K,Q=sub.Q)
    assert len(case['rows'])==13
    for pt in case['rows']:
        assert len(pt['curve'])==65
        assert pt['ratio']==r.set_index(idx).loc[tuple(pt[j] for j in idx),'ratio']
html=re.sub(r'const cases=.*?;\n','const cases='+json.dumps(cases,allow_nan=False,separators=(',',':'))+';\n',html,count=1)
html=html.replace('VM measurements','VM measurements · reviewed').replace('a.x===16001&&a.model===\'reference\'&&a.n===1024',"a.x===14979&&a.model==='reference'&&a.n===4096").replace('value="6" step','value="4" step')
html=html.replace('<article><div class="row"><h2>One window', '''<article>
<small>Finite width &nbsp; / &nbsp; exploratory second order</small>
<h2 id="story"></h2>
<p id="info"></p>
<div id="detail"></div>
<p style="display:flex;flex-wrap:wrap;gap:6px 20px"><b style="color:#00786e">● VM samples</b><b style="color:#285a9e">━ Local quadratic prediction</b><b style="color:#c35427">┄ Linear prediction</b><span>Vertical axis in millionths of a window relative to half</span></p>
<p style="margin-top:8px" id="detailtext"></p>
</article>
<article><div class="row"><h2>One window''')
js="""
function detail(c,q){
 const host=el('detail');host.replaceChildren();
 const g=put(host,'svg',{viewBox:'0 0 920 280',role:'img','aria-label':'Measured offset from half versus width with first and second order predictions'});
 const wMax=.065,K=c.K,Q=c.Q,sim=w=>1e6*w*(K+Q*w),pts=c.rows.filter(r=>r.delta>=1e-5&&r.width<=wMax);
 const top=K>0?260:100,bot=K>0?-300:-1850;
 const x=w=>76+810*w/wMax,y=p=>228-206*(p-bot)/(top-bot);
 for(let i=0;i<7;i++){const w=i*.01;line(g,x(w),22,x(w),228,'#e6ecf0');lab(g,x(w),249,w.toFixed(2),'middle',ink,13)}
 for(let j of (K>0?[-300,-200,-100,0,100,200]:[-1800,-1500,-1200,-900,-600,-300,0])){
  line(g,76,y(j),886,y(j),j===0?ink:'#dce4ea',j===0?1.5:1);
  lab(g,66,y(j)+4,String(j),'end',ink,13)}
 lab(g,76,15,'10⁶ (R − ½)','start',ink,13);lab(g,481,271,'Window width w','middle',ink,14);
 const lx=K>0?Math.min(wMax,top/(1e6*K)):wMax;
 line(g,x(0),y(0),x(lx),y(lx*1e6*K),orange,2,'6 4');
 for(let i=1;i<=160;i++){let a=wMax*(i-1)/160,b=wMax*i/160;line(g,x(a),y(sim(a)),x(b),y(sim(b)),blue,2.4)}
 if(K>0){
  let h=-K/Q;line(g,x(h),28,x(h),226,'#566b81',1.3,'4 4');
  lab(g,x(h)-7,33,'Predicted crossing · w ≈ '+h.toFixed(5),'end',ink,13);
 }
 for(let r of pts){
  let v=1e6*(r.ratio-.5),u=x(r.width),p=y(v);
  if(r===q)put(g,'circle',{cx:u,cy:p,r:10,fill:'none',stroke:mint,'stroke-width':1.4});
  const dot=put(g,'circle',{cx:u,cy:p,r:5,fill:mint,stroke:'white','stroke-width':1.3});
  put(dot,'title',{},'δ = '+exp(r.delta)+'  R = '+r.ratio.toFixed(9));
 }
 el('story').textContent=K>0?'The return crosses half a window':'The return stays below half in this view';
 el('info').textContent='R ≈ ½ '+(K>0?'+ ':'− ')+Math.abs(K).toFixed(6)+' w − '+Math.abs(Q).toFixed(6)+' w². Coefficients from the critical rate on the v128 path. The curve uses no fit to the measured return ratios.';
 el('detailtext').textContent='Detail shows δ ≥ 10⁻⁵ and w ≤ 0.065. '+(pts.includes(q)?'Selected sample · offset '+(1e6*(q.ratio-.5)).toFixed(2)+' · quadratic estimate '+sim(q.width).toFixed(2)+'.':'Selected sample outside this detail. All 13 windows appear below.')+(K>0?' The crossing marker is an estimate between samples.':'');
}
"""
html=html.replace('function draw(){',js+'\nfunction draw(){').replace('const xs=p.map','detail(c,q);\n const xs=p.map')
(root/'population_geometry_v130_half_recovery_measured.html').write_text(html)
