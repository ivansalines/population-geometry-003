"""Lightweight review using only the VM tables. Run from the measured bundle."""
from pathlib import Path
import numpy as np,pandas as pd,sys,json,hashlib
root=Path(__file__).resolve().parent
v=root/'population_geometry_v132'
for name in ['SOURCE_SHA256.txt','output_sha256.txt']:
    for line in (v/name).read_text().splitlines():
        h,f=line.split(maxsplit=1)
        if hashlib.sha256((v/f).read_bytes()).hexdigest()!=h:raise ValueError(f)
meta=json.loads((v/'run_report.json').read_text())
assert not meta['synthetic']
tables={}
for name,sp in json.loads((v/'csv_dictionary.json').read_text())['tables'].items():
    a=pd.read_csv(v/name,float_precision='round_trip')
    assert set(a.columns)==set(sp['columns']) and not a.duplicated(sp['key']).any()
    assert len(a)==meta['rows'][name[:-4]]
    tables[name[:-4]]=a
p,f,s,e,c,g,signs=[tables[j] for j in ('paired','fits','summary','events','compensation','guards','signs')]
keys=['x','y','model','n'];key=keys+['order']
def same(a,b,tol=2e-14):
    assert np.max(abs(a-b))<tol
assert len(p)==1674 and len(s)==27 and len(e)==54 and len(f)==324
same(p.forward-.5,p.even+p.odd)
same(p.backward-.5,p.even-p.odd)
same(p.exit-p.entry,p.width)
same(e.peak/e.cross,e.rho)
same(e.displacement,e.peak-.5*e.cross)
same(e.rho_newton,.5-e.half_slope/(e.cross*e.half_curvature))
same(c.peak_term+c.cross_term,c.rho_error)
same(c.cancel,1-abs(c.peak_term+c.cross_term)/(abs(c.peak_term)+abs(c.cross_term)))
assert (e.lower<=e.cross).all() and (e.cross<=e.upper).all()
assert p.bad_sign.sum()==0 and s.bad_signs.sum()==0
assert (p.even<0).all()
print('Python',sys.version,'NumPy',np.__version__,'pandas',pd.__version__)
print('solves',g.solves.sum(),'review flags',s.review.sum(),'prior',s.prior_review.sum())
print('sign agreement',pd.crosstab(signs.term,signs.status))
print(s[['rho','rho_min','rho_max','max_error','order_gap']].agg(['min','max']).to_string(float_format=lambda z:f'{z:.10g}'))
print(e[['rho','half_slope','rho_newton','displacement','curvature','cross_slope']].agg(['min','max']).to_string(float_format=lambda z:f'{z:.10g}'))
rows=[];effects=[];fit_checks=[]
for ident,a in p.groupby(key):
    a=a.sort_values('width')
    assert len(a)==31
    d=dict(zip(key,ident));w=a.width.to_numpy()
    idx=np.sign(a.odd.to_numpy());assert np.all(idx==idx[0])
    found=[]
    for side in ['forward','backward']:
        z=a[side].to_numpy()-.5;ix=np.where(z[:-1]*z[1:]<0)[0]
        if len(ix)==0:
            assert max(z)<0
            continue
        assert len(ix)==1
        found.append(side);i=ix[0];j=np.argmax(z)
        assert z[i]>0>z[i+1]
        assert np.all(np.diff(z[:j+1])>0) and np.all(np.diff(z[j:])<0)
        rows.append(dict(**d,side=side,lo=w[i],hi=w[i+1],offset_lo=z[i],offset_hi=z[i+1],
            root_linear=w[i]-z[i]*(w[i+1]-w[i])/(z[i+1]-z[i]),peak_sample=w[j],
            peak_offset=z[j],peak_interior=int(0<j<len(a)-1),inactive_max=(a['forward' if side=='backward' else 'backward']-.5).max()))
    assert len(found)==1
    # Finite-width fit sensitivity. Compare the scaled and unscaled even residuals.
    for r in f.set_index(key).loc[[ident]].itertuples():
        b=a[a.width.between(r.lower,r.upper)]
        t=b.width.to_numpy();deg=r.degree
        for col,j,l in [('odd_scaled','K','U'),('even_scaled','Q','V')]:
            co=np.polynomial.Polynomial.fit(t*t,b[col].to_numpy(),deg).convert().coef
            fit_checks.append(max(abs(co[0]-getattr(r,j)),abs(co[1]-getattr(r,l))))
        weighted=np.polynomial.Polynomial.fit(t*t,b.even_scaled.to_numpy(),deg,w=t*t).convert().coef
        effects.append(dict(**d,lower=r.lower,upper=r.upper,degree=deg,Q_scaled=r.Q,V_scaled=r.V,
                    Q_raw=weighted[0],V_raw=weighted[1]))
assert max(fit_checks)<1e-10
for k,b in f.groupby(keys):
    for j in 'KQUV':
        a=signs.set_index(keys+['term']).loc[k+(j,)]
        same(a.minimum,b[j].min());same(a.maximum,b[j].max())
        assert a.status==('mixed' if a.minimum<=0<=a.maximum else 'agree' if a.minimum*a.prior>0 else 'opposite')
r=pd.DataFrame(rows);r.to_csv(root/'orientation.csv',index=False)
h=pd.DataFrame(effects);h.to_csv(root/'even_sensitivity.csv',index=False)
print('largest coefficient recomputation discrepancy',max(fit_checks))
print(r.groupby(['x','side','lo','hi']).agg({'n':'size','offset_lo':'min','offset_hi':'max','root_linear':['min','max'],'peak_sample':['min','max'],'peak_interior':'sum','inactive_max':'max'}).to_string())
print('positive V by degree',h[['degree','V_scaled','V_raw']].assign(V_scaled=h.V_scaled.gt(0),V_raw=h.V_raw.gt(0)).groupby('degree').sum())
for column in ['V_scaled','V_raw']:
    m=h.groupby(keys)[column].max().lt(0)
    print(column,'all negative by bridge',m.groupby(level=0).sum())
print('order comparison for ratios and crossings')
for q in [c,c[(c.order==32)&(c.step==.003)]]:
    for t in ['cross_error','peak_error','rho_error']:
        comp=q.pivot(index=key+['step'],columns='degree',values=t).abs()
        print(t,'quartic improves',sum(comp[4]<comp[3]),'of',len(comp),'MAE',comp.mean().to_dict())
print('even and odd sensitivity',p.groupby('x').agg({'even':['min','max'],'odd':['min','max']}).to_string())
print('central forward',e.query('model=="reference" and n==4096 and order==32 and step==0.003').T.to_string())
# Build a signed overview of both directions from the embedded order-32 values.
html=(v/'population_geometry_v132_parity.html').read_text()
cases=json.loads(html.split('const data=',1)[1].split(',mode=',1)[0])
assert len(cases)==27
for case in cases:
    idx=tuple(case[k] for k in keys)
    b=p.set_index(key).loc[[idx+(32,)]].sort_values('width')
    assert len(b)==len(case['rows'])==31
    for tag in ['width','forward','backward','odd','even']:
        same(b[tag].to_numpy(),np.array([j[tag] for j in case['rows']]))
html=html.replace('Odd and even recovery','Which side crosses half?').replace('No matched peak and crossing in the sampled band.','The VM only refined forward events. See the backward crossing bracket above.').replace('Where the ratio error comes from','Forward width ratio · error contributions').replace('Width ratio ρ','Forward ρ')
html=html.replace('<article><div class="row"><h2>One window', '''<article>
<div class="row"><h2>Three bridges at matched resolution</h2><small>Signed offset from ½ · millionths</small></div>
<p id="which"></p>
<div class="key"><b style="color:#234e92">━ Forward</b><b style="color:#b85228">┄ Backward</b><b style="color:#087a70">▥ Sampled crossing bracket</b></div>
<div class="plot"><svg id="both" viewBox="0 0 960 362" role="img" aria-label="Three signed forward and backward recovery curves with one highlighted crossing interval on each bridge"></svg></div>
<p id="selected" style="background:#edf6f1;padding:10px 12px;border-radius:8px;font-size:14px"></p>
<p style="font-size:13px">Click a row to inspect that bridge. All rows use the same signed asinh scale to show small offsets near zero. The displayed intervals come from adjacent samples. Only the central forward event has a refined width. The first point on 16001 is at the left boundary.</p>
</article><article><div class="row"><h2>One window''')
js="""
function bracket(c){
 const a=c.rows;
 for(let side of ['forward','backward']){
  let j=a.findIndex((r,k)=>k<a.length-1&&(r[side]-.5)*(a[k+1][side]-.5)<0);
  if(j>=0)return [side,j]
 }
 throw Error('missing crossing')
}
function overview(c,i){
 let g=$('both');g.replaceChildren();let group=data.filter(z=>z.model===c.model&&z.n===c.n);
 const X=j=>156+612*j/30;
 $('which').textContent=c.model+' · '+c.n+' panels · order 32. The moving line marks the same width in every row.';
 group.forEach((q,h)=>{
 let [side,j]=bracket(q),a=q.rows,top=10+108*h,zero=top+27;
 let dev=(z,k)=>(z[k]-.5)*1e6;
 let hi=Math.max(...a.map(z=>dev(z,side))),lo=Math.min(...a.flatMap(z=>[dev(z,'forward'),dev(z,'backward')]));
 let scale=9.6;zero=top+37;
 let Y=u=>zero-Math.asinh(u/14)*scale;
 if(q===c)el(g,'rect',{x:0,y:top-4,width:959,height:103,rx:9,fill:'#f1f7fc'});
 el(g,'rect',{x:X(j),y:top,width:X(j+1)-X(j),height:95,fill:'#bfeadf'});
 lab(g,9,top+38,q.x+' → '+q.y,'start');lab(g,9,top+62,side,'start',side==='forward'?blue:rust);
 line(g,156,zero,768,zero,'#758a95');lab(g,147,zero+4,'0','end');
 line(g,X(i),top,X(i),top+95,'#607d90',1,'3 4');
 for(let k of ['forward','backward']){
 let col=k==='forward'?blue:rust;
 el(g,'polyline',{points:a.map((r,t)=>X(t)+','+Y(dev(r,k))).join(' '),fill:'none',stroke:col,'stroke-width':2.1,'stroke-dasharray':k==='forward'?'':'5 3'});
 el(g,'circle',{cx:X(i),cy:Y(dev(a[i],k)),r:4.7,fill:col,stroke:'white'});
 }
 lab(g,791,top+28,'w '+fixed(a[j].width,3)+' – '+fixed(a[j+1].width,3),'start',teal);
 lab(g,791,top+52,'F   '+fixed(dev(a[i],'forward'),2),'start',blue);
 lab(g,791,top+74,'B   '+fixed(dev(a[i],'backward'),2),'start',rust);
 let target=el(g,'rect',{x:0,y:top-4,width:959,height:103,fill:'transparent',style:'cursor:pointer'});
 target.onclick=()=>{stop();sel.value=data.indexOf(q);pos.value=j;draw()};
 if(q===c)$('selected').textContent=q.x+'   ·   '+side+' recovery moves from '+fixed(a[j][side],9)+' to '+fixed(a[j+1][side],9)+' across the shaded interval.';
 });
 for(let i=0;i<=30;i+=5)lab(g,X(i),347,fixed(c.rows[i].width,3));
}
"""
html=html.replace('function draw(){',js+'\nfunction draw(){').replace('curve(c,i);attribution(c)','overview(c,i);curve(c,i);attribution(c)').replace("pos.value=a.reduce((j,r,i)=>Math.abs(r.width-.05)<Math.abs(a[j].width-.05)?i:j,0)","pos.value=bracket(data[+sel.value])[1]")
(root/'population_geometry_v132_parity_measured.html').write_text(html)
