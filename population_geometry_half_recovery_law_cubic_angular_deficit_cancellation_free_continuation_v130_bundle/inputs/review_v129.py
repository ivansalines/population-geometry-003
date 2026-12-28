"""Reproduce the v129 recovery review. Requires Python 3.10+ and NumPy."""
from pathlib import Path
import math,csv,itertools,json,zipfile,hashlib,statistics
import numpy as np
R=Path(__file__).resolve().parent
D=R/'population_geometry_v129'
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
for row in (D/'output_sha256.txt').read_text().splitlines():
    digest,name=row.split(maxsplit=1)
    assert sha(D/name)==digest
archive=next(R.glob('*v129_bundle.zip'))
with zipfile.ZipFile(archive) as z:
    assert z.read(archive.stem+'/SOURCE_SHA256.txt')==(D/'SOURCE_SHA256.txt').read_bytes()
    for row in (D/'SOURCE_SHA256.txt').read_text().splitlines():
        digest,name=row.split(maxsplit=1)
        assert hashlib.sha256(z.read(archive.stem+'/'+name)).hexdigest()==digest
        if name.startswith('scripts/'):assert sha(D/name)==digest
def data(name):
    with (D/(name+'.csv')).open() as f:
        for r in csv.DictReader(f):
            yield {k:float(v) if k not in ('kind','model') and v else v for k,v in r.items()}
def key(r):return int(r['x']),int(r['y']),r['model'],int(r['n'])
def save(name,rows):
    with (R/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
html=(D/'population_geometry_v129_recovery.html').read_text()
raw=html.split('const cases=',1)[1].split(';\nconst el=',1)[0]
cases=json.loads(raw)
assert len(cases)==27
profiles={}
for k,g in itertools.groupby(data('profile'),key):
    a=list(g);c=next(c for c in cases if key(c)==k)
    assert len(a)==len(c['points'])==2433
    assert all(r['det']>0 and r['G1']<0 and r['frame']==(j-384)/512 for j,r in enumerate(a))
    profiles[k]=np.array([[r[u] for u in ['vp','vm','det','E']] for r in a])
    assert np.array_equal(profiles[k],np.array(c['points'])[:,1:])
    for r in c['birth']:
        assert math.isclose(r['width'],r['exit']-r['entry'])
        if r['recover'] is not None:assert math.isclose(r['lag_ratio'],(r['recover']-r['exit'])/r['width'])
    subset=[r for r in c['birth'] if 1e-7<=r['delta']<=1e-4]
    for col,name in [('width','width_power'),('loss','loss_power'),('edge_width','edge_power')]:
        slope=np.polyfit(np.log([r['delta'] for r in subset]),np.log([r[col] for r in subset]),1)[0]
        assert abs(slope-c['fit'][name])<1e-12
def integrate(rows,degree,order,stride=1):
    # Evaluate a local Lagrange polynomial around each quadrature node on the original f grid.
    T=np.array([profiles[k][::stride] for k in sorted(profiles)])
    ids=np.array([sorted(profiles).index(key(r)) for r in rows])[:,None]
    col=lambda name:np.array([r[name] for r in rows])
    nodes,weights=np.polynomial.legendre.leggauss(order)
    lam=col('drift')[:,None]
    offsets=np.arange(-degree//2+1,degree//2+1)
    assert len(offsets)==degree
    def area(start,span):
        f=start[:,None]+span[:,None]*(1+nodes)/2
        x=(f+.75)*512/stride
        j=np.rint(x).astype(int);z=x-j
        assert j.min()+offsets.min()>=0 and j.max()+offsets.max()<T.shape[1]
        vals=np.zeros((*x.shape,4))
        for t in offsets:
            w=np.ones_like(z)
            for u in offsets:
                if t!=u:w*=(z-u)/(t-u)
            vals+=w[:,:,None]*T[ids,j+t,:]
        a,b,d,e=vals.transpose(2,0,1)
        scale=np.exp(lam*(f-1.625))
        rates=np.degrees(scale*d*(1-lam*e)/(a*a+(scale*b)**2))
        return span/2*(rates@weights)
    width=col('width');loss=col('loss')
    check=-area(col('entry'),width)
    lo=np.zeros(len(rows));hi=width*2
    assert np.all(area(col('exit'),hi)>loss)
    for _ in range(38):
        mid=(lo+hi)/2
        below=area(col('exit'),mid)<loss
        lo=np.where(below,mid,lo);hi=np.where(below,hi,mid)
    return (lo+hi)/(2*width),abs(check/loss-1)
birth=list(data('birth'));assert len(birth)==351
res,err=integrate(birth,7,32)
coarse,_=integrate(birth,5,32)
small,_=integrate(birth,7,16)
half,_=integrate(birth,7,32,2)
review=[]
for i,r in enumerate(birth):
    review.append(dict(zip(('x','y','model','n'),key(r)),delta=r['delta'],direct=r['lag_ratio'],integral=res[i],return_f=r['exit']+res[i]*r['width'],angle_error_ratio=r['angle_diff']/r['loss'],loss_check=err[i],half_gap=abs(res[i]-half[i]),stencil_gap=abs(res[i]-coarse[i]),quadrature_gap=abs(res[i]-small[i])))
save('recovery_check.csv',review)
ranges=[]
for d in sorted(set(r['delta'] for r in review),reverse=True):
    rows=[r for r in review if r['delta']==d]
    v=[r['direct'] for r in rows if r['direct']!='']
    b=[r['integral'] for r in rows]
    ranges.append(dict(delta=d,returned=len(v),direct_min=min(v),direct_median=statistics.median(v),direct_max=max(v),area_min=min(b),area_median=statistics.median(b),area_max=max(b),**{u:max(r[u] for r in rows) for u in ['angle_error_ratio','loss_check','half_gap','stencil_gap','quadrature_gap']}))
save('recovery_ranges.csv',ranges)
print(np.__version__)
for c in cases:
    c['check']=[dict(delta=r['delta'],direct=r['direct'] if r['direct']!='' else None,area=float(r['integral']),err=float(r['angle_error_ratio'])) for r in review if key(r)==key(c)]
    assert len(c['check'])==13
    for p,r in zip(c['birth'],c['check']):assert p['delta']==r['delta'] and p['lag_ratio']==r['direct']
html=html.replace(raw,json.dumps(cases,separators=(',',':'),allow_nan=False))
def edit(a,b):
    global html
    assert html.count(a)==1,a
    html=html.replace(a,b)
edit('<footer>E =','''<article><h2>Return to the entry angle · refined λ = −2</h2><p id="stress"></p></article>
<section>
<article><h2>Recovery delay / window width</h2>
<p>Select a measured excess δ for the current case. This control is independent of the playback drift above.</p>
<div class="bar"><label for="depth">δ</label><input id="depth" type="range" min="0" max="12" value="10" step="1" style="flex:1;min-width:110px"><output id="excess"></output></div>
<div class="kpis"><div><small>VM · direct</small><b id="direct"></b></div><div><small>Integral estimate</small><b id="integral"></b></div><div><small>Predicted limit</small><b>0.500000</b></div></div>
<p id="note" style="margin-top:13px"></p><p id="w"></p></article>
<article><h2>Absolute distance from ½</h2><p>Orange · VM direct &nbsp; / &nbsp; Teal · integrated rate. Blank points indicate unresolved returns.</p><div id="compare"></div></article>
</section>
<footer>Integral estimates use local interpolation of v129 profiles and the VM loss, including below the sample spacing. E =''')
edit('All charts follow the uniform samples in f.', 'Playback charts follow the uniform samples in f. The comparison below uses 13 excesses from the VM tables.')
edit('function init(jump=true){',"""function compare(){
 const i=+el('depth').value, q=c.check[i],b=c.birth[i];
 el('excess').textContent=q.delta.toExponential(3);
 el('direct').textContent=q.direct===null?'Unresolved':q.direct.toFixed(7);
 el('integral').textContent=q.area.toFixed(7);
 el('note').textContent='Endpoint discrepancy / integrated loss = '+q.err.toPrecision(4)+'. Values near one indicate poor resolution of the direct estimate.';
 el('w').textContent='Width '+b.width.toPrecision(6)+' · loss '+b.loss.toPrecision(5)+'° · λ '+b.drift.toFixed(9);
 const t=c.stress.find(p=>p.drift===-2&&p.kind==='interior');
 el('stress').textContent=t?'Entry '+t.entry.toFixed(7)+' · exit '+t.exit.toFixed(7)+' · regained angle at '+t.recover.toFixed(7)+' · delay / width '+t.lag_ratio.toFixed(6):'No interior reversal at λ = −2 in this case.';
 const a=el('compare');a.replaceChildren();let g=put(a,'svg',{viewBox:'0 0 510 220',role:'img','aria-label':'Absolute recovery ratio deviation on logarithmic axes'});
 const X=j=>60+34*j,Y=e=>22-17*Math.log10(Math.max(e,1e-9));
 for(let u=0;u<=9;u+=3){
 let y=Y(10**(-u));put(g,'line',{x1:60,x2:468,y1:y,y2:y,stroke:'#cadbe3'});
 put(g,'text',{x:51,y:y+4,'text-anchor':'end',fill:ink,'font-size':12},'1e−'+u)}
 for(let j=0;j<=12;j+=2)put(g,'text',{x:X(j),y:196,'text-anchor':'middle',fill:ink,'font-size':12},'1e−'+(1+j/2));
 put(g,'text',{x:264,y:216,'text-anchor':'middle',fill:ink,'font-size':12},'Excess δ toward onset →');
 put(g,'line',{x1:X(i),x2:X(i),y1:12,y2:180,stroke:ink,'stroke-dasharray':'3 3'});
 for(let [k,col] of [['direct',red],['area',mint]]){
 let last=null;c.check.forEach((v,j)=>{if(v[k]===null){last=null;return}
 let x=X(j),y=Y(Math.abs(v[k]-.5));
 if(last)put(g,'line',{x1:last.x,y1:last.y,x2:x,y2:y,stroke:col,'stroke-width':2});
 put(g,'circle',{cx:x,cy:y,r:j===i?5.5:3.3,fill:col,stroke:'white'});last={x,y}})}
}
el('depth').oninput=compare;
function init(jump=true){""")
edit('draw(jump?first:', 'compare();draw(jump?first:')
(R/'population_geometry_v129_recovery_measured.html').write_text(html)
