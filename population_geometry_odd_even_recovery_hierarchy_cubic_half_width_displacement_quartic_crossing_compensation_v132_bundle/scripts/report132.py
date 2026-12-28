"""CSV dictionary, review report and self-contained HTML board."""
import csv,json,sys
from pathlib import Path
from collections import defaultdict
R=Path(__file__).resolve().parents[1]
F=dict(x='source mask',y='target mask',n='arc panels, 0 for controls',model='coefficient case',width='full window width',order='Gauss order',entry='left root',exit='right root',delta='critical drift minus drift',drift='signed observer drift',forward='post-exit delay divided by w',backward='pre-entry recovery distance divided by w',odd='(forward minus backward) / 2',even='(forward plus backward minus 1) / 2',odd_scaled='odd / w',even_scaled='even / w²',odd_res='odd minus K w + U w³ prediction',even_res='even minus Q w² + V w⁴ prediction',f_error='absolute forward imbalance / deficit',b_error='absolute backward imbalance / deficit',level_gap='absolute difference of endpoint drift levels',bad_sign='sign probe errors at this window',lower='inclusive lower fit width',upper='inclusive upper fit width',degree='fit degree in squared width',count='paired samples used',K='linear coefficient',Q='quadratic coefficient',U='cubic coefficient',V='quartic coefficient',odd_max='maximum absolute residual of scaled odd fit',even_max='maximum absolute residual of scaled even fit',term='K, Q, U or V',prior='local-law prediction',minimum='smallest fitted coefficient',maximum='largest fitted coefficient',status='agree, opposite or mixed with zero included',step='five-point spacing',peak='maximum width',cross='half crossing width',rho='peak / cross',shift='rho minus 0.5',displacement='peak minus cross/2',half_slope='forward ratio derivative at cross/2',half_curvature='second derivative at cross/2',curvature='quartic vertex curvature',peak_R='forward ratio at estimated peak',cross_gap='forward ratio at crossing minus half',rho_newton='single Newton prediction of rho from the midpoint slope',cross_slope='derivative at crossing',cubic_shift='leading shift −U K/(8 Q²)',pred_peak='predicted peak width',pred_cross='predicted crossing width',pred_rho='predicted peak / crossing',peak_error='measured peak minus predicted',cross_error='measured crossing minus predicted',rho_error='measured rho minus predicted',peak_term='peak_error / measured crossing',cross_term='−pred_rho × cross_error / measured crossing',cancel='fraction of opposing contributions cancelled in absolute terms',peaks='sampled maxima at highest order',crossings='sampled crossings at highest order',rho_min='minimum across peak estimates and matching upper bracket ends',rho_max='maximum across peak estimates and matching lower bracket ends',slope_min='minimum half slope estimate',slope_max='maximum half slope estimate',peak_span='peak width range',cross_span='crossing midpoint range',rho_diff='primary rho minus v131 primary rho',agreement='number of terms whose fitted signs all agree with prior',order_gap='largest absolute direction ratio change over grid between orders',max_error='maximum normalized imbalance',max_edge='maximum normalized endpoint rate',bad_signs='total sign errors over orientation and order evaluations',evaluations='distinct width/order/side calls',prior_review='flag inherited from v131',review='v132 numerical review flag',solves='paired stationary solves',max_prediction='largest predictor deviation',max_stationarity='largest absolute stationary residual',min_speed='smallest arc speed',min_curvature='smallest absolute crest curvature',max_law='largest absolute v124 identity residual')
base='x y model n'
specs={
'paired':('width order','entry exit delta drift forward backward odd even odd_scaled even_scaled odd_res even_res f_error b_error level_gap bad_sign'),
'fits':('order lower upper degree','count K Q U V odd_max even_max'),
'signs':('term','prior minimum maximum status'),
'events':('order step','peak cross lower upper rho shift displacement half_slope half_curvature curvature peak_R cross_gap rho_newton cross_slope cubic_shift'),
'compensation':('order step degree','pred_peak pred_cross pred_rho peak_error cross_error rho_error peak_term cross_term cancel'),
'summary':('','K Q U V peaks crossings peak cross rho rho_min rho_max slope_min slope_max peak_span cross_span rho_diff agreement order_gap max_error max_edge bad_signs evaluations prior_review review'),
'guards':('','solves max_prediction max_stationarity min_speed min_curvature max_law')}
def schema():
    tables={}
    for name,(pk,cols) in specs.items():
        keys=(base+' '+pk).split()
        fields={k:F[k] for k in keys+cols.split()}
        if name=='events':fields.update(lower='crossing bracket lower end',upper='crossing bracket upper end')
        if name=='compensation':fields['degree']='truncation order in w'
        if name=='summary':
            for j in 'KQUV':fields[j]='v131 prior or control '+fields[j]
        tables[name+'.csv']=dict(key=keys,columns=fields)
    return dict(tables=tables,source='scripts/inspect_population_geometry_v132.py using verified v110–v131 lineage or analytic controls',units='Geometric EF frame weight f. Normalized widths and ratios. Drift per f. Slope per width, curvature per squared width.',filters='All cases retained. Summary uses Gauss order 32 and peak step 0.003. Events require a unique sampled pair per order. Compensation rows require an in-band pair in the prediction.',missing='Empty means unavailable, including unmatched events, undefined cancellation fractions, absent historical comparisons and zero denominators. No guard rows in controls.')
def board(cases,mode,path):
    raw=(R/'scripts/template132.html').read_text()
    path.write_text(raw.replace('@MODE@',mode).replace('@DATA@',json.dumps(cases,allow_nan=False,separators=(',',':'))))
def preview():
    H=R/'inputs/v131'
    def read(f):
        with f.open() as fp:return list(csv.DictReader(fp))
    old=read(H/'scan.csv');theory=read(H/'local_law.csv')
    check=read(R/'preview/preflight.csv')[-1]
    cases=[]
    for a in read(H/'summary.csv'):
        def match(b):return all(a[k]==b[k] for k in base.split())
        t=next(b for b in theory if match(b) and float(b['radius'])==.125)
        z=dict(x=int(a['x']),y=int(a['y']),model=a['model'],n=int(a['n']),prior_review=int(a['review']),
               **{k:float(t[k]) for k in 'KQUV'},rho=float(a['rho']) if a['rho'] else None)
        z['rows']=[dict(width=float(b['width']),forward=float(b['ratio'])) for b in old if match(b) and b['order']=='24']
        if match(check):z['check']={k:float(check[k]) for k in ('width','forward','backward','odd','even')}
        z['errors']=[]
        if z['rho']:
            for d,pk,c in [(2,'peak_pred','cross_pred'),(3,'wp','wc'),(4,'wp4','wc4')]:
                p0,c0=[float((a if d==2 else t)[k]) for k in (pk,c)]
                cross=float(a['cross_w']);u=(float(a['peak_w'])-p0)/cross;b=-(p0/c0)*(cross-c0)/cross
                z['errors'].append(dict(degree=d,peak_term=u,cross_term=b,rho_error=u+b))
        cases.append(z)
    board(cases,'v131 preview',R/'preview/population_geometry_v132_parity_v131_preview.html')
def save(out,dest,demo):
    dest.mkdir()
    for name,sp in schema()['tables'].items():
        with (dest/name).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=sp['columns']);wr.writeheader();seen=set()
            for row in out[name[:-4]]:
                if set(row)!=set(sp['columns']):raise ValueError(name)
                ident=tuple(row[k] for k in sp['key'])
                if ident in seen:raise ValueError(ident)
                seen.add(ident);wr.writerow(row)
    mode='Analytic controls' if demo else 'VM measurements'
    cases=[]
    for a in out['summary']:
        def select(name):return [r for r in out[name] if all(a[k]==r[k] for k in base.split())]
        cases.append(dict(**a,rows=[r for r in select('paired') if r['order']==32],signs=select('signs'),
            errors=[r for r in select('compensation') if r['order']==32 and r['step']==.003]))
    board(cases,mode,dest/'population_geometry_v132_parity.html')
    meta=dict(python=sys.version,synthetic=demo,rows={k:len(out[k]) for k in specs})
    (dest/'run_report.json').write_text(json.dumps(meta,indent=2))
    def fmt(x):return '—' if x is None else f'{x:.9g}'
    lines=['# Population Geometry v132 | '+mode,'','## Parity and half-width shift','',
       '|Source|Model|Panels|K Q U V|ρ|Min midpoint slope|Max midpoint slope|Prior flag|New flag|','|---|---|---:|---|---:|---:|---:|---:|---:|']
    for z in cases:
        marks=' '.join('+' if r['minimum']>0 else '−' if r['maximum']<0 else '?' for r in z['signs'])
        lines.append('|{x}|{model}|{n}|'.format(**z)+marks+'|'+'|'.join(fmt(z[k]) for k in 'rho slope_min slope_max prior_review review'.split())+'|')
    lines+=['','## Error cancellation at order 32 and step 0.003','',
        '|Source|Model|Panels|Degree|Peak term|Cross term|Net ρ error|Cancellation|','|---|---|---:|---:|---:|---:|---:|---:|']
    for z in cases:
        for a in z['errors']:
            lines.append('|{x}|{model}|{n}|{degree}|'.format(**a)+'|'.join(fmt(a[k]) for k in 'peak_term cross_term rho_error cancel'.split())+'|')
    lines+=['','## Interpretation','',f"{sum(z['review'] for z in cases)} configurations flagged among {len(cases)}. All four fitted signs agree with the prior in {sum(z['agreement']==4 for z in cases)} cases.",
        '','Signs summarize 12 overlapping numerical fits per configuration. A question mark indicates a range containing zero. See signs.csv for disagreements with prior signs. A positive midpoint slope means recovery is locally increasing at half the measured crossing width. Compare the stencil range before attributing the shift to an expansion order. The reverse side is a geometric continuation at the same drift.']
    if demo:lines+=['','The examples are analytic controls. No population data were used.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':
    (R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
    preview()
