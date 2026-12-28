"""Export the measured tables and generate the same offline board for all data modes."""
import csv,json,sys
from pathlib import Path
from collections import defaultdict
R=Path(__file__).resolve().parents[1]
F=dict(x='source mask',y='target mask',model='coefficient case',n='arc panels, 0 for controls',order='Gauss order',width='requested width',entry='entry weight',exit='exit weight',drift='signed observer drift',delta='critical drift minus drift',level_gap='absolute difference of endpoint drift levels',edge='largest absolute endpoint rate / width²',sign_errors='wrong sign count on ten probes',ratio='return delay in widths',offset='ratio minus 0.5',cubic='angular deficit in degrees / width³',residual='absolute return area imbalance divided by deficit',return_f='return weight',half_balance='net angular area to half divided by positive deficit, negative for delayed return',linear='K w',quadratic='K w + Q w²',Q_eff='(offset minus K w)/w²',event='zero-based index in width order within event type',step='five-point stencil spacing',seed='sampled maximum width',curvature='local second derivative of ratio versus width',left_drop='peak R minus R one step to the left',right_drop='peak R minus R one step to the right',lower='final lower width',upper='final upper width',bal_lower='signed half balance at lower',bal_upper='signed half balance at upper',slope='centered ratio derivative versus width at crossing',split_ratio='split integral ratio at order 36',split_gap='absolute split vs single integral ratio difference',split_residual='relative absolute balance error of split integral',K='first local coefficient',Q='second local coefficient',peaks='sampled interior maxima at order 24',crossings='sampled half-balance crossing brackets at order 24',paired='1 for one of each at both orders',peak_w='primary maximum width',peak_delta='drift excess at maximum',peak_R='primary maximum ratio',cross_w='primary crossing width',cross_delta='drift excess at crossing',rho='primary peak_w / cross_w',deviation='rho minus 0.5',rho_min='minimum across peak estimates and crossing bracket ends',rho_max='maximum across peak estimates and crossing bracket ends',peak_span='maximum minus minimum peak width',cross_span='absolute difference between crossing midpoints',peak_pred='quadratic predicted maximum width',cross_pred='quadratic predicted positive crossing width',peak_gap='peak_w minus peak_pred',cross_gap='cross_w minus cross_pred',evaluations='distinct width and order evaluations',max_residual='largest relative area imbalance',max_edge='largest edge/cubic',order_gap='largest sampled ratio change 12 vs 24',max_split='largest event split gap',max_split_residual='largest event split residual',review='1 if consistency flag triggered',solves='paired solves including cache misses',max_prediction='largest predictor deviation',max_stationarity='largest absolute profile slope at crest',min_speed='smallest arc speed',min_curvature='smallest absolute crest curvature',max_law='largest absolute v124 law residual',grids='grid count',rho_low='minimum rho_min across grids',rho_high='maximum rho_max across grids',status='above, below, overlap, no_pair or review')
base='x y model n'
obs='entry exit drift delta level_gap edge sign_errors ratio offset cubic residual return_f half_balance'
event='width '+obs+' split_ratio split_gap split_residual'
tables={
 'scan':(base+' order width',obs+' linear quadratic Q_eff'),
 'peaks':(base+' order event step',event+' seed curvature left_drop right_drop'),
 'crossings':(base+' order event',event+' lower upper bal_lower bal_upper slope'),
 'summary':(base,'K Q peaks crossings paired peak_w peak_delta peak_R curvature cross_w cross_delta slope rho deviation rho_min rho_max peak_span cross_span peak_pred cross_pred peak_gap cross_gap evaluations max_residual max_edge sign_errors order_gap max_split max_split_residual review'),
 'sensitivity':('x y model','grids rho_low rho_high status'),
 'guards':(base,'solves max_prediction max_stationarity min_speed min_curvature max_law')}
def schema():
    a={}
    for name,(pk,cols) in tables.items():
        fields={k:F[k] for k in (pk+' '+cols).split()}
        if name=='summary':fields['sign_errors']='total wrong signs across evaluated width-order pairs'
        a[name+'.csv']=dict(key=pk.split(),columns=fields)
    return dict(tables=a,source='scripts/inspect_population_geometry_v131.py using verified v110, v118, v128, v129 and v130 data or explicit controls',units='Dimensionless EF weight f and widths. Drift per f. Angles in degrees. Curvature and slope in inverse powers of width.',filters='All cases retained. Summary uses order 24, peak step 0.002. Events only where sampled.',missing='Empty for absent event or prediction. No guard rows for controls. A flag is diagnostic.')
def board(cases,mode,path):
    raw=(R/'scripts/template131.html').read_text()
    path.write_text(raw.replace('@MODE@',mode).replace('@DATA@',json.dumps(cases,allow_nan=False,separators=(',',':'))))
def preview():
    T=R/'inputs/history'
    def read(name):
        with (T/name).open() as f:return list(csv.DictReader(f))
    rows=read('recovery.csv')
    cases=[]
    for a in read('second_order.csv'):
        if int(a['n'])!=4096:continue
        samples=[]
        for r in rows:
            if all(a[k]==r[k] for k in base.split()) and .005<=float(r['width'])<=.083:
                samples.append({k:float(r[k]) for k in ['width','delta','ratio','offset'] if k!='offset'})
        cases.append(dict(x=int(a['x']),y=int(a['y']),model=a['model'],n=4096,K=float(a['K']),Q=float(a['Q']),rows=sorted(samples,key=lambda q:q['width'])))
    board(cases,'v130 preview',R/'preview/population_geometry_v131_recurrence_v130_preview.html')
def save(out,dest,demo):
    dest.mkdir()
    for name,sp in schema()['tables'].items():
        with (dest/name).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=sp['columns']);wr.writeheader()
            seen=set()
            for row in out[name[:-4]]:
                assert set(row)==set(sp['columns']),name
                ident=tuple(row[k] for k in sp['key']);assert ident not in seen;seen.add(ident)
                wr.writerow(row)
    mode='Analytic controls' if demo else 'VM measurements'
    cases=[]
    for a in out['summary']:
        samples=[p for p in out['scan'] if all(a[k]==p[k] for k in base.split()) and p['order']==24]
        cases.append(dict(**a,rows=samples))
    board(cases,mode,dest/'population_geometry_v131_recurrence.html')
    meta=dict(python=sys.version,synthetic=demo,rows={k:len(out[k]) for k in tables})
    (dest/'run_report.json').write_text(json.dumps(meta,indent=2))
    def fmt(x):return '—' if x is None else f'{x:.9g}'
    lines=['# Population Geometry v131 | '+mode,'','## Width recurrence','',
        '|Source|Model|Grids|Smallest ratio|Largest ratio|Sensitivity|','|---|---|---:|---:|---:|---|']
    for z in out['sensitivity']:
        lines.append('|{x}|{model}|{grids}|'.format(**z)+fmt(z['rho_low'])+'|'+fmt(z['rho_high'])+'|'+z['status']+'|')
    lines+=['','## Primary estimates','',
        '|Source|Model|Panels|Peak width|Crossing width|Peak R|ρ|ρ − ½|Review|','|---|---|---:|---:|---:|---:|---:|---:|---:|']
    for z in cases:
        lines.append('|{x}|{model}|{n}|'.format(**z)+'|'.join(fmt(z[k]) for k in 'peak_w cross_w peak_R rho deviation review'.split())+'|')
    lines+=['','## Scope','',f"{sum(z['review'] for z in cases)} of {len(cases)} configurations flagged. Largest scan difference between orders {max(z['order_gap'] for z in cases):.4g}.",
        '','The two event searches use separate conditions. The sensitivity range combines numerical choices and has no probabilistic interpretation. Overlap with half does not imply equality. Absence of a sampled event applies only to this scan. See README for the tests and thresholds.']
    if demo:lines+=['','These constructed controls test the estimator. They contain no measurements from the population.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':
    (R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
    preview()
