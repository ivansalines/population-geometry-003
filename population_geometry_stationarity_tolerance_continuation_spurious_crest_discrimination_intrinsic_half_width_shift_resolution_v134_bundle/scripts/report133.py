"""Portable outputs and offline comparison board."""
from pathlib import Path
import sys,json,csv
R=Path(__file__).resolve().parents[1]
F=dict(x='source mask',y='target mask',n='arc panels, 0 for controls',model='coefficient case',order='Gauss order',entry='left root',exit='right root',delta='critical drift minus drift',drift='signed observer drift',width='full window width',forward='post-exit delay divided by w',backward='pre-entry recovery distance divided by w',odd='(forward minus backward) / 2',even='(forward plus backward minus 1) / 2',margin='even plus absolute odd',forward_balance='net forward area at half divided by deficit',backward_balance='net backward area at half divided by deficit',max_error='largest relative imbalance',level_gap='absolute difference of endpoint drift levels',bad_sign='sign probe errors at this window',side='orientation tested or identified',brackets='number of sign brackets including exact grid zeros',local_maxima='strict left, weak right sample peaks',seed='largest sampled ratio location',sample_high='largest sampled R',sample_low='smallest sampled R',interior='1 if seed is interior',event='zero-based index in width order',scan_lo='coarse left width',scan_hi='coarse right width',lower='refined bracket start',upper='refined bracket end',cross='refined crossing width',bal_lower='balance at lower bound',bal_upper='balance at upper bound',balance='half balance at bracket midpoint',cross_gap='selected ratio minus half at crossing',other_gap='opposite ratio minus half at crossing',cross_slope='centered slope over ±0.0002 at crossing',prior_match='1 for v132 orientation and bracket agreement',radius='fit half range around seed',degree='free polynomial degree',count='fit points',peak='vertex width',rho='peak over crossing',midpoint_slope='fit derivative at half crossing width',curvature='local second derivative',fit_error='maximum absolute R residual on fit band',primary='1 for order 32, middle radius and degree 3',fraction='step relative to crossing width',step='five-point step in width',slope='five-point direct slope at half crossing width',rho_newton='ratio estimated by one Newton correction',cross_span='absolute width change across orders',peak_R='active return ratio directly evaluated at primary peak width',peak_span='largest minus smallest fitted width',shift='rho minus half',rho_min='smallest peak divided by largest crossing bracket end',rho_max='largest peak divided by smallest crossing bracket start',slope_min='minimum fitted midpoint slope',slope_max='maximum fitted midpoint slope',direct_low='minimum direct midpoint slope',direct_high='maximum direct midpoint slope',leading_shift='predicted leading shift from cubic term',quartic_peak='oriented quartic peak width',quartic_cross='oriented quartic crossing width',quartic_rho='oriented quartic peak divided by crossing',selected_min='minimum signed orientation times odd',opposite_max='largest inactive R minus 0.5',valid_fits='interior concave fits covering the midpoint',order_gap='largest sampled absolute ratio difference across orders and directions',max_edge='largest normalized endpoint rate',bad_signs='total sign errors over orientation and order evaluations',prior_gap='maximum ratio discrepancy versus v132 on shared samples',evaluations='distinct width/order/side calls',status='above, below, mixed or unresolved',review='1 when diagnostic criteria triggered',reasons='comma-separated review reasons',solves='paired stationary solves',max_prediction='largest predictor deviation',max_stationarity='largest absolute stationary residual',min_speed='smallest arc speed',min_curvature='smallest absolute crest curvature',max_law='largest absolute v124 identity residual',grids='grid count',resolved='grids with a primary pair, including flagged cases',rho_low='lowest empirical bound across grids',rho_high='highest empirical bound across grids',all_above='1 if each bridge is above half',common_low='largest lower bound among three bridges',common_high='smallest upper bound among three bridges',overlap='1 for nonempty intersection of empirical envelopes',max_departure='largest absolute departure from half across envelopes')
base='x y model n'
S={'paired':(base+' order width','entry exit delta drift forward backward odd even margin forward_balance backward_balance max_error level_gap bad_sign'),
'directions':(base+' order side','brackets local_maxima seed sample_high sample_low interior'),
'crossings':(base+' order side event','scan_lo scan_hi lower upper cross delta drift bal_lower bal_upper balance odd even cross_gap other_gap cross_slope prior_match'),
'vertices':(base+' order side radius degree','count seed peak rho midpoint_slope curvature fit_error cross primary'),
'midpoint':(base+' order side fraction','step cross slope curvature rho_newton'),
'summary':(base,'side cross cross_span peak peak_R peak_span rho shift rho_min rho_max slope_min slope_max direct_low direct_high leading_shift quartic_peak quartic_cross quartic_rho prior_match selected_min opposite_max valid_fits order_gap max_error max_edge bad_signs prior_gap evaluations status review reasons'),
'sensitivity':('x y model','grids resolved side rho_low rho_high status review'),
'comparison':('model','all_above common_low common_high overlap max_departure'),
'guards':(base,'solves max_prediction max_stationarity min_speed min_curvature max_law')}
def schema():
    tables={}
    for name,(pk,cols) in S.items():
        tables[name+'.csv']=dict(key=pk.split(),columns={k:F[k] for k in (pk+' '+cols).split()})
    return dict(tables=tables,source='scripts/inspect_population_geometry_v133.py using v110–v132 inputs or analytic controls',units='EF frame weight f. Dimensionless ratios and widths. Drift per f, derivatives per width.',filters='All cases retained. Summary uses Gauss order 32, degree 3, middle radius. Comparisons require three bridges. Review criteria in README.',missing='Empty for unavailable estimates, controls without historical data, out-of-range events or no review reason. No guard rows in controls.')
def board(cases,mode,path):
    raw=(R/'scripts/template133.html').read_text()
    path.write_text(raw.replace('@MODE@',mode).replace('@DATA@',json.dumps(cases,allow_nan=False,separators=(',',':'))))
def preview():
    H=R/'inputs/v132'
    def read(f):
        with f.open() as fp:return list(csv.DictReader(fp))
    old=read(H/'paired.csv');checks=read(R/'preview/preflight.csv')
    cases=[]
    for a in read(H/'orientation.csv'):
        if a['order']!='32':continue
        def match(b):return all(a[k]==b[k] for k in (base+' order').split())
        rows=[]
        for r in old+checks:
            if match(r):rows.append(dict(width=float(r['width']),forward=float(r['forward']),backward=float(r['backward']),check=r in checks))
        z=dict(x=int(a['x']),y=int(a['y']),model=a['model'],n=int(a['n']),side=a['side'],lo=float(a['lo']),hi=float(a['hi']),rows=sorted(rows,key=lambda a:a['width']))
        cases.append(z)
    board(cases,'v132 preview',R/'preview/population_geometry_v133_bidirectional_v132_preview.html')
def save(out,dest,demo):
    dest.mkdir()
    for name,sp in schema()['tables'].items():
        with (dest/name).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=sp['columns']);wr.writeheader();seen=set()
            for row in out[name[:-4]]:
                if set(row)!=set(sp['columns']):raise ValueError((name,set(row)^set(sp['columns'])))
                ident=tuple(row[k] for k in sp['key'])
                if ident in seen:raise ValueError(ident)
                seen.add(ident);wr.writerow(row)
    mode='Analytic controls' if demo else 'VM measurements'
    cases=[]
    for a in out['summary']:
        samples=[{k:p[k] for k in ('width','forward','backward')} for p in out['paired'] if all(a[k]==p[k] for k in base.split()) and p['order']==32]
        cases.append(dict(**a,rows=samples))
    board(cases,mode,dest/'population_geometry_v133_bidirectional.html')
    meta=dict(python=sys.version,synthetic=demo,rows={k:len(out[k]) for k in S})
    (dest/'run_report.json').write_text(json.dumps(meta,indent=2))
    def fmt(x):return '—' if x is None else f'{x:.9g}'
    lines=['# Population Geometry v133 | '+mode,'','## Across arc resolutions','',
        '|Source|Model|Orientation|Low ρ|High ρ|Sensitivity|Review|','|---|---|---|---:|---:|---|---|']
    for z in out['sensitivity']:
        lines.append('|{x}|{model}|{side}|'.format(**z)+fmt(z['rho_low'])+'|'+fmt(z['rho_high'])+'|'+z['status']+'|'+str(z['review'])+'|')
    if not demo:
        lines+=['','## Three-bridge comparison','','|Model|All above|Envelope intersection|Max distance from ½|','|---|---:|---:|---:|']
        for z in out['comparison']:lines.append('|'+z['model']+'|'+'|'.join(fmt(z[k]) for k in ('all_above','overlap','max_departure'))+'|')
    lines+=['','## Primary estimates','',
        '|Source|Model|Panels|Peak w|Cross w|ρ|Quartic ρ|Direct slope min|Direct slope max|Review reason|','|---|---|---:|---:|---:|---:|---:|---:|---:|---|']
    for z in cases:
        lines.append('|{x}|{model}|{n}|'.format(**z)+'|'.join(fmt(z[k]) for k in 'peak cross rho quartic_rho direct_low direct_high'.split())+'|'+(z['reasons'] or '—')+'|')
    lines+=['','## Interpretation','',f"{sum(z['review'] for z in cases)} configurations flagged among {len(cases)}. All retained.",
        '','A ratio close to half, a positive shift and a shared finite ratio are distinct claims. The sensitivity ranges are empirical. Even overlap across all bridges cannot certify a common exact value. Compare vertices.csv with midpoint.csv and inspect the inactive side in directions.csv.']
    if demo:lines+=['','Synthetic only. The symmetric null is expected to trigger the topology flag.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':
    (R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
    preview()
