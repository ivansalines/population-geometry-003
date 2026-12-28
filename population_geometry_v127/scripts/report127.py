"""CSV catalog, report and offline interactive viewer."""
import csv,json,sys
from pathlib import Path
R=Path(__file__).resolve().parents[1]
FIELDS=dict(x='source mask',y='target mask',model='coefficient case',n='Simpson panels per trajectory',frame='EF weight f',sp='positive crest arc coordinate',sm='negative trough arc coordinate',hp='positive height',hm='negative signed height',up='dsp/df',um='dsm/df',vp='dhp/df',vm='dhm/df',kp='second f derivative hp',km='second f derivative hm',G='arc gap sp minus sm',W='signed height span hp minus hm',G1='arc gap derivative',W1='span derivative',W2='span second derivative',Cs='mean arc coordinate',Ch='mean signed height',Cs1='dCs/df',Ch1='dCh/df',Ch2='d²Ch/df²',fixed='difference of fixed-arc second partials',motion='difference of motion contributions',plane_slope='dW/dG',
event='trough, aperture, peak, center or gap',left='lower frame bracket',right='upper frame bracket',direction='derivative crossing +1 rising, −1 falling, 0 unresolved',residual='absolute analytic slope',curvature='analytic second derivative of observable',parent_delta='signed refined f minus parent event',grid_delta='absolute difference from matched coarser f',value_delta='signed refined f minus finest value fit',seed='frame of sampled extremum',step='FD frame spacing',estimate='value-only Newton estimate',curvature_fd='five-point second derivative',slope_fd='five-point first derivative',slope_error='absolute first derivative discrepancy',curvature_error='absolute second derivative discrepancy',gap_error='absolute G1 discrepancy',
samples='uniform samples',trough='unique signed trough maximum f',aperture='unique width minimum f',peak='unique peak minimum f',center='unique mean height minimum f',center_count='center derivative brackets',ordered='1 iff all four unique, oriented and strictly ordered',peak_delay='peak minus aperture f',center_delay='center minus peak f',edge_forecast='1.75 minus Ch1/Ch2 at 1.75',both_down='samples with W1 > 0 and vp, vm < 0',min_Ch2='min sampled Ch2',min_W2='min sampled W2',min_G='smallest arc gap',max_G1='largest sampled gap derivative',gap_events='G1 sign brackets',first_nonnegative='first sample with G1 >= 0',noncontracting='G1 >= 0 count',nondecreasing='adjacent G increases or ties',after_center='samples strictly after unique center minimum',post_max_G1='max G1 strictly after center minimum',post_delta_G='G(4) minus G at center minimum',outer_min_Ch1='min Ch1 beyond 1.75',final_Ch1='Ch1 at 4',
rows='v126 pairs replayed',max_replay='max absolute replay discrepancy',blend_min='sampled minimum speed over arc after analytic minimization over f',blend_frame='f at speed minimum',blend_s='arc at speed minimum',max_prediction='max predictor offset in arc',max_stationarity='max abs Ns',min_speed='min stationary-branch speed',min_curvature='min absolute Nss',max_law='max v124 absolute law residual',positive='positive maxima detected',negative='negative minima detected',arc_error='max absolute arc discrepancy vs mesh bisection')
def schema():
    b='x y model n'
    p='sp sm hp hm up um vp vm kp km G W G1 W1 W2 Cs Ch Cs1 Ch1 fixed motion plane_slope Ch2'
    tables={}
    for name,key,cols in [('path','frame',p),('events','event frame',p+' left right direction residual curvature parent_delta grid_delta value_delta'),('fits','event seed step','estimate curvature_fd'),('checks','event frame step','slope_fd curvature_fd slope_error curvature_error gap_error'),('summary','','samples trough aperture peak center center_count ordered peak_delay center_delay edge_forecast both_down min_Ch2 min_W2 min_G max_G1 gap_events first_nonnegative noncontracting nondecreasing after_center post_max_G1 post_delta_G outer_min_Ch1 final_Ch1'),('mesh','frame','positive negative arc_error'),('guards','','rows max_replay blend_min blend_frame blend_s max_prediction max_stationarity min_speed min_curvature max_law')]:
        keys=(b+' '+key).split()
        tables[name+'.csv']=dict(key=keys,columns={k:FIELDS[k] for k in keys+cols.split()})
    return dict(tables=tables,source='scripts/inspect_population_geometry_v127.py, v110 coefficients, v126 tables or analytic controls',units='Dimensionless root coordinates, normalized arc fractions s and EF weight f. Derivatives per EF weight unless noted.',filters='Uniform samples for summary coverage. Signed brackets for events. Full centered stencils for checks. Every 1/8 for mesh.',missing='Empty if near-zero denominator, unobserved, ambiguous or unmatched. No analytic gap curvature. Demo has no parent, mesh or guard records.')
def save(out,dest,demo):
    dest.mkdir()
    tables=schema()['tables']
    for name,spec in tables.items():
        with (dest/name).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=spec['columns']);wr.writeheader();wr.writerows(out[name[:-4]])
    label='Synthetic controls' if demo else 'VM measurements'
    def fmt(x):return '—' if x is None else f'{x:.8f}'
    S=out['summary'];n=max(r['n'] for r in S)
    lines=['# Population Geometry v127 | '+label,'','## Turning hierarchy at '+str(n)+' panels','','|Source|Model|Trough|Aperture|Peak|Center|Ordered|Max G′ after center|','|---|---|---:|---:|---:|---:|---:|---:|']
    for r in S:
        if r['n']==n:lines.append('|'+str(r['x'])+'|'+r['model']+'|'+'|'.join(fmt(r[k]) for k in ['trough','aperture','peak','center'])+'|'+str(r['ordered'])+'|'+fmt(r['post_max_G1'])+'|')
    lines+=['','## All scans','',f"- Strict four-event order in {sum(r['ordered'] for r in S)} of {len(S)} scans",f"- Uniform pairs {len(out['path'])}",f"- Samples with G′ ≥ 0 across scans {sum(r['noncontracting'] for r in S)}",f"- Adjacent steps without contraction {sum(r['nondecreasing'] for r in S)}",f"- Smallest G {min(r['min_G'] for r in S):.8g}",f"- Largest G′ {max(r['max_G1'] for r in S):.8g}",f"- Smallest Ch″ {min(r['min_Ch2'] for r in S):.8g}"]
    for table,k in [('events','residual'),('events','value_delta'),('events','parent_delta'),('events','grid_delta'),('guards','max_replay'),('mesh','arc_error'),('checks','slope_error'),('checks','gap_error')]:
        z=[abs(r[k]) for r in out[table] if r[k]!=None]
        if z:lines.append(f'- Maximum absolute {k} {max(z):.6g} over {len(z)} values')
    lines+=['','A dash denotes a missing or ambiguous comparison. Check all event rows before interpreting the order. Repeated models and grids are correlated. Signs on a finite mesh cannot prove continuous monotonicity.']
    if demo:lines+=['','The negative control has no center reversal and loses arc contraction. Panel labels repeat analytic data.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=sys.version,rows={k:len(out[k[:-4]]) for k in tables}),indent=2))
    keys='frame hp hm W G W1 Ch Ch1 G1 vp vm sp sm'.split()
    cases=[]
    for r in S:
        def select(k):return [q for q in out[k] if all(r[j]==q[j] for j in ('x','model','n'))]
        pts=[]
        for q in sorted(select('path')+select('events'),key=lambda p:p['frame']):
            pt={k:q[k] for k in keys}
            if 'event' in q:pt.update(event=q['event'],direction=q['direction'])
            pts.append(pt)
        cases.append(dict(**r,points=pts))
    text=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(cases,separators=(',',':'),allow_nan=False))
    (dest/'population_geometry_v127_hierarchy.html').write_text(text)
if __name__=='__main__':(R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
