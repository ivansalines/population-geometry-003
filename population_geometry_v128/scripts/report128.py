"""CSV catalog, report and offline interactive viewer."""
import csv,json,sys
from pathlib import Path
R=Path(__file__).resolve().parents[1]
FIELDS=dict(x='source mask',y='target mask',model='coefficient case',n='Simpson panels per trajectory',frame='EF weight f',sp='positive crest arc coordinate',sm='negative trough arc coordinate',hp='positive height',hm='negative signed height',up='dsp/df',um='dsm/df',vp='dhp/df',vm='dhm/df',kp='second f derivative hp',km='second f derivative hm',G='arc gap sp minus sm',W='signed height span hp minus hm',G1='arc gap derivative',W1='span derivative',W2='span second derivative',Cs='mean arc coordinate',Ch='mean signed height',Cs1='dCs/df',Ch1='dCh/df',Ch2='d²Ch/df²',fixed='difference of fixed-arc second partials',motion='difference of motion contributions',plane_slope='dW/dG',
event='trough, aperture, peak, center or gap',left='lower frame bracket',right='upper frame bracket',direction='derivative crossing +1 rising, −1 falling, 0 unresolved',residual='absolute analytic slope',curvature='analytic second derivative of observable',parent_delta='signed refined f minus parent event',grid_delta='absolute difference from matched coarser f',value_delta='signed refined f minus finest value fit',seed='frame of sampled extremum',step='FD frame spacing',estimate='value-only Newton estimate',curvature_fd='five-point second derivative',slope_fd='five-point first derivative',slope_error='absolute first derivative discrepancy',curvature_error='absolute second derivative discrepancy',gap_error='absolute G1 discrepancy',
samples='uniform samples',trough='unique signed trough maximum f',aperture='unique width minimum f',peak='unique peak minimum f',center='unique mean height minimum f',center_count='center derivative brackets',ordered='1 iff all four unique, oriented and strictly ordered',peak_delay='peak minus aperture f',center_delay='center minus peak f',edge_forecast='1.75 minus Ch1/Ch2 at 1.75',both_down='samples with W1 > 0 and vp, vm < 0',min_Ch2='min sampled Ch2',min_W2='min sampled W2',min_G='smallest arc gap',max_G1='largest sampled gap derivative',gap_events='G1 sign brackets',first_nonnegative='first sample with G1 >= 0',noncontracting='G1 >= 0 count',nondecreasing='adjacent G increases or ties',after_center='samples strictly after unique center minimum',post_max_G1='max G1 strictly after center minimum',post_delta_G='G(4) minus G at center minimum',outer_min_Ch1='min Ch1 beyond 1.75',final_Ch1='Ch1 at 4',
rows='v126 pairs replayed',max_replay='max absolute replay discrepancy',blend_min='sampled minimum speed over arc after analytic minimization over f',blend_frame='f at speed minimum',blend_s='arc at speed minimum',max_prediction='max predictor offset in arc',max_stationarity='max abs Ns',min_speed='min stationary-branch speed',min_curvature='min absolute Nss',max_law='max v124 absolute law residual',positive='positive maxima detected',negative='negative minima detected',arc_error='max absolute arc discrepancy vs mesh bisection')
FIELDS.update(speed='norm of signed height slope pair',det='vp km minus vm kp',angle='atan2(-vm,-vp), degrees',rate='angular rate in degrees per f',signed_k='signed curvature of the plane curve (hp,hm), det / speed cubed',unwrapped='cumulative angle in degrees starting at principal angle',ratio='fixed vertical axis scale r',clock='k in dt/df = exp(k(f−1.625))',min_rate='minimum degrees per f or per t in transport',max_rate='maximum degrees per f or per t in transport',max_identity='maximum absolute transformed rate identity error',disagreements='sample count with different strict positivity status',field='zero field on original path',direction='crossing from negative to positive +1, opposite −1, unresolved 0',residual='absolute zero field',parent_delta='signed refined f minus matched v127 event',count='interior stencils',min_height_rate='minimum rate from finite differences of both signed heights',nonpositive='count of angular rates <= 0 in corresponding test',max_height_error='max angular rate error from height differences',max_angle_error='max angular rate error from unwrapped angle differences',max_speed_error='max Euclidean error in slope vector',slope_fd='first difference derivative of slope at curvature event',height_fd='second difference derivative of height at curvature event',local_slope='FD derivative of second derivative field',offset='local f correction from height_fd divided by negative local_slope',min_speed='min height slope norm in summary, min blended speed at extrema in guards',min_det='smallest determinant',min_increment='smallest adjacent directed increment in degrees',back_steps='nonpositive adjacent increments',turn='sum of oriented increments, degrees',min_gap='minimum G',max_gap_rate='max G1',moving_minus='nonpositive rates for drifting scale exponent −2',moving_plus='nonpositive rates for drifting scale exponent +2',rows='v127 anchor pairs replayed')
for k in ('kp','km','W2','Ch2'):FIELDS[k+'_changes']='sampled sign changes of '+k+' in clock t on original heights, ignoring exact zeros'
def schema():
    tables={}
    for name,key,cols in [
        ('path','frame','sp sm hp hm up um vp vm kp km G W G1 W1 W2 Cs Ch Cs1 Ch1 fixed motion plane_slope speed det angle rate signed_k Ch2 unwrapped'),
        ('transport','ratio clock','min_rate max_rate max_identity disagreements kp_changes km_changes W2_changes Ch2_changes'),
        ('checks','step','count min_height_rate nonpositive max_height_error max_angle_error max_speed_error'),
        ('events','field frame','left right direction residual angle rate speed G1 parent_delta grid_delta'),
        ('zeros','field frame step','slope_fd height_fd local_slope offset'),
        ('summary','','samples min_speed min_det min_rate max_rate min_increment nonpositive back_steps turn min_gap max_gap_rate moving_minus moving_plus'),
        ('mesh','frame','positive negative arc_error'),
        ('guards','','rows max_replay blend_min blend_frame blend_s max_prediction max_stationarity min_speed min_curvature max_law')]:
        keys=('x y model n '+key).split()
        tables[name+'.csv']=dict(key=keys,columns={k:FIELDS[k] for k in keys+cols.split()})
    return dict(tables=tables,source='scripts/inspect_population_geometry_v128.py using v110, v127 and analytic controls',units='Dimensionless root heights, s and f. Angular quantities in degrees. Rates per f except transport per t.',filters='Uniform-grid summaries. Sign brackets for event fields. Centered five-point checks with complete stencils. Mesh every 1/8.',missing='Empty for no unique coarser match, no parent comparison or small denominator. Demo has no mesh or guard records.')
def save(out,dest,demo):
    dest.mkdir()
    tables=schema()['tables']
    for name,spec in tables.items():
        with (dest/name).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=spec['columns']);wr.writeheader();wr.writerows(out[name[:-4]])
    label='Synthetic controls' if demo else 'VM measurements'
    def fmt(x):return '—' if x is None else f'{x:.8f}'
    S=out['summary'];n=max(r['n'] for r in S)
    lines=['# Population Geometry v128 | '+label,'','## Rotation at '+str(n)+' panels','','|Source|Model|Min rate|Max rate|Net degrees|Nonpositive steps|Second derivative zeros in f order|','|---|---|---:|---:|---:|---:|---|']
    cases=[]
    for r in S:
        def select(k):return [q for q in out[k] if all(r[j]==q[j] for j in ('x','model','n'))]
        events=sorted(select('events'),key=lambda p:p['frame'])
        if r['n']==n:
            zeros=', '.join(q['field']+' '+format(q['frame'],'.7f') for q in events if q['field'] in ('kp','km','W2','Ch2'))
            lines.append('|{x}|{model}|{min_rate:.6g}|{max_rate:.6g}|{turn:.6g}|{back_steps}|'.format(**r)+(zeros or '—')+'|')
        keys='frame vp vm kp km det rate G1 unwrapped'.split()
        cases.append(dict(**r,points=[{k:q[k] for k in keys} for q in select('path')],events=events))
    lines+=['','## Diagnostics','',f"- Uniform pairs {len(out['path'])}",f"- Nonpositive original rates {sum(r['nonpositive'] for r in S)}",f"- Fixed-scale and increasing-clock disagreements {sum(r['disagreements'] for r in out['transport'])}",f"- Nonpositive rates for the two moving scales {sum(r['moving_minus'] for r in S)} and {sum(r['moving_plus'] for r in S)}",f"- Nonpositive rates from height differences across all steps {sum(r['nonpositive'] for r in out['checks'])}"]
    for table,k in [('events','parent_delta'),('events','grid_delta'),('zeros','offset'),('guards','max_replay'),('mesh','arc_error'),('transport','max_identity'),('checks','max_height_error'),('checks','max_angle_error')]:
        z=[abs(r[k]) for r in out[table] if r[k]!=None]
        if z:lines.append(f'- Maximum absolute {k} {max(z):.6g} over {len(z)} values')
    lines+=['','Rates are degrees per unit weight or clock. Compare finite differences across step sizes. Clock-specific second derivative zeros can move. Sign preservation for fixed positive scales follows analytically. Finite samples cannot certify continuous monotonicity.']
    if demo:lines+=['','Analytic fixtures repeat under three grid labels. The reversal control must show negative rates.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=sys.version,rows={k:len(out[k[:-4]]) for k in tables}),indent=2))
    text=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(cases,separators=(',',':'),allow_nan=False))
    (dest/'population_geometry_v128_rotation.html').write_text(text)
if __name__=='__main__':(R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
