from pathlib import Path
import json,csv,sys
R=Path(__file__).resolve().parents[1]
def schema():
    fields=dict(x='source mask',y='destination mask',model='coefficient reconstruction',n='Simpson panels per trajectory',frame='EF weight, possibly extrapolated in alignment only',sign='positive peak +1 or negative trough -1',position='normalized arc s',height='signed displacement H',stationarity='absolute Ns',Nss='second arc derivative',projection='P = dot(U,D)',speed='length of blended arc tangent',omega='det(U,Us)',alpha='det(U,Uf)',factor='P squared over speed in law, event function name in events',direct='partial Nf via frame rotation',predicted='omega P squared over speed',residual='absolute direct minus predicted',drift='ds*/df',fixed_second='partial Nff at fixed s',motion_second='Nsf times drift',Hff='signed height second derivative along crest',omega_path='total frame derivative of omega',zero_second='omega_path times prefactor, predicts Hff only at omega zero',tangent_det='det(As,Bs)',replay='max absolute discrepancy of height, omega and signed curvature vs v123',codirected='1 for positive tangent dot product',ca='det(CF unit tangent, CF second arc derivative)',cb='det(CF unit tangent, EF second arc derivative)',inside='predicted f in [0,1]',degeneracy='co-directed and abs projection <=1e-9, candidate only',first='five-point height first derivative',second='five-point height second derivative',first_error='absolute first derivative discrepancy',second_error='absolute second derivative discrepancy',seed='frame of discrete turning sample',step='finite-difference frame spacing',kind='local estimate from second derivative sign',alignment_gap='rotation frame minus parallel prediction',legacy_gap='rotation frame minus v123 center',height_gap='rotation frame minus last height-only estimate',min_projection='signed projection nearest zero',nearest_frame='corresponding sampled frame',min_factor='smallest sampled prefactor',max_residual='largest sampled law residual',min_speed='smallest sampled blended speed',min_abs_Nss='smallest sampled absolute second arc derivative')
    base='x y model n sign'
    T={}
    for name,key,cols in [('law',base+' frame',' position height stationarity Nss projection speed omega alpha factor direct predicted residual drift fixed_second motion_second Hff omega_path zero_second tangent_det replay'),('alignment',base+' position',' height projection tangent_det codirected ca cb frame inside stationarity degeneracy'),('differences',base+' frame',' first second first_error second_error'),('bounds',base,' min_projection nearest_frame min_factor max_residual min_speed min_abs_Nss'),('events',base+' factor frame',' position height projection omega direct Hff zero_second tangent_det alignment_gap legacy_gap height_gap'),('turns',base+' seed step',' frame second kind')]:
        T[name]=dict(key=key.split(),columns={k:fields[k] for k in (key+cols).split()})
    return dict(tables=T,source='scripts/inspect_population_geometry_v124.py, v110 implicit paths and v123 anchors or synthetic fixture',units='Dimensionless root coordinates. Arc derivatives per normalized s. Frame derivatives per EF weight.',filters='Differences omit two boundary rows per side. Compare zero_second only at omega zeros.',missing='Empty if no unique match, no v123 demo anchor, no stable alignment quotient, or outside the frame domain for stationarity.')
def save(out,dest,demo):
    dest.mkdir()
    for k,b in schema()['tables'].items():
        with (dest/(k+'.csv')).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=b['columns']);wr.writeheader();wr.writerows(out[k])
    label='Synthetic control' if demo else 'VM measurements'
    n=max(r['n'] for r in out['law'])
    report=['# Population Geometry v124 | '+label,'','## Rotation events at highest resolution','','|Source|Model|Sign|EF weight|H″|Gap to alignment|Gap to height fit|','|---|---|---|---:|---:|---:|---:|']
    for r in out['events']:
        if r['factor']=='omega' and r['n']==n:report.append('|{x}|{model}|{sign}|{frame:.10f}|{Hff:.6g}|{alignment_gap}|{height_gap}|'.format(**r))
    report+=['','## Diagnostics by grid','','|Panels|Max law residual|Min absolute P|Max height FD discrepancy|Max second FD discrepancy|','|---|---:|---:|---:|---:|']
    for i in sorted(set(r['n'] for r in out['law'])):
        a=[r for r in out['law'] if r['n']==i];b=[r for r in out['differences'] if r['n']==i]
        report.append(f"|{i}|{max(r['residual'] for r in a):.4g}|{min(abs(r['projection']) for r in a):.4g}|{max(r['first_error'] for r in b):.4g}|{max(r['second_error'] for r in b):.4g}|")
    report+=['','## Tangent alignment at highest resolution','','|Source|Model|Sign|Arc|Predicted frame|Inside|Degenerate candidate|','|---|---|---|---:|---:|---|---|']
    for r in out['alignment']:
        if r['n']==n:report.append('|{x}|{model}|{sign}|{position:.8f}|{frame}|{inside}|{degeneracy}|'.format(**r))
    report+=['','External predictions are algebraic only. Missing samples cannot exclude unsampled contacts. Compare all step sizes before interpreting small differences.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(report)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=sys.version,rows={k:len(out[k]) for k in schema()['tables']}),indent=2))
    text=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(out,separators=(',',':'),allow_nan=False)).replace('@PLOT@',(R/'inputs/plotly.min.js').read_text())
    (dest/'population_geometry_v124_stationarity.html').write_text(text)
if __name__=='__main__':(R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
