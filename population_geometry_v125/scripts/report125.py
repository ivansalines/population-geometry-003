import csv,json,sys
from pathlib import Path
R=Path(__file__).resolve().parents[1]
def schema():
    F=dict(height_gap='rotation zero minus final independent height fit',seed='frame of sampled height extremum',estimate='Newton estimate using sampled heights only',x='source mask',y='target mask',model='coefficient case',n='Simpson panels per trajectory',sign='positive crest +1, negative trough -1, both 0',frame='EF weight, external if outside [0,1]',position='normalized arc',height='signed displacement N',count='detected extrema of this sign',rank='descending magnitude rank',speed='blended tangent norm',min_speed='min over sampled arc and continuous weight range',projection='dot(U,D)',omega='det(U,Us)',Nss='partial second arc derivative',drift='ds*/df',Hf='moving height slope',Hff='moving height second derivative',fixed='partial Nff at fixed arc',motion='Nsf times drift',stationarity='absolute Ns',law_error='absolute Hf minus omega P²/L',replay='largest v124 discrepancy in s, N, omega, Nss, drift or Hff',factorized='-Nss drift²',geometric='-(P(cb-ca)/speed)² / Nss',abs_error='absolute Hff minus factorized',geom_error='absolute Hff minus geometric',tangent_det='det(As,Bs)',codirected='1 when dot(As,Bs)>0',kind='signed height derivative crossing type',grid_delta='absolute difference vs coarser event weight',predicted='v124 weight or demo alignment',arc='predicted arc',external='1 for prediction outside unit interval',status='matched, review, outside_scan, blocked or unmatched',observed='unique refined event weight',gap='observed minus predicted weight',step='five-point frame spacing',drift_fd='position derivative by stencil',second_fd='height second derivative by stencil',slope_fd='height derivative by stencil',from_drift='-Nss drift_fd²',drift_error='absolute drift discrepancy',second_error='absolute Hff discrepancy',height_frame='single Newton correction from heights at refined center',reason='guard or branch failure')
    b='x y model n sign'
    T={}
    for name,key,cols in [('path',b+' frame',' position rank count height omega projection speed Nss drift Hf Hff fixed motion stationarity law_error replay'),('events',b+' frame',' position height rank omega Hf Hff Nss drift fixed factorized geometric abs_error geom_error projection tangent_det codirected kind grid_delta height_gap'),('predictions',b+' predicted',' arc external status observed gap'),('guards','x y model n',' min_speed frame position'),('checks',b+' frame step',' drift_fd second_fd slope_fd from_drift drift_error second_error height_frame'),('height_turns',b+' seed step',' estimate kind second_fd'),('stops',b+' frame reason','')]:
        T[name]=dict(key=key.split(),columns={k:F[k] for k in (key+cols).split()})
    return dict(tables=T,source='scripts/inspect_population_geometry_v125.py with v110 paths, v124 law and alignment or synthetic controls',units='Dimensionless. Root displacement, normalized arc s and EF weight f. Derivatives per indicated coordinate.',filters='Compare matched, co-directed roots with stable rank and decreasing grid deltas. Inspect all guards.',missing='Empty outside v124 replay, at missing or ambiguous matches, unresolved grid pairs or negligible stencil denominator.')
def save(out,dest,demo):
    dest.mkdir()
    for k,b in schema()['tables'].items():
        with (dest/(k+'.csv')).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=b['columns']);wr.writeheader();wr.writerows(out[k])
    label='Synthetic control' if demo else 'VM measurements'
    n=max(r['n'] for r in out['guards'])
    report=['# Population Geometry v125 | '+label,'','## Reachability at highest resolution','','|Source|Model|Sign|Predicted|Observed|Gap|Status|','|---|---|---|---:|---:|---:|---|']
    for r in out['predictions']:
        if r['n']==n:report.append('|{x}|{model}|{sign}|{predicted:.9f}|{observed}|{gap}|{status}|'.format(**r))
    report+=['','## Factorization at highest resolution','','|Source|Model|Sign|Kind|H″|Drift|Fixed term|Motion discrepancy|Geometric discrepancy|','|---|---|---|---|---:|---:|---:|---:|---:|']
    for r in out['events']:
        if r['n']==n:report.append('|{x}|{model}|{sign}|{kind}|{Hff:.6g}|{drift:.6g}|{fixed:.3g}|{abs_error:.3g}|{geom_error:.3g}|'.format(**r))
    a=out['path'];seen=[r for r in a if r['replay'] is not None]
    report+=['','## Coverage','',f"Continuation samples {len(a)} of {486 if demo else 17334}. Legacy rows replayed {len(seen)} of {0 if demo else 6966}. Guard or branch warnings {len(out['stops'])}.",'',f"Minimum sampled blend norm {min(q['min_speed'] for q in out['guards']):.6g}.",'','Review stops, rank changes, domain coverage and FD step dependence. The scan extends a frame weight only. Simultaneous events across grids are correlated.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(report)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=sys.version,rows={k:len(out[k]) for k in schema()['tables']}),indent=2))
    text=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(out,separators=(',',':'),allow_nan=False)).replace('@PLOT@',(R/'inputs/plotly.min.js').read_text())
    (dest/'population_geometry_v125_continuation.html').write_text(text)
if __name__=='__main__':(R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
