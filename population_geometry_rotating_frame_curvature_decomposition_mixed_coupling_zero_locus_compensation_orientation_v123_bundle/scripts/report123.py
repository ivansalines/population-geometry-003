import json,csv,sys
from pathlib import Path
R=Path(__file__).resolve().parents[1]
def schema():
    fields=dict(x='source mask',y='target mask',model='coefficient model',n='Simpson panels',frame='EF weight, bracket midpoint in zeros',sign='1 positive maximum or -1 negative minimum',position='normalized arc',height='signed displacement N',curvature='-sign times Nss',count='detected extrema of selected sign',rotation='-sign det(Uss,D)',mixed='-2 sign det(Us,Ds)',relative='-sign det(U,Dss)',omega='det(U,Us)',slip='dot(U,Ds)',mixed_pct='100 mixed / curvature',offset_ratio='-mixed / rotation',orientation='relative signs of mixed and rotation',closure='absolute sum residual',factor_error='absolute mixed factorization residual',slip_error='absolute slip identity residual',stationarity='absolute Ns',margin='min(direct,flat) minus mirror RMS',positive_pct='positive mixed percentage',negative_pct='negative mixed percentage',opposite='1 if mixed contributions have opposite signs',replay_error='maximum absolute v122 replay difference',factor='omega or slip',left='lower frame bound',right='upper frame bound',slope='secant slope of mixed along selected crest',mixed_left='mixed at frame minus 1e-5 clipped to domain',mixed_right='mixed at frame plus 1e-5 clipped to domain',crossing='opposite adjacent signs both above 1e-12 in magnitude',grid_delta='absolute frame change vs previous grid',cf='mixed at CF',mid='mixed at midpoint',ef='mixed at EF',nearest_frame='sampled frame minimizing abs mixed',nearest_mixed='signed value at nearest frame',factor_roots='factor brackets including unconfirmed candidates',opposing='sample count with different signs',reinforcing='sample count with equal signs',max_count='maximum detected extrema for sign')
    b='x y model n sign'
    tables={}
    for name,key,cols in [('components',b+' frame',' position height curvature count rotation mixed relative omega slip mixed_pct offset_ratio orientation closure factor_error slip_error stationarity'),('affinity','x y model n frame',' margin positive_pct negative_pct opposite replay_error'),('frontier',b,' cf mid ef nearest_frame nearest_mixed factor_roots opposing reinforcing max_count'),('zeros',b+' factor left',' right frame position omega slip mixed slope crossing mixed_left mixed_right grid_delta'),('warnings',b+' factor left',' right')]:
        tables[name]=dict(key=key.split(),columns={k:fields[k] for k in (key+cols).split()})
    return dict(tables=tables,source='scripts/inspect_population_geometry_v123.py plus v122 crests or fixture',units='Dimensionless root coordinates. Derivatives per normalized arc power. Frame is a weight.',filters='Affinity on 17 common frames. Use crossing=1 and check grid_delta.',missing='Empty grid_delta for no unique coarser counterpart. Ratio missing if abs rotation <=1e-12. Demo has no replay error.')
def save(out,dest,demo):
    dest.mkdir()
    for k,b in schema()['tables'].items():
        with (dest/(k+'.csv')).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=b['columns']);wr.writeheader();wr.writerows(out[k])
    label='Synthetic control' if demo else 'VM measurements'
    n=max(r['n'] for r in out['components'])
    report=['# Population Geometry v123 | '+label,'','## Mixed contribution on the finest grid','','|Source|Model|Sign|CF|Mid|EF|Opposing|Reinforcing|','|---|---|---|---:|---:|---:|---:|---:|']
    for r in out['frontier']:
        if r['n']==n:report.append('|{x}|{model}|{sign}|{cf:.7g}|{mid:.7g}|{ef:.7g}|{opposing}|{reinforcing}|'.format(**r))
    report+=['','## Factor candidates at finest resolution','','|Source|Model|Sign|Factor|Frame|Sign reversal|Grid delta|','|---|---|---|---|---:|---:|---:|']
    for r in out['zeros']:
        if r['n']==n:report.append('|{x}|{model}|{sign}|{factor}|{frame:.10f}|{crossing}|{grid_delta}|'.format(**r))
    report+=['',f"Branch warnings across grids {len(out['warnings'])}. Candidate brackets can include touches or unconfirmed signs. Inspect zeros.csv and compare resolutions.",'']
    for k in ('closure','factor_error','slip_error','stationarity'):report.append(f"- Maximum {k} {max(r[k] for r in out['components']):.5g}")
    report+=['','## Mirror comparison at finest resolution','','Counts pool correlated models and frames. Margin above zero means a mirror win at 2% half-width.']
    for x in sorted(set(r['x'] for r in out['affinity'])):
        for i in [0,1]:
            a=[r for r in out['affinity'] if r['x']==x and r['n']==n and r['opposite']==i]
            if a:report.append(f"- {x}, opposite indicator {i}, mirror wins {sum(r['margin']>0 for r in a)} of {len(a)}")
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(report)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=sys.version,rows={k:len(out[k]) for k in schema()['tables']}),indent=2))
    text=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(out,separators=(',',':'),allow_nan=False)).replace('@PLOT@',(R/'inputs/plotly.min.js').read_text())
    (dest/'population_geometry_v123_orientation.html').write_text(text)
if __name__=='__main__':(R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
