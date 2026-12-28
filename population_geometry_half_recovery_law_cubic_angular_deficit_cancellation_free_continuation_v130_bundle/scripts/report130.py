"""Report, dictionary and self-contained viewer."""
import json,csv,sys
from pathlib import Path
R=Path(__file__).resolve().parents[1]
F=dict(x='source mask',y='target mask',model='coefficient case',n='Simpson panels per trajectory, 0 for controls',step='base spacing for Richardson estimates',A='one half of second f derivative of angular rate at critical drift',B='one sixth of third f derivative of angular rate at critical drift',asym_prediction='predicted linear correction −3B/(16A)',cubic_prediction='predicted coefficient A/6',delta='positive drift excess',drift='signed observer drift',entry='v129 onset f',exit='v129 exit f',width='exit minus entry',return_f='reconstructed return f',loss='positive clockwise deficit in degrees',cubic='loss / width³',cubic_rel='cubic / cubic_prediction minus one',ratio='return delay in units of width',half_error='ratio minus 0.5',linear='half_error / width',linear_residual='half_error minus asym_prediction times width',old_ratio='v129 direct angle ratio',interpolated='v129 interpolated area ratio',old_gap='ratio minus old_ratio',interp_gap='ratio minus interpolated',loss_rel='loss / v129 loss minus one',gap_12_24='absolute ratio change from order 12 to 24',gap_24_36='absolute ratio change from order 24 to 36',order='Gauss order',last_gap='absolute ratio change between last two orders',cubic_gap='absolute coefficient change divided by final coefficient',residual='absolute area imbalance relative to loss',endpoint='largest absolute endpoint rate divided by width² and cubic',sign_errors='wrong or zero sign count over 31 interior and 48 post-exit probes',grid_ratio='absolute ratio change vs preceding arc grid at same excess',review='1 if consistency flag triggered, see README',iterations='balance solver iterations',lower='inclusive lower excess',upper='inclusive upper excess',count='cases in fit',exponent='unconstrained log(loss) vs log(width) slope',intercept='unconstrained R vs width intercept',slope='R vs width linear fit slope',slope_gap='slope minus asym_prediction',max_cubic_rel='largest absolute relative coefficient discrepancy',z='position in width units relative to exit',scaled_rate='angular rate / width²',unit_rate='scaled_rate / cubic',solves='distinct paired stationary solves',max_prediction='max absolute predictor offset',max_stationarity='max abs spatial derivative',min_speed='min stationary-branch tangent speed',min_curvature='min absolute spatial second derivative',max_law='max v124 absolute law residual')
def schema():
    tables={}
    for name,key,cols in [
        ('local','step','A B cubic_prediction asym_prediction'),
        ('quadrature','delta order','cubic ratio residual iterations'),
        ('recovery','delta','drift entry exit width return_f loss cubic cubic_prediction cubic_rel ratio half_error linear asym_prediction linear_residual old_ratio interpolated old_gap interp_gap loss_rel gap_12_24 gap_24_36 order last_gap cubic_gap residual endpoint sign_errors grid_ratio review'),
        ('shape','delta z','scaled_rate unit_rate'),
        ('fits','lower upper','count review exponent intercept slope asym_prediction slope_gap max_cubic_rel'),
        ('guards','','solves max_prediction max_stationarity min_speed min_curvature max_law')]:
        keys=('x y model n '+key).split()
        tables[name+'.csv']=dict(key=keys,columns={k:F[k] for k in keys+cols.split()})
    tables['fits.csv']['columns']['review']='number of flagged windows included'
    return dict(tables=tables,source='scripts/inspect_population_geometry_v130.py using v110, v128 branch anchors, v129 thresholds and brackets, or analytic controls',units='Dimensionless normalized arc and root heights. EF weight f. Slopes per f. Drift per f. Angles in degrees.',filters='All windows retained, including flagged rows. Fits use inclusive delta ranges. Highest order reported in recovery.',missing='Empty if no coarser grid, missing v129 direct estimate, or no parent for control. No guard rows in synthetic runs.')
def board(cases,dest,label):
    text=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(cases,separators=(',',':'),allow_nan=False))
    dest.write_text(text)
def save(out,dest,demo):
    dest.mkdir()
    tables=schema()['tables']
    for name,spec in tables.items():
        with (dest/name).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=spec['columns']);wr.writeheader();wr.writerows(out[name[:-4]])
    label='Analytic controls' if demo else 'VM measurements'
    S=out['recovery'];n=max(r['n'] for r in S)
    lines=['# Population Geometry v130 | '+label,'','## Fits for excess 1e−6 to 1e−4 at '+str(n)+' panels' if not demo else '## Analytic fits for excess 1e−6 to 1e−4','','|Source|Model|Exponent|Intercept|Linear term|Predicted term|Review rows|','|---|---|---:|---:|---:|---:|---:|']
    cases=[]
    for r in out['fits']:
        if r['lower']!=1e-6:continue
        def select(k):return [q for q in out[k] if all(r[j]==q[j] for j in ('x','model','n'))]
        if r['n']==n:lines.append('|{x}|{model}|{exponent:.7f}|{intercept:.8f}|{slope:.7g}|{asym_prediction:.7g}|{review}|'.format(**r))
        series=select('shape');rows=[]
        for p in select('recovery'):
            rows.append(dict(**p,curve=[[q['z'],q['unit_rate']] for q in series if q['delta']==p['delta']]))
        cases.append(dict(**r,rows=rows))
    lines+=['','## Diagnostics','',f"- Windows {len(S)}",f"- Consistency flags {sum(r['review'] for r in S)}",f"- Extended quadratures {sum(r['order']==96 for r in S)}"]
    for k in ['last_gap','residual','endpoint','cubic_rel','grid_ratio','interp_gap']:
        z=[abs(r[k]) for r in S if r[k]!=None]
        if z:lines.append(f'- Maximum absolute {k} {max(z):.6g} over {len(z)} values')
    lines+=['','The limits 0.5 and 3 were not imposed in the regressions. All rows are retained. Compare the four fit bands, arc resolutions, coefficient estimates and review flags before interpreting corrections. The finest excess can amplify residual field errors.']
    if demo:lines+=['','These analytic controls have a prescribed quadratic factor and a signed linear multiplier.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=sys.version,rows={k:len(out[k[:-4]]) for k in tables}),indent=2))
    board(cases,dest/'population_geometry_v130_half_recovery.html',label)
if __name__=='__main__':(R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
