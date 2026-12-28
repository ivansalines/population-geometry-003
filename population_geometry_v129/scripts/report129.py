"""Generate the v129 catalog, results and offline board."""
from pathlib import Path
import json,csv,sys
R=Path(__file__).resolve().parents[1]
F=dict(x='source mask',y='target mask',model='coefficient case',n='Simpson panels per trajectory',frame='EF weight f',vp='signed peak slope',vm='signed trough slope',det='vp km minus vm kp',G1='arc gap derivative',E='negative product of slopes divided by angular numerator det',
step='finite difference spacing in f',critical_f='interior fold f',critical='signed negative threshold',slope='dE/df at fit',curvature='d²E/df² at fit',sampled='negative critical drift on original mesh',right='positive threshold at f=4',left='positive threshold at f=−0.75',width_C='predicted square root coefficient',loss_C='predicted 3/2 loss coefficient in degrees',edge_C='predicted linear edge width coefficient',golden_f='local golden-section minimizer',golden_gap='absolute f difference from golden minimum',golden_level='absolute drift difference from golden minimum',grid_f='absolute fold position shift vs coarser panels',grid_level='absolute threshold shift vs coarser panels',
delta='positive drift excess',drift='signed observer drift',entry='lower f of reversal interval clipped to domain',exit='upper f of reversal interval clipped to domain',width='exit minus entry',midshift='window midpoint minus fold f',scaled_width='width / sqrt(delta)',scaled_loss='loss / delta^1.5',edge_width='width at right threshold plus delta',scaled_edge='edge_width / delta',max_residual='maximum absolute 1 − drift E at interior roots',loss='positive clockwise excursion in degrees by Simpson integration',area_diff='absolute Simpson 16 vs 32 difference in degrees',angle_diff='absolute loss discrepancy from endpoint angle difference in degrees',recover='first post-exit f regaining entry angle',lag_ratio='(recover − exit) / width',
lower='lowest included delta',upper='highest included delta',count='number of log points',width_power='log width slope',loss_power='log angular loss slope',edge_power='log right edge width slope',kind='interior, left or right clipped, or none',negative='negative samples for this entire drift across intervals, repeated per kind',rows='replayed v128 pairs',max_replay='maximum absolute replay discrepancy',blend_min='sampled minimum speed after minimization over f',max_prediction='max absolute predictor error in arc',max_stationarity='max abs Ns',min_speed='min stationary-branch speed',min_curvature='min absolute Nss',max_law='max v124 absolute law residual')
def schema():
    tables={}
    for name,key,cols in [
        ('profile','frame','vp vm det G1 E'),
        ('jets','step','critical_f critical slope curvature'),
        ('critical','','critical_f critical sampled right left curvature width_C loss_C edge_C golden_f golden_gap golden_level grid_f grid_level'),
        ('birth','delta','drift entry exit width midshift scaled_width scaled_loss edge_width scaled_edge max_residual loss area_diff angle_diff recover lag_ratio'),
        ('fits','lower upper','count width_power loss_power edge_power'),
        ('stress','drift kind','entry exit negative loss area_diff angle_diff recover lag_ratio'),
        ('guards','','rows max_replay blend_min max_prediction max_stationarity min_speed min_curvature max_law')]:
        keys=('x y model n '+key).split()
        tables[name+'.csv']=dict(key=keys,columns={k:F[k] for k in keys+cols.split()})
    return dict(tables=tables,source='scripts/inspect_population_geometry_v129.py using v110 and v128 or analytic fixture',units='Dimensionless normalized arc and root heights. EF weight f. Slopes per f. Drift per f. Angles in degrees.',filters='Complete uniform profiles. Fits use inclusive delta ranges. Recovery metrics for interior windows only.',missing='Empty if unavailable coarser grid, clipped or absent window, or no resolved return before boundary. No guard rows in synthetic runs.')
def board(cases,dest,label):
    text=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(cases,separators=(',',':'),allow_nan=False))
    dest.write_text(text)
def save(out,dest,demo):
    dest.mkdir()
    tables=schema()['tables']
    for name,spec in tables.items():
        with (dest/name).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=spec['columns']);wr.writeheader();wr.writerows(out[name[:-4]])
    label='Analytic control' if demo else 'VM measurements'
    S=out['critical'];n=max(r['n'] for r in S)
    lines=['# Population Geometry v129 | '+label,'','## Critical levels and near-threshold powers at '+str(n)+' panels','','|Source|Model|Fold f|Negative λ|Right λ|Width power|Loss power|Edge power|Lag / width at 1e−7|','|---|---|---:|---:|---:|---:|---:|---:|---:|']
    cases=[]
    for r in S:
        def select(k):return [q for q in out[k] if all(r[j]==q[j] for j in ('x','model','n'))]
        fits=select('fits');birth=select('birth')
        if r['n']==n:
            t=birth[-1]['lag_ratio']
            lines.append('|{x}|{model}|{critical_f:.8f}|{critical:.9f}|{right:.8f}|'.format(**r)+'{width_power:.6f}|{loss_power:.6f}|{edge_power:.6f}|'.format(**fits[-1])+('—' if t is None else f'{t:.6f}')+'|')
        cases.append(dict(**r,points=[[q[k] for k in ('frame','vp','vm','det','E')] for q in select('profile')],birth=birth,stress=select('stress'),fit=fits[-1]))
    lines+=['','## Diagnostics','',f"- Uniform pairs {len(out['profile'])}",f"- Interior windows {len(out['birth'])}",f"- Resolved returns {sum(q['recover'] is not None for q in out['birth'])}"]
    for table,k in [('critical','grid_level'),('critical','grid_f'),('critical','golden_gap'),('critical','golden_level'),('guards','max_replay'),('birth','max_residual'),('birth','area_diff'),('birth','angle_diff')]:
        z=[abs(r[k]) for r in out[table] if r[k]!=None]
        if z:lines.append(f'- Maximum absolute {k} {max(z):.6g} over {len(z)} values')
    lines+=['','The reported fit uses 1e−7 through 1e−4 relative to each case’s own threshold. Compare the other bands and grid shifts before interpreting the finest excesses. The positive onset is tied to the chosen domain. Signs on finite grids are numerical evidence only.']
    if demo:lines+=['','The fixture repeats with three labels. It provides no grid convergence evidence.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=sys.version,rows={k:len(out[k[:-4]]) for k in tables}),indent=2))
    board(cases,dest/'population_geometry_v129_recovery.html',label)
if __name__=='__main__':(R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
