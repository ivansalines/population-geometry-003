import csv,json,sys
from pathlib import Path
R=Path(__file__).resolve().parents[1]
def schema():
    F=dict(x='source mask',y='target mask',model='coefficient case',n='Simpson panels per trajectory',frame='EF weight f',sp='positive crest arc coordinate',sm='negative trough arc coordinate',hp='positive height',hm='negative signed height',up='dsp/df',um='dsm/df',vp='dhp/df',vm='dhm/df',kp='second f derivative hp',km='second f derivative hm',G='arc gap sp minus sm',W='signed height span hp minus hm',G1='arc gap derivative',W1='span derivative',W2='span second derivative',Cs='mean arc coordinate',Ch='mean signed height',Cs1='dCs/df',Ch1='dCh/df',fixed='difference of fixed-arc second partials',motion='difference of motion contributions',plane_slope='dW/dG',left='lower frame bracket',right='upper frame bracket',kind='classification by W2',negative_turn='v125 trough turn',positive_turn='v125 peak turn',between='strictly inside individual turns',inside='1 for f in [0,1]',height_gap='slope root minus finest height estimate',plane_second='d²W/dG² at W1 zero',grid_delta='absolute change in turning f vs coarser grid',motion_share='motion / W2, signed',seed='frame of sampled span minimum',step='FD frame spacing',estimate='height-only Newton estimate',W2_fd='five-point span curvature',W1_fd='five-point span slope',G1_fd='five-point gap derivative',vp_fd='five-point positive slope',vm_fd='five-point negative slope',W2_error='absolute W2 discrepancy',G1_error='absolute G1 discrepancy',plane_fd='five-point estimate of d²W/dG²',samples='grid samples',max_G1='largest sampled gap derivative',min_G='smallest arc gap',min_W2='smallest span curvature',min_W='minimum sampled aperture',noncontracting='G1 >= 0 count',nonconvex='W2 <= 0 count',nondecreasing_steps='adjacent G increases or ties',reversals='number of W1 brackets',reopening_while_contracting='samples with W1 positive and G1 negative',stationary_height_center='abs Ch1 below 1e-12 count',rows='replayed v125 signed rows',max_replay='max absolute replay discrepancy',max_prediction='max predictor offset in arc',max_stationarity='max abs Ns',min_speed='min blended tangent norm',min_curvature='min absolute Nss',max_law='max v124 absolute law residual')
    b='x y model n'
    c=' sp sm hp hm up um vp vm kp km G W G1 W1 W2 Cs Ch Cs1 Ch1 fixed motion plane_slope'
    T={}
    for name,key,cols in [('paired',b+' frame',c),('turns',b+' frame',c+' left right kind negative_turn positive_turn between inside height_gap plane_second grid_delta motion_share'),('height_fits',b+' seed step',' estimate W2_fd'),('checks',b+' frame step',' W1_fd W2_fd G1_fd vp_fd vm_fd W2_error G1_error plane_fd'),('coverage',b,' samples max_G1 min_G min_W2 min_W noncontracting nonconvex nondecreasing_steps reversals reopening_while_contracting stationary_height_center'),('guards',b,' rows max_replay max_prediction max_stationarity min_speed min_curvature max_law')]:
        T[name]=dict(key=key.split(),columns={k:F[k] for k in (key+cols).split()})
    return dict(tables=T,source='scripts/inspect_population_geometry_v126.py with v125 paths and events or analytic fixture',units='Dimensionless root coordinates. Arc fractions s and EF weight f. Derivatives per EF weight unless noted.',filters='Coverage on uniform frames only. Turns on sign brackets. Checks on full centered stencils.',missing='Empty if near-zero denominator, no unique match or coarser grid unavailable. Demo has no parent guard records.')
def save(out,dest,demo):
    dest.mkdir()
    for k,b in schema()['tables'].items():
        with (dest/(k+'.csv')).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=b['columns']);wr.writeheader();wr.writerows(out[k])
    label='Synthetic control' if demo else 'VM measurements'
    n=max(r['n'] for r in out['coverage'])
    lines=['# Population Geometry v126 | '+label,'','## Collective turns at finest resolution','','|Source|Model|f|W|W″|G′|Height center slope|Between|','|---|---|---:|---:|---:|---:|---:|---:|']
    for r in out['turns']:
        if r['n']==n:lines.append('|{x}|{model}|{frame:.10f}|{W:.10f}|{W2:.6g}|{G1:.6g}|{Ch1:.6g}|{between}|'.format(**r))
    lines+=['','## Coverage by panel count','','|Panels|Pairs|Max G′|Min W″|Steps without contraction|W′ brackets|','|---|---:|---:|---:|---:|---:|']
    for i in sorted(set(r['n'] for r in out['coverage'])):
        a=[r for r in out['coverage'] if r['n']==i]
        lines.append(f"|{i}|{sum(r['samples'] for r in a)}|{max(r['max_G1'] for r in a):.6g}|{min(r['min_W2'] for r in a):.6g}|{sum(r['nondecreasing_steps'] for r in a)}|{sum(r['reversals'] for r in a)}|")
    lines+=['','## Diagnostics','']
    for table,k in [('turns','W1'),('turns','height_gap'),('turns','grid_delta'),('guards','max_replay'),('checks','W2_error'),('checks','G1_error')]:
        a=[abs(r[k]) for r in out[table] if r[k] is not None]
        if a:lines.append(f'- Maximum absolute {k} across all cases {max(a):.6g}')
    lines+=['','Repeated grids and models are correlated. The sampled signs are numerical evidence only. Check both centered step dependence and grid differences.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(lines)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=sys.version,rows={k:len(out[k]) for k in schema()['tables']}),indent=2))
    keys='frame sp sm hp hm W G W1 W2 G1 Cs Ch Cs1 Ch1 vp vm'.split()
    cases=[]
    for r in out['coverage']:
        def select(k):return [q for q in out[k] if all(r[j]==q[j] for j in ('x','model','n'))]
        turns=select('turns')
        cases.append(dict(**r,points=[{k:q[k] for k in keys} for q in sorted(select('paired')+turns,key=lambda q:q['frame'])],turns=turns))
    text=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(cases,separators=(',',':'),allow_nan=False))
    (dest/'population_geometry_v126_breathing.html').write_text(text)
if __name__=='__main__':(R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2))
