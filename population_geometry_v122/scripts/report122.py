import json,csv,sys,statistics as st
from pathlib import Path
R=Path(__file__).resolve().parents[1]
def save(out,dest,demo):
    dest.mkdir()
    tables=json.loads((R/'csv_dictionary.json').read_text())['tables']
    for k,b in tables.items():
        with (dest/(k+'.csv')).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=b['columns']);wr.writeheader();wr.writerows(out[k])
    label='Synthetic control' if demo else 'VM measurements'
    report=['# Population Geometry v122 | '+label,'','## Implicit normal profile','',
    '|Bridge|Arc panels|Mirror wins|Median positive curvature|Max adjacent curvature change|Max stationary residual|Median absolute Hermite relative error|Verdict agreement|',
    '|---|---:|---:|---:|---:|---:|---:|---:|']
    for x,n in sorted(set((r['x'],r['n']) for r in out['crests'])):
        a=[r for r in out['crests'] if r['x']==x and r['n']==n];b=[r for r in out['comparison'] if r['x']==x and r['n']==n]
        delta=[r['curvature_delta'] for r in a if r['curvature_delta'] is not None]
        report.append(f"|{x}|{n}|{sum(r['margin']>0 for r in a)}/{len(a)}|{st.median(r['curvature'] for r in a):.7g}|{max(delta) if delta else '—'}|{max(r['stationarity'] for r in a):.3g}|{st.median(abs(r['relative_bias']) for r in b):.4g}|{sum(r['same_verdict'] for r in b)}/{len(b)}|")
    report+=['','## Validation','',f"Smallest sampled speed {min(r['min_speed'] for r in out['arcs']):.5g}. Maximum normalized inverse residual {max(r['inverse_error'] for r in out['arcs']):.3g}.",'']
    for n,h in sorted(set((r['n'],r['step']) for r in out['checks'])):
        e=[r['relative_error'] for r in out['checks'] if r['step']==h and r['n']==n]
        report.append(f"- Panels {n}, step {h}, maximum relative stencil difference {max(e):.5g}")
    report+=['','Inspect checks and grid deltas before inferring stability. Tiny inversion residuals concern the numerical arc map. Signs are strict comparisons and rows are correlated.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(report)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=sys.version,rows={k:len(out[k]) for k in tables}),indent=2))
    text=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(out,separators=(',',':'),allow_nan=False)).replace('@PLOT@',(R/'inputs/plotly.min.js').read_text())
    (dest/'population_geometry_v122_curvature.html').write_text(text)
