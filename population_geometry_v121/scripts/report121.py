import csv,json,sys,statistics as st
from pathlib import Path
R=Path(__file__).resolve().parents[1]
def save(out,dest,demo):
    dest.mkdir()
    tables=json.loads((R/'csv_dictionary.json').read_text())['tables']
    for k,b in tables.items():
        with (dest/(k+'.csv')).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=b['columns']);wr.writeheader();wr.writerows(out[k])
    label='Synthetic control' if demo else 'VM measurements'
    report=['# Population Geometry v121 | '+label,'','Arc alignment. Each method and smoothing radius pools all bridges, models and ten phase settings. Counts are correlated.','',
    '|Method|Radius|N|Changes|Unresolved|Median cell spacing at exchange|Mirror wins / valid|','|---|---:|---:|---:|---:|---:|---:|']
    keys=sorted(set((r['method'],r['radius'],r['n']) for r in out['runs']))
    for m,h,n in keys:
        def subset(k):return [r for r in out[k] if (r['method'],r['radius'],r['n'])==(m,h,n)]
        events=subset('events');d=[r['cells'] for r in events if r['cells'] is not None];a=subset('stability')
        report.append(f"|{m}|{h}|{n}|{len(events)}|{len(events)-len(d)}|{round(st.median(d),4) if d else '—'}|{sum(r['wins'] for r in a)} / {sum(r['valid'] for r in a)}|")
    p=out['persistence']
    report+=['','## Unshifted refined events','',f"{len(p)} anchors. {sum(r['source_hits']==r['observer_hits']==r['joint_hits']==3 and r['other_grids']==2 for r in p)} have reciprocal unique matches for all nine shifts at their own resolution and both other unshifted grids.",'','Review per-bridge phase ranges and grid differences in stability.csv. A finite set of reconstructions does not prove a continuous limit.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(report)+'\n')
    (dest/'run_report.json').write_text(json.dumps(dict(synthetic=demo,python=sys.version,rows={k:len(out[k]) for k in tables}),indent=2))
    board={k:out[k] for k in ('runs','stability','persistence')}
    text=(R/'scripts/template.html').read_text().replace('@LABEL@',label).replace('@DATA@',json.dumps(board,separators=(',',':'),allow_nan=False)).replace('@PLOT@',(R/'inputs/plotly.min.js').read_text())
    (dest/'population_geometry_v121_mesh.html').write_text(text)
