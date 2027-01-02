"""Portable CSV, scientific summary and self-contained HTML. Standard library only."""
import csv, json, math, sys, platform
from collections import defaultdict
from pathlib import Path
import report133 as prev
R=Path(__file__).resolve().parents[1]
F=dict(prev.F)
F.update(tol='requested absolute stationary derivative threshold',phase='native or half-step shifted width mesh',
    ratio='selected directional return',balance='signed relative area at R=1/2',error='achieved relative area error',
    edge_norm='max absolute endpoint rate normalized by loss',solved='new individual crest refinements on this evaluation, including cache misses only',
    target='count stopped on strict residual criterion',stalled='count at identical next abscissa',limit='count exhausting 44 iterations',
    worst='largest achieved absolute stationary residual for new solves, zero if none',branch='crest sign +1 or -1',
    calls='individual crest refinements',iterations='total iterations',max_iterations='largest loop count',worst_f='frame with first worst residual',
    max_miss='largest returned residual among target misses or 0',probe='16001 dip endpoint w, 0.006 or 0.007',
    dip_step='backward change ending at probe, native only',min_step='minimum successive backward step in common dip band',
    step_end='width ending minimum step',even_edge='E at 0.003',nonnegative_even='number of E >= 0 samples',
    sign_mismatch='number of directional samples whose ratio and area offsets have like nonzero sign',
    maxima='active sampled local maximum count',omitted='omitted width in primary cubic band',
    rho_loo='peak / C after a single omission',delta_rho='rho_loo minus rho',
    loo_attempts='single deletions attempted',loo_valid='single deletions retaining a usable fit',
    loo_min='lowest valid single-deletion ratio',loo_max='highest valid single-deletion ratio',
    influence_w='width with largest absolute deletion effect',max_effect='largest absolute single-deletion effect on rho',
    shift_status='above, below, mixed or unresolved after checks at this aggregation level',misses='total stalled plus limit exits',
    positive='number of positive direct midpoint slopes',envelope_low='lowest available fit or omission bound in comparison settings',
    envelope_high='highest available fit or omission bound in comparison settings',
    phase_span='max available difference of matched primary rho across phases at middle settings',
    tol_span='max available difference of matched primary rho between middle tolerances',cross_range='spread in primary C across all comparison settings if complete',
    stress_status='2e-15 stress result or missed_target',dip='local dip assessment from both orders, phases and middle settings against native baseline',
    edge='E at w=0.003 across comparison settings and orders',phase_cases='number of comparison settings',
    review_cases='flagged comparison settings',previous='prior requested tolerance',d_cross='new C minus previous C',
    d_peak='new P minus previous P',d_rho='new ratio minus previous ratio',d_worst='new max residual minus previous max',
    achieved='1 if neither matched setting missed a target',cases='number of configurations',
    above='count with verified positive shift',below='count with verified negative shift',mixed='count with conflicting shift diagnostics',
    unresolved='count lacking usable sign verdict',dip_removed='configurations with dip removed',dip_persistent='configurations with dip persistent',
    prior_match='same side within native v133 bracket at matching order',prior_gap='max shared ratio difference from v133, baseline native only',
    review='one or more flags, see reasons',reasons='comma-separated flags',status='v133 fit and midpoint status before v134 guards')
base='x y model n'
setting=base+' tol phase'
S={name:(k.replace(base,setting),cols) for name,(k,cols) in prev.S.items() if name not in ('comparison','sensitivity')}
S['summary']=(setting,S['summary'][1]+' loo_attempts loo_valid loo_min loo_max influence_w max_effect shift_status misses worst positive')
S.update(evaluations=(setting+' order side width','ratio balance error edge_norm level_gap bad_sign solved target stalled limit worst'),
    stops=(setting+' branch','calls target stalled limit iterations max_iterations worst worst_f max_miss'),
    features=(setting+' order','side probe dip_step min_step step_end even_edge nonnegative_even sign_mismatch maxima seed'),
    crests=(setting+' order side event','width ratio'),omissions=(setting+' omitted','rho_loo delta_rho'),
    resolution=(base,'side cross peak rho envelope_low envelope_high phase_span tol_span cross_range shift_status stress_status dip edge phase_cases review_cases misses'),
    continuation=(base+' phase tol','previous d_cross d_peak d_rho d_worst achieved'),
    bridges=('x y','cases above below mixed unresolved shift_status envelope_low envelope_high dip_removed dip_persistent'))

def schema():
    tables={}
    for name,(k,cols) in S.items():
        tables[name+'.csv']=dict(key=k.split(),columns={j:F[j] for j in (k+' '+cols).split()})
    return dict(tables=tables,units='EF frame weight, dimensionless return ratios and widths, derivatives per width. Raw values in CSV.',
        source='v134 solver using the archived v110 to v133 inputs or analytic controls',
        filters='All cases retained. Summary uses order 32, middle-radius cubic. Resolution uses 2e-14 native as display estimate and the two middle targets on both meshes for comparisons.',
        missing='Empty if not applicable or unavailable. For analytic controls the geometry stop and guard tables are empty and only the main tolerance is used. See README for the review rules.')

def export_csv(out,dest):
    assert set(out)<=set(S)
    for name,spec in schema()['tables'].items():
        cols=spec['columns']
        with (dest/name).open('w',newline='') as fp:
            wr=csv.DictWriter(fp,fieldnames=cols)
            wr.writeheader()
            seen=set()
            for row in out.get(name[:-4],[]):
                if set(row)!=set(cols):raise ValueError((name,set(row)^set(cols)))
                ids=tuple(row[k] for k in spec['key'])
                if ids in seen:raise ValueError((name,ids))
                seen.add(ids)
                if any(isinstance(v,float) and not math.isfinite(v) for v in row.values()):raise ValueError(name)
                wr.writerow(row)
    (dest/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2,ensure_ascii=False)+'\n')

def render(payload,path):
    raw=(R/'scripts/template134.html').read_text()
    path.write_text(raw.replace('@PAYLOAD@',json.dumps(payload,separators=(',',':'),ensure_ascii=False,allow_nan=False).replace('</','<\\/')))

def preflight():
    with (R/'preview/preflight.csv').open() as fp:
        return [[float(t['tol']),float(t['width']),float(t['ratio']),int(t['stalled'])+int(t['limit']),int(t['solved']),float(t['worst'])] for t in csv.DictReader(fp)]

def preview():
    H=R/'inputs/v133'
    def read(name):
        with (H/(name+'.csv')).open() as fp:return list(csv.DictReader(fp))
    old={};pts=defaultdict(list)
    for s in read('summary'):
        k=(s['x'],s['model'],s['n'])
        old[k]=dict(x=int(s['x']),y=int(s['y']),model=s['model'],n=int(s['n']),tol=2e-13,phase='native',side=s['side'],
            cross=float(s['cross']),rho=float(s['rho']),peak=float(s['peak']),shift_status='v133 · '+s['status'],
            reasons=s['reasons'],misses=None,worst=None,positive=None)
    for r in read('paired'):
        if r['order']=='32':
            k=(r['x'],r['model'],r['n'])
            pts[k].append([float(r[j]) for j in ('width','forward','backward')])
    for k,s in old.items():s.update(rows=pts[k])
    render(dict(mode='v133 archive + v134 preflight',preview=True,controls=False,probe=preflight(),cases=list(old.values())),
           R/'preview/population_geometry_v134_stationarity_v133_preview.html')

def save(out,dest,demo,workers):
    dest.mkdir()
    export_csv(out,dest)
    meta=dict(python=sys.version,platform=platform.platform(),synthetic=demo,workers=workers,rows={k:len(out.get(k,[])) for k in S},
        reference='inputs/v133',targets=sorted({r['tol'] for r in out['summary']},reverse=True),
        source_sha256=__import__('hashlib').sha256((R/'SOURCE_SHA256.txt').read_bytes()).hexdigest() if (R/'SOURCE_SHA256.txt').exists() else None)
    (dest/'run_report.json').write_text(json.dumps(meta,indent=2)+'\n')
    def key(r):return tuple(r[k] for k in setting.split())
    pts=defaultdict(list)
    for r in out['paired']:
        if r['order']==32:pts[key(r)].append([r[j] for j in ('width','forward','backward')])
    mode='Analytic self-test' if demo else 'VM measurements'
    cases=[dict(s,rows=pts[key(s)]) for s in out['summary']]
    render(dict(mode=mode,preview=False,controls=demo,probe=[] if demo else preflight(),cases=cases),
        dest/'population_geometry_v134_stationarity.html')
    report=['# Population Geometry v134 | '+mode,'',
        'The primary display uses the native mesh, order 32 and a target of 2e−14. Each shift verdict includes both width meshes.',
        'Synthetic controls exercise the analysis with known polynomial primitives. They contain no crest solves.' if demo else
        'The two comparison thresholds are 5e−14 and 2e−14. The 2e−15 pass is a stress test. See README for the sign rules and the separate edge and dip checks.', '']
    if not demo:
        report+=['## Across nine settings per bridge','','|Source|Above|Below|Mixed|Unresolved|Shift|Dips removed|Dips persistent|',
                 '|---|---:|---:|---:|---:|---|---:|---:|']
        for q in out['bridges']:
            report.append('|{x}|{above}|{below}|{mixed}|{unresolved}|{shift_status}|{dip_removed}|{dip_persistent}|'.format(**q))
        report+=['','Dip counts apply only to 16001. A sampled dip persisting on both meshes would still need an independent geometry check.',
                 '','## Achieved stationarity','','|Target|Crest solves|Stalls|Iteration caps|Largest residual|','|---|---:|---:|---:|---:|']
        for tol in meta['targets']:
            g=[q for q in out['stops'] if q['tol']==tol]
            report.append('|'+ '|'.join(map(str,[tol,*[sum(r[j] for r in g) for j in ('calls','stalled','limit')],max(r['worst'] for r in g)]))+'|')
        report+=['','## Diagnostics by requested tolerance','','|Target|Settings|Flagged|Single selected crossing at both orders|Positive direct slopes|Available slopes|','|---|---:|---:|---:|---:|---:|']
        for tol in meta['targets']:
            g=[q for q in out['summary'] if q['tol']==tol]
            report.append('|'+ '|'.join(map(str,[tol,len(g),sum(q['review'] for q in g),sum(q['side']!='unresolved' for q in g),sum(q['positive'] for q in g),sum(q['tol']==tol for q in out['midpoint'])]))+'|')
    report+=['','## Peak-to-crossing ratio','','|Source|Model|Panels|Side|Primary ρ|Low|High|Shift|Dip|Edge|Stress|',
             '|---|---|---:|---|---:|---:|---:|---|---|---|---|']
    for q in out['resolution']:
        report.append('|'+'|'.join('—' if q[k] is None else f'{q[k]:.9g}' if isinstance(q[k],float) else str(q[k]) for k in
            'x model n side rho envelope_low envelope_high shift_status dip edge stress_status'.split())+'|')
    report+=['','Ranges describe the spread of available estimators. Read the verdict even if a partial range lies wholly above half. Missing or excluded settings remain in the detailed tables. Geometric transport at fixed drift alone cannot establish feedback or intrinsic time dynamics.']
    (dest/'SCIENTIFIC_REPORT.md').write_text('\n'.join(report)+'\n')

if __name__=='__main__':
    (R/'csv_dictionary.json').write_text(json.dumps(schema(),indent=2,ensure_ascii=False)+'\n')
    preview()
