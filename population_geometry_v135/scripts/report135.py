"""v135 data export, interactive board, preview and report. Standard library only."""
import csv, json, math, sys, platform
from collections import defaultdict
from pathlib import Path
import report134 as legacy
from inspect_population_geometry_v135 import (R,REF,TITLE,v,old,ident,key,need,PH,PAIRS,POOL,MAIN,MID,TOLS,
                                              ORDERS,fit,radii,check_grids,load,PROTOCOL,sub,high,low)
F=dict(legacy.F)
F.update(phase='native, quarter, shifted or three_quarter. Matched fits add even_pair, odd_pair and pooled. Probe solves use probe.',
    center='Frozen window center, half the archived v134 primary crossing. Controls use the native half crossing.',
    origin='mid for C/2 or fit for the pooled primary peak',offset='signed integer step from origin',
    inner_drop='center ratio minus higher immediate neighbor',outer_drop='center ratio minus higher neighbor two steps away',
    gain='direct R at fitted peak minus direct R at C/2, same order',
    lo='first sampled width in fit band',hi='last sampled width in fit band',valid='concave interior peak and midpoint covered',
    d_forward='forward return minus matching v134 VM return',d_backward='backward return minus matching v134 VM return',
    held='interior withheld samples',rmse='root mean square held-out prediction residual',
    notch_depth='min R(0.00775,0.00825) minus R(0.008), 16001 only',fine_depth='min R(0.007875,0.008125) minus R(0.008), 16001 only',
    near_peaks='number of pooled sample peaks in [0.0075,0.0085], 16001 only',
    phase_span='range of the four fixed primary ratios, maximum over tolerances in resolution',
    pair_span='absolute difference of interleaved two-phase primary ratios, maximum in resolution',
    moving_span='range of the four moving-center peak widths divided by common C',
    phase_status='side of half for four fixed primary ratios',pair_status='side of half for two complementary pairs',
    moving_status='side of half for moving-seed estimates using common C',fixed_vs_moving='phase span divided by moving span',
    pair_vs_phase='pair span divided by phase span',relative_gap='phase span divided by absolute quartic prediction shift',
    fine_sign='direct slope sign at C/2 on the fine stencils at both orders',
    fine_status='additional corroboration grade from vertex gain, flanks, fine curvature and slope',
    prior_status='v134 combined shift verdict for this configuration',dip_band='sign of least pooled backward increment in the old dip band',
    old_notch='sign of depth at 0.008 using neighbors at ±0.00025',new_notch='sign of depth at 0.008 using neighbors at ±0.000125',
    old_positive='configurations with positive depth at coarse spacing',new_positive='configurations with positive depth at fine spacing',
    notch='persistence at both spacings on all arc grids under both orders and tolerances',
    prior_match='same side within matching v134 native scan interval at this order and tolerance',
    prior_gap='maximum absolute replay difference over shared v134 samples for native or shifted',
    tol_span='absolute change in primary pooled ratio between the two tolerances',
    status='legacy moving-window ratio and midpoint classification',shift_status='above, below, mixed or unresolved at stated aggregation',
    ratio='directional return at this width',radius='physical half width of the regression window',
    step='width increment',review='one or more single-phase review flags',reasons='comma-separated quality flags')
for p in PH+PAIRS:F[p]='order-32 matched primary ratio on '+p
K='x y model n'
T=K+' tol'
S={k:f for k,f in legacy.S.items() if k not in ('resolution','continuation','bridges')}
S.update(replay=(T+' phase order width','d_forward d_backward'),
  shape=(T+' order','side maxima seed dip_step notch_depth fine_depth near_peaks'),
  pooled_crests=(T+' order event','width ratio'),
  matched=(T+' order phase radius degree','center cross primary count lo hi peak rho midpoint_slope curvature fit_error valid'),
  point_cuts=(T+' phase omitted','rho_loo'),
  holdout=(T+' order phase','held count rho rmse max_error'),
  probes=(T+' order origin offset','phase step side width '+S['evaluations'][1]),
  flanks=(T+' order origin','width step ratio inner_drop outer_drop gain slope curvature rho_newton'),
  sensitivity=(T,'side center cross lower upper cross_span peak rho rho_min rho_max peak_span valid_fits native quarter shifted three_quarter even_pair odd_pair phase_span pair_span moving_span phase_status pair_status moving_status fixed_vs_moving pair_vs_phase quartic_rho relative_gap prior_gap misses direct_low direct_high fine_sign shift_status fine_status reasons'),
  resolution=(K,'side cross center peak rho rho_min rho_max phase_span pair_span tol_span dip_band old_notch new_notch shift_status fine_status prior_status misses'),
  bridges=('x y','cases above below mixed unresolved shift_status fine_status rho_min rho_max old_positive new_positive'),
  persistence=('x y model','old_notch new_notch dip_band notch'))
def schema():
    tables={}
    for name,(pk,cols) in S.items():
        fields={j:F[j] for j in (pk+' '+cols).split()}
        if name=='shape':fields['dip_step']='minimum increment among twelve adjacent intervals in the old dip band on 16001'
        if name=='holdout':fields['max_error']='maximum absolute prediction error on the excluded phase'
        if name in ('sensitivity','resolution','bridges'):
            fields.update(rho_min='minimum usable ratio with crossing, fit, single and whole-phase omission sensitivity',
                          rho_max='maximum usable ratio with crossing, fit, single and whole-phase omission sensitivity')
        if name=='sensitivity':
            fields.update(lower='smallest crossing bracket endpoint',upper='largest crossing bracket endpoint',
                          cross_span='range of crossing estimates over phases and orders',valid_fits='valid fixed fits of 84')
        if name=='persistence':
            for j in ('old_notch','new_notch','dip_band'):fields[j]+='. Ordered 1024 | 2048 | 4096.'
        if name=='point_cuts':fields['rho_loo']='fixed primary ratio after deletion, using common crossing'
        if name=='flanks':fields.update(slope='direct five-point slope at this origin',rho_newton='Newton update from this origin divided by C for negative curvature')
        tables[name+'.csv']=dict(key=pk.split(),columns=fields)
    return dict(tables=tables,units='EF frame weight, dimensionless recovery ratios and widths. Slopes per width.',
        source='v135 VM or analytic controls. Original inputs from v110 through v134.',
        filters='All cases retained. Summary contains moving-window diagnostics. Sensitivity uses fixed windows, order 32 and middle cubic for display. See README.',
        missing='Empty if unavailable, not applicable or division by zero. No real geometry and historical checks in controls. Missing estimates never count as a signed pass.')
def export_csv(out,dest):
    need(set(out)<=set(S),str(set(out)-set(S)))
    doc=schema()
    for name,spec in doc['tables'].items():
        cols=spec['columns']
        with (dest/name).open('w',newline='',encoding='utf8') as fp:
            wr=csv.DictWriter(fp,fieldnames=cols)
            wr.writeheader()
            seen=set()
            for row in out.get(name[:-4],[]):
                need(set(row)==set(cols),name+str(set(row)^set(cols)))
                ids=tuple(row[k] for k in spec['key'])
                need(ids not in seen,'duplicate '+name)
                seen.add(ids)
                need(all(not isinstance(v,float) or math.isfinite(v) for v in row.values()),'nonfinite '+name)
                wr.writerow(row)
    (dest/'csv_dictionary.json').write_text(json.dumps(doc,indent=2,ensure_ascii=False)+'\n',encoding='utf8')

def render(payload,path):
    raw=(R/'scripts/template135.html').read_text(encoding='utf8')
    need(raw.count('@DATA@')==1,'template')
    path.write_text(raw.replace('@DATA@',json.dumps(payload,separators=(',',':'),ensure_ascii=False,allow_nan=False).replace('</','<\\/')),encoding='utf8')

def preview():
    """Two genuine VM phases on 54 matched settings. Never add local probes to VM curves."""
    check_grids()
    load()
    ref={key(r):r for r in v.read(REF,'resolution')}
    rows=defaultdict(list)
    for r in v.read(REF,'paired'):
        if float(r['tol']) not in TOLS:continue
        if r['phase']=='shifted' and float(r['width']) in (.003,.073):continue
        rows[ident(r),int(r['order'])].append([float(r['width']),PH.index(r['phase']),float(r['forward']),float(r['backward'])])
    cases=[]
    for r in v.read(REF,'phase_contrast'):
        if float(r['tol']) not in TOLS:continue
        x,y,m,n,t=ident(r)
        a=ref[key(r)]
        c=float(r['cross'])
        center=float(a['cross'])/2
        radius=float(r['radius'])
        series={i:sorted(rows[ident(r),i]) for i in ORDERS}
        fixed=[]
        for i in (0,2,4):
            band=[dict(width=w,val=f if r['side']=='forward' else b) for w,j,f,b in series[32] if i==4 or j==i]
            z,_=fit(band,'val',center,radius,3,c)
            fixed.append(z['rho'])
        need(all(len(a)==173 for a in series.values()),'preview count')
        cases.append(dict(x=x,y=y,model=m,n=n,tol=t,side=r['side'],center=center,cross=c,radius=radius,
            rho=fixed[-1],native=fixed[0],shifted=fixed[1],even_pair=fixed[2],quarter=None,three_quarter=None,odd_pair=None,
            moving=[float(r['rho_native']),None,float(r['rho_shifted']),None],phase_span=abs(fixed[0]-fixed[1]) if None not in fixed else None,
            series=series,shift_status=a['shift_status'],fine_status=None,reasons='',prior_gap=None,probes=[]))
    need(len(cases)==54,'preview groups')
    pre=[]
    for r in v.read(R/'preview','preflight'):
        pre.append([float(r['width']),int(r['order']),float(r['ratio']),float(r['vm_backward']) if r['vm_backward'] else None])
    render(dict(mode='preview',cases=cases,pre=pre),R/'preview/population_geometry_v135_interleaved_v134_preview.html')
    (R/'csv_dictionary.json').write_text(json.dumps(schema(),ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    print('Preview verified across',len(cases),'settings and',len(pre),'local probe values.')

def board(out,dest,demo):
    series=defaultdict(lambda:defaultdict(list))
    for q in out['paired']:
        if q['phase']!='native' and q['width'] in (.003,.073):continue
        series[ident(q)][q['order']].append([q['width'],PH.index(q['phase']),q['forward'],q['backward']])
    cases=[]
    for q in out['sensitivity']:
        k=ident(q)
        pts={i:sorted(series[k][i]) for i in ORDERS}
        need(all(len(p)==345 for p in pts.values()),'board series')
        moving=[z['peak']/q['cross'] if q['cross'] and z['peak'] else None for z in out['summary'] if ident(z)==k]
        probes=[[r['order'],r['origin'],r['offset'],r['width'],r['ratio']] for r in out['probes'] if ident(r)==k]
        radius=radii(bool(q['center'] and q['center']<.015))[1]
        cases.append(dict(**q,series=pts,radius=radius,moving=moving,probes=probes))
    render(dict(mode='controls' if demo else 'measured',cases=cases,pre=[]),dest/'population_geometry_v135_interleaved.html')

def report(out,meta):
    lines=['# '+TITLE,'','Analytic controls only.' if meta['synthetic'] else 'VM measurements. All decisions use the full set of required checks.',
         '',f"Evaluated {len(out['paired']):,} paired grid observations, {len(out['crossings']):,} refined events and {len(out['probes']):,} extra direct checks.",
         '', '## Across model and arc settings','',
         '| Source | Partner | Above | Below | Mixed | Unresolved | Matched sign | Fine corroboration |',
         '|---|---|---|---|---|---|---|---|']
    for b in out['bridges']:
        lines.append('| '+' | '.join(str(b[j]) for j in 'x y above below mixed unresolved shift_status fine_status'.split())+' |')
    lines+=['','## Diagnostics by target','',
        '| Target | Settings | Individual crest calls | Missed stops | Four primary estimates span both sides | Pair span smaller |',
        '|---|---|---|---|---|---|']
    for t in ((MAIN,) if meta['synthetic'] else TOLS):
        s=[q for q in out['sensitivity'] if q['tol']==t]
        st=[q for q in out['stops'] if q['tol']==t]
        flips=sum(q['phase_status']=='mixed' for q in s)
        ratios=[q['pair_vs_phase'] for q in s if q['pair_vs_phase'] is not None]
        lines.append(f"| {t} | {len(s)} | {sum(q['calls'] for q in st):,} | {sum(q['stalled']+q['limit'] for q in st):,} | {flips} | {sum(r<1 for r in ratios)} of {len(ratios)} |")
    if out.get('persistence'):
        lines+=['','## 16001 near w = 0.008','',
           'Depth is the lower neighboring return minus the center return. Ordered arc resolutions are 1,024 / 2,048 / 4,096. A positive depth indicates a sampled depression.',
           '','| Model | Coarse neighbors | Fine neighbors | Both scales |','|---|---|---|---|']
        for q in out['persistence']:
            lines.append('| '+' | '.join(q[j].replace('|',' / ') for j in ('model','old_notch','new_notch','notch'))+' |')
    lines+=['','## Localized estimates','',
          'Pooled order 32, middle-radius cubic. Low and high include all available matched fits and omissions across both targets for VM runs. A displayed estimate can be unresolved.',
          '','| Source | Model | Panels | Side | Primary ρ | Low | High | Matched sign | Fine check |','|---|---|---|---|---|---|---|---|---|']
    for q in out['resolution']:
        lines.append('| '+' | '.join('—' if q[j] is None else f'{q[j]:.9g}' if isinstance(q[j],float) else str(q[j]) for j in 'x model n side rho rho_min rho_max shift_status fine_status'.split())+' |')
    lines+=['','Use sensitivity.csv for flags, matched.csv for every fit, holdout.csv for excluded-phase errors, probes.csv and flanks.csv for the independent sample checks. See README for the decision rules. Shared data and crossing brackets do not yield a statistical confidence interval.']
    return '\n'.join(lines)+'\n'
def save(out,dest,demo,workers):
    dest.mkdir()
    export_csv(out,dest)
    board(out,dest,demo)
    meta=dict(title=TITLE,protocol=PROTOCOL,synthetic=demo,workers=workers,python=sys.version,platform=platform.platform(),
        reference='inputs/v134',source_sha256=v.sha(R/'SOURCE_SHA256.txt'),v134_sha256=v.sha(REF/'SHA256SUMS'),
        targets=[MAIN] if demo else list(TOLS),rows={k:len(out.get(k,[])) for k in S})
    (dest/'run_report.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    (dest/'SCIENTIFIC_REPORT.md').write_text(report(out,meta),encoding='utf8')
if __name__=='__main__':preview()
