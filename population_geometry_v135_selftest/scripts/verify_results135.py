"""Re-read exports and cross-check grid, provenance, keys, conditions and totals before release."""
import csv, json, math, sys
from pathlib import Path
from collections import Counter, defaultdict
from inspect_population_geometry_v135 import (v, R, PH, PAIRS, POOL, TOLS, MAIN, ORDERS, GRIDS,
      WIDTHS, need, ident, key, old, refs, both)
def verify(dest,source=None):
    info=json.loads((dest/'run_report.json').read_text())
    demo=info['synthetic']
    if source:need(info['source_sha256']==v.sha(source/'SOURCE_SHA256.txt'),'source digest')
    schema=json.loads((dest/'csv_dictionary.json').read_text())
    need(set(info['rows'])=={n.removesuffix('.csv') for n in schema['tables']},'table coverage')
    n=5 if demo else 54
    expect={((1,2,m,0,MAIN)) for m in old.CONTROLS} if demo else {
           (x,y,m,k,t) for x,y in v.D['bridges'] for m in v.D['models'] for k in v.D['grids'] for t in TOLS}
    seen=defaultdict(set)
    charged=Counter()
    solved=Counter()
    guards=Counter()
    scans=defaultdict(set)
    rows=defaultdict(list)
    for name,spec in schema['tables'].items():
        ids=set()
        label=name[:-4]
        with (dest/name).open(encoding='utf8',newline='') as fp:
            rd=csv.DictReader(fp)
            need(rd.fieldnames==list(spec['columns']),'header '+name)
            for q in rd:
                idx=tuple(q[f] for f in spec['key'])
                need(idx not in ids,'duplicate '+name)
                ids.add(idx)
                if 'tol' in q:
                    g=ident(q)
                    need(g in expect,'unknown setting')
                    if 'phase' in q:p=g+(q['phase'],)
                    if label=='paired':
                        scans[p+(int(q['order']),)].add(float(q['width']))
                    if label in ('evaluations','probes'):
                        fresh=int(q['solved'])
                        need(fresh==sum(int(q[j]) for j in ('target','stalled','limit')),'instrument')
                        if fresh:charged[p]+=fresh
                    if label=='guards':guards[p]=int(q['solves'])*2
                    if label=='stops':solved[p]+=int(q['calls'])
                    if label=='matched':
                        seen[g].add((int(q['order']),q['phase'],float(q['radius']),int(q['degree'])))
                    if label=='sensitivity' and q['shift_status'] in ('above','below'):
                        above=q['shift_status']=='above'
                        need(not q['reasons'] and not int(q['misses']) and int(q['valid_fits'])==84,'guard bypass')
                        need(float(q['rho_min'])>.5 if above else float(q['rho_max'])<.5,'signed bound')
                        need(float(q['direct_low'])>0 if above else float(q['direct_high'])<0,'slope')
                if label in ('sensitivity','resolution','bridges','persistence','replay'):rows[label].append(q)
        need(len(ids)==info['rows'][label],'row count '+name)
    need(len(scans)==8*n and len(rows['sensitivity'])==n and len(expect)==n,'coverage')
    need(set(ident(q) for q in rows['sensitivity'])==expect,'jobs')
    for g in expect:
        for ph in PH:
            for i in ORDERS:need(sorted(scans[g+(ph,i)])==list(GRIDS[ph]),'widths')
    need(charged==solved==guards,'tracing total')
    need(len(rows['replay'])==(0 if demo else 54*350),'replay coverage')
    for q in rows['sensitivity']:
        g=ident(q)
        if q['side']!='unresolved':
            need(len(seen[g])==84,'projection design')
            if not demo:need(float(q['center'])==float(refs()[key(q)]['cross'])/2,'frozen center')
    need(len(rows['resolution'])==(5 if demo else 27),'resolution')
    need(len(rows['bridges'])==(1 if demo else 3) and len(rows['persistence'])==(0 if demo else 3),'rollup')
    for r in rows['resolution']:
        group=[q for q in rows['sensitivity'] if key(q)==key(r)]
        need(len(group)==(1 if demo else 2),'setting pairs')
        if r['shift_status'] in ('above','below'):
            need(r['shift_status']==both(q['shift_status'] for q in group),'combined')
    if not demo:need(len(guards)>=54*4,'missing guards')
    print('V135 TABLES VERIFIED',len(schema['tables']),'jobs',n,'paired rows',info['rows']['paired'],'crest calls',sum(charged.values()))
if __name__=='__main__':verify(Path(sys.argv[1]),R if (R/'SOURCE_SHA256.txt').is_file() else None)
