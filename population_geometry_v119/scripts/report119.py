from pathlib import Path
import json
from collections import Counter
R=Path(__file__).resolve().parents[1]
def export(o,out,D,run):
    mode='SYNTHETIC ONLY · Artificial signed crests' if run['synthetic'] else 'VM measurements · PCHIP shape4'
    N=D['grids'][-1]
    t=['# '+D['title'],'',mode,'','## Frame sensitivity at finest resolution','','Positive balance favors the positive crest. Frame 0 is CF, frame 1 is EF. Review indicates a continuation warning.','',
       '|Bridge|Model|Alignment|Lowest balance|Highest balance|Verdict|','|---|---|---|---:|---:|---|']
    for r in out['envelope']:
        if r['n']==N:t+=[f"|{r['x']} → {r['y']}|{r['model']}|{r['mode']}|{r['lower']}|{r['upper']}|{r['verdict']}|"]
    t+=['','## Mirror beats both direct and flat controls','','Counts are correlated comparisons. Clipped widths are separated.','',
        '|Source|Mode|Clipped|Wins|Eligible|','|---|---|---|---:|---:|']
    for k in sorted(set((r['x'],r['mode'],r['clipped']) for r in out['affinity'])):
        a=[r for r in out['affinity'] if (r['x'],r['mode'],r['clipped'])==k and r['flag']=='ok']
        t+=[f'|{k[0]}|{k[1]}|{k[2]}|{sum(r["beats_both"] for r in a)}|{len(a)}|']
    t+=['','## Reference to back interpolation on the target bridge','','|Grid|Frame|Left|Right|Broken intervals|','|---|---|---|---|---|']
    for r in out['handover']:
        if r['frame'] in (0,.5,1):t+=[f"|{r['n']}|{r['frame']}|{r['left']}|{r['right']}|{r['breaks']}|"]
    t+=['','Frame flags · '+str(dict(Counter(r['flag'] for r in out['crests']))),
        'Maximum projection rotation residual · '+str(max(r['rotation_error'] for r in out['crests'])),
        'This identity checks coordinates. Dominance can still change with frame. Brackets describe sampled sign changes along an artificial coefficient path.']
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(t)+'\n',encoding='utf8')
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    data={k:[r for r in v if r['n']==N] for k,v in out.items()}
    page=(R/'scripts/template.html').read_text().replace('__MODE__',mode).replace('__DATA__',json.dumps(data,allow_nan=False)).replace('__PLOT__',(R/'inputs/plotly.min.js').read_text())
    (o/'population_geometry_v119_affinity.html').write_text(page,encoding='utf8')
