from pathlib import Path
import csv,json
R=Path(__file__).resolve().parents[1]
fields={}
def add(unit,**kw):
    for k,v in kw.items():fields[k]=dict(unit=unit,meaning=v)
add('mask',x='source support',y='destination support')
add('label',model='archived reconstruction or toy',mode='time or normalized arc',verdict='positive, negative, sensitive or review across sampled frames',flag='tracking or sampling warning, ok otherwise')
add('count',n='intervals per profile',index='bracket number per frame and grid',breaks='adjacent interpolation intervals excluded',flags='frames with warnings')
for k in ('neg','pos'):
    add('count',**{k+'_count':'candidate extrema of this sign',k+'_rank':'amplitude rank of selected extremum, 1 largest'})
    add('diagnostic p',**{k:'signed interpolated extremum'})
    add('fraction',**{k+'_at':'selected extremum location'})
add('binary',clipped='requested width reduced',beats_both='reflected RMS below direct and flat',found='bracket observed')
add('diagnostic p',normal='signed normal displacement',rotation_error='maximum absolute rotation identity error')
add('radian',max_angle='largest absolute departure from midpoint tangent')
add('fraction',position='progress or arc fraction',frame='EF weight in center curve',width='requested half-width',used='actual common half-width',offset='local signed offset',mix='coefficient interpolation parameter',left='lower mix value',right='upper mix value')
add('dimensionless',balance='positive magnitude minus negative magnitude over sum',lower='minimum sampled balance',upper='maximum sampled balance',first='negative normalized trace',direct='normalized positive trace in shapes, direct RMS in affinity',mirror='reflected normalized positive trace in shapes, reflected RMS in affinity',flat='negative profile RMS against unit level')
tables={}
for n,(pk,f) in dict(crests=('model mode n frame','original models and resolutions'),affinity=('model mode n frame width','three anchor frames with both signs and at least four steps per side'),envelope=('model mode n','all original profiles'),shapes=('model mode n frame width offset','finest midpoint comparison'),profiles=('model mode n frame position','finest midpoint projection'),mix=('mix n frame','supplemental arc experiment'),handover=('n frame index','detected brackets or missing row')).items():
    with (R/'preview/synthetic'/(n+'.csv')).open() as h:cols=next(csv.reader(h))
    tables[n+'.csv']=dict(primary_key=['x','y']+pk.split(),columns={k:fields[k] for k in cols},filter=f,source='v118 profiles with v110 terms and events or synthetic fixture',generator='scripts/inspect_population_geometry_v119.py',missing='Blank for unavailable measurements. See flag, found and breaks. Signed quantities may be negative.')
(R/'csv_dictionary.json').write_text(json.dumps(tables,indent=2))
