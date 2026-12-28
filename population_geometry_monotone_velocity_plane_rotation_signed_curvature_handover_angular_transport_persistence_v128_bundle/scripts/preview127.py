"""Generate a viewer from existing v127 measurements, without solving for new roots."""
import json
from itertools import groupby
from inspect_population_geometry_v128 import R,v,parent,orient,RAYS,inc
parent()
def key(q):return int(q['x']),int(q['y']),q['model'],int(q['n'])
def row(q):
    p=orient({k:float(q[k]) for k in ('frame','vp','vm','kp','km','G1')})
    del p['signed_k'],p['speed'],p['Ch2']
    return p
events=list(v.read(R/'inputs','events'))
cases=[]
for k,group in groupby(v.read(R/'inputs','path'),key):
    if k[2:]!=('reference',4096):continue
    a=[row(r) for r in group]
    a[0]['unwrapped']=a[0]['angle']
    for p,q in zip(a,a[1:]):q['unwrapped']=p['unwrapped']+inc(p,q)
    e=[dict(field=next(f for f,name in RAYS.items() if name==r['event']),frame=float(r['frame']),rate=row(r)['rate'],direction=int(r['direction'])) for r in events if key(r)==k]
    assert len(e)==4 and len(a)==1217
    cases.append(dict(x=k[0],y=k[1],model=k[2],n=k[3],points=a,events=sorted(e,key=lambda r:r['frame']),min_rate=min(p['rate'] for p in a),nonpositive=sum(p['rate']<=0 for p in a)))
assert len(cases)==3
html=(R/'scripts/template.html').read_text().replace('@LABEL@','Preview · v127 measurements only').replace('@DATA@',json.dumps(cases,separators=(',',':'),allow_nan=False))
html=html.replace('Events in the original frame','Four v127 events · curvature zeros await the v128 run')
(R/'preview/population_geometry_v128_rotation_v127_preview.html').write_text(html)
