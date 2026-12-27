import json
from pathlib import Path
fields=dict(x='source mask',y='destination mask',model='v110 coefficient reconstruction',n='interval count',source='source shift in cells',observer='arc evaluation shift in cells',method='tangent and interpolation choice',radius='per-pass half-width in normalized arc',frame='EF weight, first new sample for event rows',left='lower frame bound',right='upper frame bound',center='mean arc position of exchanging peaks at left bound',separation='absolute arc distance at left bound',cells='distance times n',depth='1 minus sampled valley minimum divided by smaller peak, floored at zero',direction='sign of incoming minus outgoing position',changes='leader ID changes',unresolved='changes without a refined pair',position='positive leader arc coordinate',height='positive leader normal displacement in root units',curvature='negative quadratic second derivative at positive peak in root units per normalized arc squared',peaks='number of positive local maxima',negative_at='strongest negative arc coordinate',direct='normalized direct RMS',mirror='normalized reflected RMS',flat='negative shape RMS from 1',margin='min(direct,flat) minus mirror, positive favors reflection',wins='positive margins',valid='eligible phases',other_grids='reciprocal matches among other zero-phase grids')
for k in ('source','observer','joint'):fields[k+'_hits']='reciprocal matches for '+k+' shift out of three'
for k in ('position','height','curvature'):
 fields[k+'_range']='phase max minus min of '+k
 fields[k+'_delta']='absolute change in median '+k+' vs next coarser grid'
base='x y model n method radius'
u=base+' source observer'
event=' left right center separation cells depth direction'
tables={}
for name,key,cols in [('runs',u,' changes unresolved'),('events',u+' frame',event),('persistence',u+' frame',event+' source_hits observer_hits joint_hits other_grids'),('envelope',u+' frame',' position height curvature peaks negative_at direct mirror flat margin'),('stability',base+' frame',' position height curvature position_range height_range curvature_range position_delta height_delta curvature_delta valid wins')]:
 tables[name]=dict(key=key.split(),columns={k:fields[k] for k in (key+cols).split()})
Path(__file__).resolve().parents[1].joinpath('csv_dictionary.json').write_text(json.dumps(dict(tables=tables,source='scripts/inspect_population_geometry_v121.py, v110 shape4 or demo',units='Dimensionless except as indicated. Stability uses medians over ten phases.',filters='Persistence uses only refined zero-phase anchors. Envelope and stability use 17 common frames.',missing='Empty for no finer localization, ineligible mirror windows or unavailable coarser grid.'),indent=2))
