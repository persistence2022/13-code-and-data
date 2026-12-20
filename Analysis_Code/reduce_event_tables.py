from pathlib import Path
import json,csv,hashlib,datetime
import sys
R=Path(__file__).resolve().parents[1]
D=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else R/'Data'
def read(p):return json.loads(p.read_text(encoding='utf8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def writej(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def rows(x):return [] if not x else ([x] if isinstance(x[0],(int,float)) else x)
def ids(x):return [int(x)] if isinstance(x,(int,float)) else [int(i) for i in x]
def csvout(name,fields,data):
 with (D/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(data)
fam=read(D/'S2_Family_Events.json'); tracks=read(D/'S2_Controlling_Sets.json'); roots=read(D/'S2_Envelope_Root_Diagnostics.json')
assert len(fam)==34 and len(tracks)==2554 and len(roots)==68
assert tuple(sum(v[k] for v in fam) for k in ['contact_intervals','material_counting_cells','counting_cuts'])==(1235,483149,1583)
comparison=[];events=[]
for f in fam:
 comparison.append(dict(family=f['case_id'],contact_cells=f['contact_intervals'],material_counting_cells=f['material_counting_cells'],comparison_cuts=f['counting_cuts'],first_release_amplitude=f['first_release'],strict_exchanges_m3=len(rows(f['strict_events_m3'])),strict_exchanges_m5=len(rows(f['strict_events_m5']))))
 for m in [3,5]:
  for e in rows(f[f'strict_events_m{m}']):
   events.append(dict(family=f['case_id'],m=m,amplitude=e[0],left_representative=int(e[1]),right_representative=int(e[2]),maximum_demand=e[3],left_material_demand=e[4],right_material_demand=e[5]))
csvout('S2_Family_Comparison.csv',list(comparison[0]),comparison)
csvout('S2_Strict_Exchanges.csv',list(events[0]),events)
trows=[dict(family=t['case_id'],m=t['m'],left=t['left'],right=t['right'],representative=t['representative'],numerical_controlling_set=';'.join(map(str,ids(t['numerical_controlling_set']))),source_envelope_interval=t['source_envelope_interval']) for t in tracks]
csvout('S2_Controlling_Sets.csv',list(trows[0]),trows)
o=next(f for f in fam if f['case_id']=='O4_P10');ot=[t for t in tracks if t['case_id']=='O4_P10']
for m in [3,5]:
 ee=rows(o[f'strict_events_m{m}']);assert len(ee)==1
 a=ee[0][0]
 assert all(ids(t['numerical_controlling_set'])==([129] if (t['left']+t['right'])/2<a else [177]) for t in ot if t['m']==m)
oevents=[dict(event='First contact release',m='3 and 5',amplitude=o['first_release'],left_controlling_set='129',event_controlling_set='129',right_controlling_set='129',demand_at_exchange='',polynomial_demand_difference='',contact_channel=4,endpoint_index=20)]
for m in [3,5]:
 e=rows(o[f'strict_events_m{m}'])[0]; rd=next(r for r in roots if r['case_id']=='O4_P10' and r['m']==m)
 rr=min(rows(rd['envelope_tie_roots']),key=lambda v:abs(v[0]-e[0]));assert abs(rr[0]-e[0])<2e-11
 oevents.append(dict(event='Governing-material exchange',m=m,amplitude=e[0],left_controlling_set='129',event_controlling_set='129;177',right_controlling_set='177',demand_at_exchange=e[3],polynomial_demand_difference=rr[3],contact_channel='',endpoint_index=''))
csvout('S2_O4P10_Events.csv',list(oevents[0]),oevents)
dictionary=[]
def df(file,field,definition,unit='dimensionless'):
 dictionary.append(dict(file=file,field=field,definition=definition,unit=unit))
for field,definition in [('family','Stable input-family identifier; O identifies one of four fixed operators, P a development history, PH a controlled-phase history, and PRE80/PRE120 proportional preload.'),('contact_cells','Number of open amplitude intervals in the common contact partition of the 33 sampled endpoints.'),('material_counting_cells','Sum of final material-specific counting intervals over all 384 material points.'),('comparison_cuts','Additional adaptive cuts introduced by counting comparisons; this is not the total number of material-cell boundaries.'),('first_release_amplitude','Minimum positive all-contact admissibility threshold over nodes and stored endpoints; may lie outside [0.01,1.2].'),('strict_exchanges_m3','Number of adjacent envelope open intervals whose numerical controlling sets have empty intersection, for exponent 3.'),('strict_exchanges_m5','Same definition for exponent 5.')]:df('S2_Family_Comparison.csv',field,definition)
for field,definition in [('left; right','Open amplitude interval boundaries.'),('numerical_controlling_set','Semicolon-separated material IDs whose midpoint demands lie within 5e-11 times the maximum demand. This is a numerical candidate set, not an exact coefficient-identity assertion.'),('representative','Smallest selected representative returned by the stored envelope implementation.'),('source_envelope_interval','One-based envelope interval index within a family and exponent.')]:df('S2_Controlling_Sets.csv',field,definition)
for field,definition in [('amplitude','Root amplitude in [0.01,1.2].'),('left_representative; right_representative','Representatives of the adjacent disjoint numerical controlling sets. Use S2_Controlling_Sets.csv for the complete sets.'),('maximum_demand','Maximum normalized range demand at the event.'),('left_material_demand; right_material_demand','Demands of the two representative materials evaluated at the event.')]:df('S2_Strict_Exchanges.csv',field,definition)
for field,definition in [('event_controlling_set','Numerical set at the reported event, with both crossing materials retained.'),('polynomial_demand_difference','Absolute difference of the competing demand polynomials after root substitution.'),('contact_channel','One-based contact channel, populated for first release.'),('endpoint_index','One-based stored history endpoint, populated for first release.')]:df('S2_O4P10_Events.csv',field,definition)
for field,definition in [('numerical_coefficient_coincidences','Comparisons treated as coincident at the coefficient tolerance, not a symbolic proof of identity.'),('near_stationary_candidates','Candidate roots retained near stationary points by the polynomial value tolerance.'),('polynomial_backsubstitution','Maximum normalized polynomial residual among candidate roots.'),('envelope_tie_roots','Rows [amplitude, material1, material2, absolute demand difference, coefficient scale, exponent].')]:df('S2_Envelope_Root_Diagnostics.json',field,definition)
df('S2_Family_Events.json','constant_comparison_ties','Count of identically constant affine stack comparisons recorded during the event algorithm; distinct from numerical governing-set tolerance.')
df('S2_Family_Events.json','options','Fixed amplitude tolerance 2e-11, local-coordinate root tolerance 2e-12, coefficient tolerance 2e-13, polynomial value tolerance 2e-11, displacement tolerance 1e-11 mm, controlling-set relative tolerance 5e-11, verification tolerance 1e-8, exponent set [3,5], demand scale 108.22536130248884 MPa.')
df('S2_Family_Events.json','case_info.path_class','Inherited nominal development label only; not a measured contact-regime classification. Scientific grouping uses family ID, role, phase and preload factor.')
csvout('S2_Data_Dictionary.csv',list(dictionary[0]),dictionary)
