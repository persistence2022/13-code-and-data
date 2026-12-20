from pathlib import Path
import json,sys
W=Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd() / "material_comparisons"
W.mkdir(exist_ok=True, parents=True)
import numpy as np
import csv
d=(Path(__file__).resolve().parents[1]/'Code_and_Data')
p=d/'reference_data/engineering/contact/results'
def load(name):return json.loads((p/(name+'.json')).read_text('utf-8-sig'))
def matrix(obj):
 a=np.zeros(tuple(obj['shape']))
 np.add.at(a,(np.array(obj['row'])-1,np.array(obj['column'])-1),obj['value'])
 return a
o=load('finite_element_operators')
K,G,C=map(lambda x:matrix(o[x]),('K','G','C'))
B=np.array(o['B']);pre=np.array(o['fpre']); kc=np.array(o['kc'])
tol=json.loads((d/'models/engineering/models/contact/engineering_protocol.json').read_text('utf-8-sig'))['solver_residual_tolerance_N']
stats=[]
for name in ('phase_coupled','harmonic_mixture','biased_cycle'):
 for n in (65,129):
  path=name+'_'+str(n)
  h=load('history_'+path)
  a=load('policy_'+path+'_2_goal')
  idx=np.array(sorted(set(range(1,n))-set(a['selected_indices'])),dtype=int)-1
  u=np.array(a['U']); q=np.array(h['Q']); r=u@K.T+(np.minimum(u@G.T,0)*kc)@G-q@B.T-pre
  err=np.max(np.abs((u-np.array(h['U']))@C.T),axis=1)
  assert np.max(np.abs(np.array(a['S'])-np.array(h['S'])-(u-np.array(h['U']))@C.T))<1e-9
  for z in idx:
   stats.append((name,n,z+1,np.linalg.norm(r[z],ord=np.inf),np.linalg.norm(r[z]),np.linalg.norm(r[z],ord=np.inf)<tol,err[z],q[z].tolist()))
print('Retained',len(stats),'equilibrated',sum(x[5] for x in stats),'others',[x for x in stats if not x[5]])
with (W/'unqueried_FE.csv').open('w',encoding='utf-8-sig',newline='') as f:
 writer=csv.writer(f);writer.writerow(['Family','Endpoints','Unqueried index','Infinity residual N','Euclidean residual N','Pass equilibrium','Max stress error MPa','Load N']);writer.writerows(stats)

assert len(stats)==26 and sum(x[5] for x in stats)==24
other=[x for x in stats if not x[5]]
assert np.allclose(other[0][7],other[1][7],rtol=0,atol=1e-9)
assert len({tuple(np.round(x[7],8)) for x in stats})==17
vec=[]
for name in ('phase_coupled','harmonic_mixture','biased_cycle'):
    a=np.asarray(load('history_'+name+'_65')['Q'])
    b=np.asarray(load('history_'+name+'_129')['Q'])
    assert np.allclose(a,b[::2],rtol=0,atol=1e-9)
    vec.extend(map(tuple,np.round(b[:-1],8)))
assert len(set(vec))==384
with (d.parent/'Data/Continuum_Thickness_Summary.csv').open(encoding='utf-8-sig') as f:
    cases=list(csv.DictReader(f))
with (W/'Bending_to_Mean.csv').open('w',encoding='utf8',newline='') as f:
    w=csv.writer(f)
    w.writerow(['case','bending_to_mean_range_ratio'])
    for x in cases:
        w.writerow([x['case'],float(x['exterior_controller_bending_range_MPa'])/float(x['exterior_controller_mean_range_MPa'])])
with (p/'mesh_controller_retention.csv').open(encoding='utf-8-sig') as f:
    x=next(x for x in csv.DictReader(f) if x['path']=='phase_coupled' and int(x['nx'])==32)
    v=lambda prefix:np.array([float(x[prefix+'governing_'+k+'_mm']) for k in ('x','y')])
    print('Distance between coarse and fine selections (mm)',np.linalg.norm(v('')-v('finest_')))
