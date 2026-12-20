from pathlib import Path
import json,hashlib,os
from collections import Counter
import numpy as np
R=Path(__file__).resolve().parent;old=Path(os.environ.get('FE_BASELINE_ROOT',str(R)))/'runs'/'formal_h1_n65'
m=json.loads((old/'model_manifest.json').read_text());nodes={};elems={};mode=None
for line in (old/'bridge.inp').read_text().splitlines():
    if line.startswith('*'):
        mode='node'if line.upper()=='*NODE'else ('element'if line.upper().startswith('*ELEMENT,')else None);continue
    if mode=='node':
        a=line.split(',');nodes[int(a[0])]=[float(v)for v in a[1:]]
    elif mode=='element':
        a=[int(v)for v in line.split(',')];elems[a[0]]=a[1:]
faces={};counts=Counter();local=[[0,1,2,3],[4,5,6,7],[0,1,5,4],[1,2,6,5],[2,3,7,6],[3,0,4,7]]
for eid,con in elems.items():
    if len(con)!=8:continue
    for inds in local:
        f=tuple(con[i]for i in inds);k=tuple(sorted(f));faces[k]=f;counts[k]+=1
edges=set()
for k,c in counts.items():
    if c!=1:continue
    f=faces[k];xyz=np.array([nodes[n]for n in f]);center=xyz.mean(axis=0)
    visible=(np.ptp(xyz[:,2])<1e-8 and center[2]in[0.,8.])or(np.ptp(xyz[:,1])<1e-8 and center[1]==-16.)or(np.ptp(xyz[:,0])<1e-8 and center[0]==-32.)
    if visible:
        for a,b in zip(f,f[1:]+f[:1]):edges.add(tuple(sorted([a,b])))
lines=[[nodes[a],nodes[b]]for a,b in sorted(edges)]
obj={'source_input_sha256':hashlib.sha256((old/'bridge.inp').read_bytes()).hexdigest(),'visible_exterior_mesh_edges':lines,'selection':'Top faces of each plate and exterior y=-16 / x=-32 walls; every plotted segment is an actual element edge.','bolts':[[nodes[n]for n in b['nodes']]for b in m['bolts']],'xy':[p['xyz'][:2]for p in m['probes']],'native_z':np.linspace(0,8,round(8/m['h_mm'])+1).tolist(),'common_z':[0,2,4,6,8],'h_mm':m['h_mm']}
(R/'results'/'geometry_plot_data.json').write_text(json.dumps(obj))
print('actual exterior edges:',len(lines))
