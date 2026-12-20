from pathlib import Path
import json, hashlib
import numpy as np

root=Path(__file__).resolve().parent
results=[]
for name in ['formal_h1_n65','nosep_h1_n65']:
    folder=root/'runs'/name
    manifest=json.loads((folder/'model_manifest.json').read_text())
    lines=(folder/'bridge.inp').read_text().splitlines()
    nodes={};forces={};mode=None;step=None
    for line in lines:
        if line.startswith('*'):
            mode=None
            if line.upper()=='*NODE':mode='node'
            if line.upper().startswith('*STEP,'):
                step=line.split('name=')[1].split(',')[0]
            if line.upper().startswith('*CLOAD'):
                mode='force';forces[step]={}
            continue
        if mode=='node':
            v=line.split(',');nodes[int(v[0])]=np.array([float(t) for t in v[1:]])
        if mode=='force':
            v=line.split(',');forces[step][int(v[0])]=(int(v[1]),float(v[2]))
    residual=[]
    for i,q in enumerate(manifest['loads']):
        f=forces[f'Path_{i:03}'];result=np.zeros(3)
        for node,(dof,value) in f.items():
            assert dof==3
            xyz=nodes[node];result+=np.array([value,xyz[1]*value,-xyz[0]*value])
        residual.append(result-q)
    residual=np.array(residual)
    assert np.max(abs(residual[:,0]))<1e-8
    assert np.max(abs(residual[:,1:]))<1e-6
    assert len(manifest['probes'])==45
    assert all(p['xyz'][2]==4 for p in manifest['probes'])
    results.append({'case':name,'nodes':len(nodes),'solid_elements':manifest['solid_elements'],'maximum_Fz_residual_N':float(np.max(abs(residual[:,0]))),'maximum_moment_residual_Nmm':float(np.max(abs(residual[:,1:]))),'common_sites':45,'input_sha256':hashlib.sha256((folder/'bridge.inp').read_bytes()).hexdigest()})
unilateral=(root/'runs'/'formal_h1_n65'/'bridge.inp').read_text()
control=(root/'runs'/'nosep_h1_n65'/'bridge.inp').read_text()
assert unilateral.replace('*Surface Behavior, pressure-overclosure=HARD','*Surface Behavior, NO SEPARATION')==control
record={'passed':True,'paired_difference':'One normal-contact keyword only','cases':results}
(root/'refined_input_verification.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
print(json.dumps(record,indent=2))
