import argparse,csv,json,math,hashlib
from pathlib import Path
from odbAccess import openOdb
from abaqusConstants import ELEMENT_NODAL
p=argparse.ArgumentParser();p.add_argument('--odb',required=True);p.add_argument('--manifest',required=True);p.add_argument('--out',required=True);a=p.parse_args()
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
m=json.loads(Path(a.manifest).read_text());odb=openOdb(a.odb,readOnly=True);inst=list(odb.rootAssembly.instances.values())[0]
xy={tuple(q['xyz'][:2]):int(q['id'])for q in m['probes']};h=m['h_mm']
upper={n.label for n in inst.nodeSets['UPPER_NODES'].nodes}
target={}
for n in inst.nodes:
    x,y,z=map(float,n.coordinates)
    key=(round(x,6),round(y,6))
    if n.label in upper and key in xy:
        zi=round(z/h);assert abs(z-zi*h)<2e-6
        target[n.label]=(xy[key],key[0],key[1],zi*h,zi)
assert len(target)==45*(round(8/h)+1)
def data(v):
    try:return tuple(float(x)for x in v.dataDouble)
    except:return tuple(float(x)for x in v.data)
rows=[]
for sn,step in odb.steps.items():
    fr=step.frames[-1];path=int(sn.split('_')[1])if sn.startswith('Path_')else -1
    acc={n:[]for n in target}
    for v in fr.fieldOutputs['S'].getSubset(position=ELEMENT_NODAL).values:
        if v.nodeLabel in acc:acc[v.nodeLabel].append(data(v))
    disp={v.nodeLabel:data(v)for v in fr.fieldOutputs['U'].values if v.nodeLabel in target}
    for n,vs in acc.items():
        if not vs:raise RuntimeError('Missing native profile node '+str(n))
        loc=target[n];avg=[sum(v[k]for v in vs)/len(vs)for k in range(6)]
        rows.append([sn,path,loc[0],n,*loc[1:],*avg,*disp[n],len(vs)])
with (out/'native_thickness_stress.csv').open('w',newline='')as f:
    w=csv.writer(f);w.writerow(['step','path_index','xy_id','node','x','y','z','z_index','S11','S22','S33','S12','S13','S23','U1','U2','U3','adjacent_element_values']);w.writerows(rows)
odb.close()
receipt={'odb_read_only':True,'odb_path':a.odb,'manifest_sha256':hashlib.sha256(Path(a.manifest).read_bytes()).hexdigest(),'h_mm':h,'xy_sites':45,'native_layers':round(8/h)+1,'rows':len(rows),'rule':'Element-nodal extrapolation then arithmetic average of equal-volume adjacent solid element values. Native z coordinates restored from uniform-grid index; no through-thickness interpolation is used in this source CSV.'}
(out/'thickness_extraction_receipt.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt,indent=2))
