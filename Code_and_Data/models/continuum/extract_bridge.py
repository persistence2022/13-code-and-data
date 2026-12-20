import os,sys,json,csv,math
from odbAccess import openOdb
from abaqusConstants import ELEMENT_NODAL
name=sys.argv[1]
with open('model_manifest.json',encoding='utf-8')as f:m=json.load(f)
odb=openOdb(name+'.odb',readOnly=True)
inst=list(odb.rootAssembly.instances.values())[0]
probe_nodes={int(x['node']):x for x in m['probes']}
base=set(n.label for n in inst.nodeSets['BASE'].nodes)
upper=set(n.label for n in inst.nodeSets['UPPER_NODES'].nodes)
xyz={n.label:n.coordinates for n in inst.nodes}
for p in m['probes']:
    target=(p['xyz'][0],p['xyz'][1],8.)
    match=[n for n in upper if tuple(xyz[n])==target]
    assert len(match)==1
    n=match[0];probe_nodes[n]={'id':p['id']+45,'node':n,'xyz':list(target)}
records=[];stress=[];contacts=[];energy=[];boltrows=[]
def fdata(v):
    try:return tuple(float(x)for x in v.dataDouble)
    except:
        try:return tuple(float(x)for x in v.data)
        except:return (float(v.data),)
for si,(sname,step) in enumerate(odb.steps.items()):
    fr=step.frames[-1];fld=fr.fieldOutputs
    if si==0:
        with open('odb_inventory.json','w')as f:json.dump({'instance':inst.name,'field_keys':list(fld.keys()),'field_components':{k:list(v.componentLabels)for k,v in fld.items()},'history_regions':list(step.historyRegions.keys())},f,indent=2)
    u={v.nodeLabel:fdata(v)for v in fld['U'].values}
    rf={v.nodeLabel:fdata(v)for v in fld['RF'].values}
    pretnodes={b['pretension_node']for b in m['bolts']}
    physical_rf={n:v for n,v in rf.items()if n not in pretnodes}
    total=[sum(v[i]for v in physical_rf.values()if len(v)>i)for i in range(3)]
    base_rf=[sum(v[i]for n,v in rf.items()if n in base)for i in range(3)]
    path=int(sname.split('_')[1])if sname.startswith('Path_')else -1
    q=m['loads'][path]if path>=0 else [0,0,0]
    cpressure={};cgap={};cnorm={}
    for key in fld.keys():
        if key.startswith('CPRESS'):
            for v in fld[key].values:
                if v.nodeLabel in upper:cpressure[v.nodeLabel]=fdata(v)[0]
        if key.startswith('COPEN'):
            for v in fld[key].values:
                if v.nodeLabel in upper:cgap[v.nodeLabel]=fdata(v)[0]
        if key.startswith('CNORMF'):
            for v in fld[key].values:
                if v.nodeLabel in upper:cnorm[v.nodeLabel]=fdata(v)
    cf=[sum(v[i]for v in cnorm.values()if len(v)>i)for i in range(3)]
    prec={b['pretension_node']:rf.get(b['pretension_node'],(0,))[0]for b in m['bolts']}
    pdisp={b['pretension_node']:u.get(b['pretension_node'],(0,))[0]for b in m['bolts']}
    moment=[0.,0.,0.]
    for n,v in physical_rf.items():
        x=[xyz[n][i]+u[n][i]for i in range(3)]
        for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:moment[i]+=x[j]*v[k]-x[k]*v[j]
    if 'RM' in fld.keys():
        for v in fld['RM'].values:
            if v.nodeLabel not in pretnodes:
                for k,a in enumerate(fdata(v)):moment[k]+=a
    area=m['load_tributary_area'];basis=m['load_basis'];A=sum(area)
    Iy=sum(a*b[1]*b[1]for a,b in zip(area,basis));Ix=sum(a*b[2]*b[2]for a,b in zip(area,basis))
    am=[0.,0.,0.]
    for n,a,b in zip(m['load_node_labels'],area,basis):
        fn=a*(q[0]/A+q[1]*b[1]/Iy+q[2]*b[2]/Ix)
        am[0]+=(xyz[n][1]+u[n][1])*fn;am[1]-=(xyz[n][0]+u[n][0])*fn
    rec={'step':sname,'path_index':path,'Fz_N':q[0],'Mx_Nmm':q[1],'My_Nmm':q[2],'RFx_N':total[0],'RFy_N':total[1],'RFz_N':total[2],'reaction_moments_Nmm':moment,'base_RFz_N':base_rf[2],'upper_contact_Fz_N':cf[2],'min_COPEN_mm':min(cgap.values())if cgap else None,'max_COPEN_mm':max(cgap.values())if cgap else None,'max_CPRESS_MPa':max(cpressure.values())if cpressure else None,'active_contact_nodes':sum(v>1e-6 for v in cpressure.values()),'contact_nodes':len(cpressure),'max_U_mm':max(math.sqrt(sum(a*a for a in v[:3]))for n,v in u.items()if n not in pretnodes),'pretension_u1_mm':list(pdisp.values()),'pretension_RF1_N':list(prec.values())}
    records.append(rec)
    rec['actual_applied_moments_Nmm']=am
    for n in sorted(cpressure):contacts.append([sname,path,n,*xyz[n],cpressure[n],cgap.get(n,float('nan')),*cnorm.get(n,(float('nan'),)*3)])
    en={}
    for rname,region in step.historyRegions.items():
        for k,h in region.historyOutputs.items():
            if k.startswith('ALL')or k=='ETOTAL':en[k]=h.data[-1][1]
    energy.append({'step':sname,**en})
    st=fld['S'].getSubset(position=ELEMENT_NODAL)
    acc={n:[]for n in probe_nodes}
    for v in st.values:
        if v.nodeLabel in acc:acc[v.nodeLabel].append(fdata(v))
    for n,vals in acc.items():
        p=probe_nodes[n]
        if not vals:raise RuntimeError('Missing stress node '+str(n))
        avg=[sum(v[k]for v in vals)/len(vals)for k in range(6)]
        stress.append([sname,path,p['id'],n,*p['xyz'],*avg,*u[n][:3],len(vals)])
    sf=fld['SF']
    for bi,b in enumerate(m['bolts'],1):
        for v in sf.values:
            if v.elementLabel in b['elements']:boltrows.append([sname,path,bi,v.elementLabel,getattr(v,'integrationPoint',0),*fdata(v)])
def write_csv(name,headers,rows):
    with open(name,'w',newline='')as f:w=csv.writer(f);w.writerow(headers);w.writerows(rows)
with open('response_summary.json','w')as f:json.dump(records,f,indent=2)
with open('energy.json','w')as f:json.dump(energy,f,indent=2)
write_csv('fixed_material_stress.csv',['step','path_index','material_id','node','x','y','z','S11','S22','S33','S12','S13','S23','U1','U2','U3','adjacent_element_values'],stress)
write_csv('contact_field.csv',['step','path_index','node','x','y','z','CPRESS','COPEN','CNORMF1','CNORMF2','CNORMF3'],contacts)
write_csv('bolt_section_force.csv',['step','path_index','bolt','element','integration_point']+list(sf.componentLabels),boltrows)
odb.close()
print(json.dumps({'steps':len(records),'stress_rows':len(stress),'contact_rows':len(contacts),'bolt_rows':len(boltrows),'first':records[0],'last':records[-1]},indent=2))
