from pathlib import Path
import json,hashlib,re
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parent;OUT=R/'results';OUT.mkdir(exist_ok=True)
def cycles(x):
    x=np.asarray(x,float);x=x[np.r_[True,np.diff(x)!=0]]
    if len(x)<2:return []
    d=np.sign(np.diff(x));t=x[np.r_[0,np.where(d[:-1]!=d[1:])[0]+1,len(x)-1]];stack=[];res=[]
    for v in t:
        stack.append(float(v))
        while len(stack)>2:
            old=abs(stack[-2]-stack[-3]);new=abs(stack[-1]-stack[-2])
            if old>new:break
            if len(stack)==3:res.append((.5,old));stack.pop(0)
            else:res.append((1.,old));del stack[-3:-1]
    res.extend((.5,abs(b-a))for a,b in zip(stack[:-1],stack[1:]));return res
def demands(S,m=5):return np.array([sum(w*(r/100)**m for w,r in cycles(s))for s in S.T])
def load(name,z=4):
    p=R/'runs'/name;m=json.loads((p/'model_manifest.json').read_text());resp=json.loads((p/'response_summary.json').read_text());e=json.loads((p/'energy.json').read_text());
    sdf=pd.read_csv(p/'fixed_material_stress.csv');path=sdf[(sdf.path_index>=0)&(sdf.z==z)]
    ids=sorted(path.material_id.unique());coords=path[path.path_index==0].sort_values('material_id')[['x','y','z']].to_numpy()
    S=path.pivot(index='path_index',columns='material_id',values='S11').to_numpy();D=demands(S);D3=demands(S,3);env=S.max(axis=1);De=demands(env[:,None])[0]
    prefix=np.array([demands(S[:i+1])for i in range(len(S))]);critical=np.array(ids)[prefix.argmax(axis=1)]
    cf=pd.read_csv(p/'contact_field.csv');b=pd.read_csv(p/'bolt_section_force.csv');bt=b.groupby(['step','bolt'],sort=False).SF1.mean().unstack()
    rows=[]
    for i,x in enumerate(resp):
        row={k:v for k,v in x.items()if not isinstance(v,list)}
        row.update({'bolt1_tension_N':float(bt.loc[x['step'],1]),'bolt2_tension_N':float(bt.loc[x['step'],2])})
        row['bolt_contact_balance_N']=x['upper_contact_Fz_N']+x['Fz_N']-sum(bt.loc[x['step']])
        row['global_force_residual_N']=float(np.linalg.norm([x['RFx_N'],x['RFy_N'],x['RFz_N']+x['Fz_N']]))
        row['Mx_nominal_residual_Nmm']=x['reaction_moments_Nmm'][0]+x['Mx_Nmm'];row['My_nominal_residual_Nmm']=x['reaction_moments_Nmm'][1]+x['My_Nmm']
        am=x.get('actual_applied_moments_Nmm',[x['Mx_Nmm'],x['My_Nmm'],0])
        row['Mx_residual_Nmm']=x['reaction_moments_Nmm'][0]+am[0];row['My_residual_Nmm']=x['reaction_moments_Nmm'][1]+am[1]
        arr=cf[cf.step==x['step']]
        
        
        h=m['h_mm'];key=lambda x,y:(int(round(x/h)),int(round(y/h)))
        area={key(-v[2],v[1]):a for v,a in zip(m['load_basis'],m['load_tributary_area'])}
        row['contact_area_proxy_mm2']=sum(area[key(a.x,a.y)]for a in arr.itertuples()if a.CPRESS>1e-6)
        row.update(e[i]);rows.append(row)
    frame=pd.DataFrame(rows);frame.to_csv(OUT/(name+'_state_metrics.csv'),index=False)
    stem=name+('_midplane'if z==4 else'_surface')
    mat=pd.DataFrame({'material_id':ids,'x_mm':coords[:,0],'y_mm':coords[:,1],'z_mm':coords[:,2],'D5':D,'D3':D3});mat.to_csv(OUT/(stem+'_material_demand.csv'),index=False)
    pd.DataFrame({'t':m['t'],'prefix_critical_material':critical,'prefix_Dmax':prefix.max(axis=1),'instantaneous_max_material':np.array(ids)[S.argmax(axis=1)],'spatial_envelope_S11_MPa':env}).to_csv(OUT/(stem+'_identity_history.csv'),index=False)
    np.savez(OUT/(stem+'_response.npz'),S=S,D5=D,D3=D3,prefix=prefix,coords=coords,t=m['t'],material_ids=ids)
    pret=next(x for x in resp if x['step']=='Pretension');lock=next(x for x in resp if x['step']=='Lock');pp=frame[frame.path_index>=0];force_scale=max(8000,max(abs(np.array(m['loads'])[:,0])));moment_scale=max(abs(np.array(m['loads'])[:,1:]).ravel());energy_scale=frame.ALLSE.abs().max()
    rc={'name':name,'geometry':'same idealized two-bolt specimen','h_mm':m['h_mm'],'endpoints':len(S),'solid_elements':m['solid_elements'],'fixed_material_points':len(ids),'Dmax_m5':float(D.max()),'critical_material_id':int(D.argmax()+1),'critical_xyz_mm':coords[D.argmax()].tolist(),'nearcritical_1percent_ids':(np.where(D>=.99*D.max())[0]+1).tolist(),'envelope_D5':float(De),'envelope_to_fixedmax_ratio':float(De/D.max()),'instantaneous_controlling_identities':int(len(set(S.argmax(axis=1)))),'instantaneous_identity_switches':int(np.sum(np.diff(S.argmax(axis=1))!=0)),'prefix_critical_identities_excluding_zero_start':int(len(set(critical[1:]))),'preload_max_relative_error':float(max(abs(bt.loc['Pretension']-4000))/4000),'locked_U1_max_change_mm':float(max(np.max(np.abs(np.array(x['pretension_u1_mm'])-lock['pretension_u1_mm']))for x in resp if x['path_index']>=0)),'max_force_imbalance_scaled':float(frame.global_force_residual_N.max()/force_scale),'max_moment_imbalance_scaled':float(frame[['Mx_residual_Nmm','My_residual_Nmm']].abs().max().max()/moment_scale),'max_bolt_contact_imbalance_scaled':float(frame.bolt_contact_balance_N.abs().max()/force_scale),'max_penetration_mm':float(max(0,-frame.min_COPEN_mm.min())),'min_CPRESS_MPa':float(cf.CPRESS.min()),'maximum_ALLAE':float(frame.ALLAE.abs().max()),'maximum_ALLSD':float(frame.ALLSD.abs().max()),'max_ETOTAL_over_max_ALLSE':float(frame.ETOTAL.abs().max()/energy_scale),'max_abs_ALLCCDW_over_max_ALLSE':float(frame.ALLCCDW.abs().max()/energy_scale),'contact_area_proxy_range_mm2':[float(pp.contact_area_proxy_mm2.min()),float(pp.contact_area_proxy_mm2.max())],'bolt_tension_range_N':[float(pp[['bolt1_tension_N','bolt2_tension_N']].min().min()),float(pp[['bolt1_tension_N','bolt2_tension_N']].max().max())],'max_gap_mm':float(pp.max_COPEN_mm.max()),'max_U_mm':float(pp.max_U_mm.max()),'response_states':len(resp)}
    checks={'preload':rc['preload_max_relative_error']<=.001,'lock':rc['locked_U1_max_change_mm']<=1e-8,'global_force':rc['max_force_imbalance_scaled']<=1e-4,'global_moment':rc['max_moment_imbalance_scaled']<=.001,'bolt_contact':rc['max_bolt_contact_imbalance_scaled']<=.01,'penetration':rc['max_penetration_mm']<=.001,'no_tensile_contact':rc['min_CPRESS_MPa']>=-1e-6,'energy':rc['max_ETOTAL_over_max_ALLSE']<=.01,'no_artificial_stabilization':rc['maximum_ALLAE']==rc['maximum_ALLSD']==0}
    rc['critical_material_id']=int(ids[D.argmax()]);rc['nearcritical_1percent_ids']=[int(ids[i])for i in np.where(D>=.99*D.max())[0]]
    rc['largest_fixed_history_range_MPa']=float(np.ptp(S,axis=0).max());rc['maximum_closed_path_stress_difference_MPa']=float(abs(S[-1]-S[0]).max())
    rc['observation_z_mm']=z;rc['observation_role']='prescribed mid-plane membrane response'if z==4 else'result-informed additional exterior bending response at same xy points'
    rc['acceptance_checks']=checks;rc['status']='PASS'if all(checks.values())else'CHECK_FAILED'
    return rc,S,D,coords,np.array(ids)

summ=[];raw={}
for name in ['formal_h4_n65','formal_h2_n65','formal_h2_n129','formal_h4d3_n65','formal_h1_n65']:
    if not(R/'runs'/name/'fixed_material_stress.csv').exists():continue
    for z in [4,8]:
        out,S,D,coords,ids=load(name,z);summ.append(out);raw[name+str(z)]=(S,D,coords,ids)
comparison=[]
for a,b,kind,threshold in [('formal_h4_n65','formal_h2_n65','mesh',.10),('formal_h2_n65','formal_h2_n129','time',.05),('formal_h2_n65','formal_h4d3_n65','mesh',.10),('formal_h4d3_n65','formal_h1_n65','mesh',.10)]:
    for z in [4,8]:
        if a+str(z)not in raw or b+str(z)not in raw:continue
        Sa,Da,ca,ia=raw[a+str(z)];Sb,Db,cb,ib=raw[b+str(z)];assert np.array_equal(ca,cb)
        common=Sb if kind=='mesh'else Sb[::2];rel=abs(Da.max()-Db.max())/Db.max()
        comparison.append({'kind':kind,'observation_z_mm':z,'a':a,'b':b,'Dmax_relative_difference':float(rel),'threshold':threshold,'passed':bool(rel<=threshold),'critical_a':int(ia[Da.argmax()]),'critical_b':int(ib[Db.argmax()]),'critical_xyz_a':ca[Da.argmax()].tolist(),'critical_xyz_b':cb[Db.argmax()].tolist(),'maximum_pointwise_D_scaled_difference':float(np.max(abs(Da-Db))/Db.max()),'common_time_max_stress_difference_MPa':float(abs(Sa-common).max()),'history_range_MPa':float(np.ptp(Sb,axis=0).max())})
summary={'runs':summ,'discretization_comparisons':comparison,'scope':'Preloaded two-bolt continuum connection under one prescribed nonproportional loading path. Fixed material observations use solid-plate S11. Beam axial forces are reported separately.'}
(OUT/'continuum_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
print(json.dumps(summary,indent=2))