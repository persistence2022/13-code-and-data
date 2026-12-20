from pathlib import Path
import json
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
out=root/'manuscript_data'
out.mkdir(exist_ok=True)
r=json.loads((root/'results'/'mesh_refinement_summary.json').read_text())
t=json.loads((root/'results'/'thickness_analysis.json').read_text())
p=json.loads((root/'results'/'thickness_plot_data.json').read_text())
order=['formal_h4_n65','formal_h2_n65','formal_h2_n129','formal_h4d3_n65','formal_h1_n65','nosep_h2_n65','nosep_h4d3_n65','nosep_h1_n65']
index={x['case']:x for x in r['cases']}
cases=[index[n] for n in order if n in index]
def label(x):
    h='4/3' if abs(x['h_mm']-4/3)<1e-8 else str(int(x['h_mm']))
    return ('U' if x['case'].startswith('formal') else 'N')+', '+h+' mm, '+str(x['stored_endpoints'])
rows9=[];rows10=[];rows11=[];rows12=[];rows13=[];rows14=[];rows15=[]
facts={'case_count':len(cases),'fixed_observation_histories':90*len(cases),'fixed_observation_rows':0,'fixed_observation_lock_equal':True,'new_cases':{},'new_pairs':[]}
for x in cases:
    n=x['case'];m=json.loads((root/'runs'/n/'model_manifest.json').read_text());c=x['mechanics']
    raw=pd.read_csv(root/'runs'/n/'fixed_material_stress.csv');facts['fixed_observation_rows']+=len(raw)
    facts['fixed_observation_lock_equal']=facts['fixed_observation_lock_equal'] and bool(np.array_equal(raw[raw.step=='Lock'].set_index('node').sort_index().S11.to_numpy(),raw[raw.path_index==0].set_index('node').sort_index().S11.to_numpy()))
    rows9.append({'case':label(x),'run':n,'h_mm':x['h_mm'],'nodes':m['nodes'],'solid_elements':m['solid_elements'],'beam_elements':m['beam_elements'],'path_endpoints':x['stored_endpoints']})
    rows10.append({'case':label(x),'max_eF':c['force_relative'],'max_eM':c['moment_relative'],'max_eT':c['bolt_contact_relative'],'eE':c['energy_residual_over_maxSE'],'penetration_mm':c['max_penetration_mm']})
    for z in x['layers']:
        rows11.append({'case':label(x),'z_mm':z['z_mm'],'maximum_D5':z['D5max'],'largest_range_MPa':z['max_range_MPa'],'critical_xyz_mm':z['critical_xyz_mm'],'envelope_to_fixed_ratio':z['envelope_to_fixedmax_ratio'],'prefix_controllers':z['prefix_distinct_argmax_excluding_initial'],'prefix_switches':z['prefix_argmax_switches_excluding_initial']})
    if 'h1_' in n:
        df=pd.read_csv(root/'results'/(n+'_control_state_metrics.csv'));d=df[df.path_index>=0]
        state={'bolt_min_N':d[['bolt1_N','bolt2_N']].min().min(),'bolt_max_N':d[['bolt1_N','bolt2_N']].max().max(),'interface_min_N':d.contact_Fz_N.min(),'interface_max_N':d.contact_Fz_N.max(),'max_positive_gap_mm':d.COPEN_max_mm.max(),'min_pressure_MPa':d.CPRESS_min_MPa.min(),'max_pressure_MPa':d.CPRESS_max_MPa.max(),'compressed_area_min_mm2':d.compressive_area_mm2.min(),'compressed_area_max_mm2':d.compressive_area_mm2.max(),'tensile_area_max_mm2':d.tensile_area_mm2.max(),'contact_discontinuity_work_over_maxSE':df.ALLCCDW.abs().max()/df.ALLSE.abs().max(),'artificial_strain_energy_max':df.ALLAE.abs().max(),'stabilization_energy_max':df.ALLSD.abs().max(),'friction_energy_max':df.ALLFD.abs().max()}
        q=d.loc[d.compressive_area_mm2.idxmin()];state.update(minimum_area_path_index=int(q.path_index),minimum_area_t=q.path_index/64,minimum_area_state_max_pressure_MPa=q.CPRESS_max_MPa)
        history=[]
        for layer in ['4','8']:
            a=np.load(root/'results'/(n+'_z'+layer+'_histories.npz'))
            sort=np.sort(a['prefix'][1:],axis=1)
            history.append({'z_mm':int(layer),'exact_top_ties_noninitial':int(np.sum(sort[:,-1]==sort[:,-2])),'smallest_positive_denominator':float(np.min(np.sum(a['delta']**2,axis=0))),'critical_history_range_MPa':float(np.ptp(a['S'][:,int(a['D'].argmax())]))})
        facts['new_cases'][n]={'mechanics':c,'states':state,'layers':x['layers'],'prefix_checks':history}
for c in r['comparisons']:
    rows12.append({'coarse':c['coarse'],'fine':c['fine'],'z_mm':c['z_mm'],'Dmax_difference_percent':100*c['D5max_relative_difference'],'largest_range_difference_percent':100*c['maximum_range_relative_difference'],'criterion_percent':100*c['threshold'],'criterion_met':c['passed'],'absolute_D_difference':c['D5max_absolute_difference'],'maximum_aligned_stress_difference_MPa':c['maximum_aligned_stress_difference_MPa'],'maximum_incremental_stress_difference_MPa':c['maximum_incremental_stress_difference_MPa'],'critical_xyz_coarse':c['coarse_critical_xyz_mm'],'critical_xyz_fine':c['fine_critical_xyz_mm']})
    if 'h1_' in c['fine']:
        facts['new_pairs'].append(c)
native_histories=0;native_rows=0;common_histories=0;denominator_min=float('inf');locked_equal=True;profile_rows=[]
for n in order:
    if n not in p:continue
    x=index[n];v=p[n];rec=next(x for x in t['cases'] if x['case']==n)
    D=np.asarray(v['common_D5']);rel=np.asarray(v['profile_relative_residual']);z=np.asarray(v['z']);S=np.asarray(v['S']);dz=np.diff(z);inc=S-S[0:1]
    profile_rows.extend({'case':n,'x_mm':xy[0],'y_mm':xy[1],'relative_profile_remainder':float(value)} for xy,value in zip(v['xy'],rel))
    denominator=np.sum(np.sum(dz*(inc[:,:,:-1]**2+inc[:,:,:-1]*inc[:,:,1:]+inc[:,:,1:]**2)/3,axis=2),axis=0)
    denominator_min=min(denominator_min,denominator.min())
    rows13.append({'case':label(x),**{f'z_{int(depth)}_mm':float(D[:,i].max()) for i,depth in enumerate(v['common_z'])}})
    quant=np.quantile(rel,[0,.25,.5,.75,1]);rows14.append({'case':label(x),'minimum_percent':100*quant[0],'Q25_percent':100*quant[1],'median_percent':100*quant[2],'Q75_percent':100*quant[3],'maximum_percent':100*quant[4],'exterior_controller_percent':100*rel[int(v['surface_critical_index_1based'])-1]})
    rows15.append({'case':label(x),'thickness_mean_range_MPa':rec['critical_site_membrane_history_range_MPa'],'exterior_bending_range_MPa':rec['critical_site_bending_surface_history_range_MPa'],'middle_plane_range_MPa':rec['critical_site_midplane_history_range_MPa'],'exterior_range_MPa':rec['critical_site_exterior_history_range_MPa']})
    native_histories+=45*len(z);common_histories+=225
    data=pd.read_csv(root/'thickness'/n/'native_thickness_stress.csv');native_rows+=len(data)
    locked_equal=locked_equal and bool(np.array_equal(data[data.step=='Lock'].set_index('node').sort_index().S11.to_numpy(),data[data.path_index==0].set_index('node').sort_index().S11.to_numpy()))
    if 'h1_' in n:
        facts['new_cases'][n]['thickness']=rec
        facts['new_cases'][n]['thickness_quantiles_percent']=(100*quant).tolist()
facts.update(native_layer_histories=native_histories,native_rows_including_preparation=native_rows,common_layer_histories=common_histories,thickness_site_profiles=len(p)*45,minimum_profile_squared_norm_MPa2_mm=float(denominator_min),native_locked_and_first_path_equal=locked_equal)
pd.DataFrame(profile_rows).to_csv(out/'thickness_profile_remainders.csv',index=False)
for i,rows in zip(range(9,16),[rows9,rows10,rows11,rows12,rows13,rows14,rows15]):
    pd.DataFrame(rows).to_csv(out/f'Table_S{i}.csv',index=False)
def default(v):return v.tolist() if isinstance(v,np.ndarray) else v.item()
tables={f'Table_S{i}':rows for i,rows in zip(range(9,16),[rows9,rows10,rows11,rows12,rows13,rows14,rows15])}
groups=[]
for c in r['comparisons']:
    key=(c['coarse'],c['fine'])
    if key not in groups:groups.append(key)
tables['Main_Table3']=[]
for coarse,fine in groups:
    pair={c['z_mm']:c for c in r['comparisons'] if c['coarse']==coarse and c['fine']==fine}
    tables['Main_Table3'].append({'coarse':coarse,'fine':fine,'exterior_maximum_demand_difference_percent':100*pair[8]['D5max_relative_difference'],'middle_maximum_demand_difference_percent':100*pair[4]['D5max_relative_difference'],'criterion_percent':100*pair[8]['threshold']})
(out/'continuum_tables.json').write_text(json.dumps(tables,indent=2,default=default),encoding='utf-8')
(out/'continuum_manuscript_facts.json').write_text(json.dumps(facts,indent=2,default=default),encoding='utf-8')
print(json.dumps({k:v for k,v in facts.items() if k not in ['new_cases','new_pairs']},indent=2))
