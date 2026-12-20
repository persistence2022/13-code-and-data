from pathlib import Path
import argparse, ast, json, hashlib
import numpy as np
import pandas as pd

def plain(value):
    return value.tolist() if isinstance(value, np.ndarray) else value.item()

def write(path, value):
    path.write_text(json.dumps(value, indent=2, default=plain), encoding='utf-8')

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--baseline', required=True)
    parser.add_argument('--root', default=str(Path(__file__).resolve().parent))
    args=parser.parse_args()
    root=Path(args.root)
    baseline=Path(args.baseline)
    output=root/'results'
    output.mkdir(exist_ok=True)
    tree=ast.parse((root/'analyze_control.py').read_text(encoding='utf-8'))
    namespace={'np':np,'pd':pd,'json':json,'hashlib':hashlib,'re':__import__('re'),'OUT':output}
    module=ast.Module(body=[n for n in tree.body if isinstance(n, ast.FunctionDef)],type_ignores=[])
    exec(compile(module, 'verified_continuum_analysis', 'exec'),namespace)
    cases={}
    summary=[]
    for name in ['formal_h4_n65','formal_h2_n65','formal_h4d3_n65','formal_h2_n129','nosep_h2_n65','nosep_h4d3_n65','formal_h1_n65','nosep_h1_n65','formal_h0d8_n65','nosep_h0d8_n65']:
        folder=root/'runs'/name
        if not (folder/'fixed_material_stress.csv').exists():
            folder=baseline/'runs'/name
        if not (folder/'fixed_material_stress.csv').exists():
            continue
        record, arrays, states=namespace['read_case'](folder,name)
        manifest=json.loads((folder/'model_manifest.json').read_text())
        record.update(h_mm=manifest['h_mm'],solid_elements=manifest['solid_elements'],nodes=manifest['nodes'],stored_endpoints=len(manifest['t']))
        if name.startswith('formal'):
            record['mechanics']['minimum_signed_CPRESS_MPa_check']=record['mechanics']['minimum_signed_CPRESS_MPa']>=-1e-6
            record['mechanics_pass']=record['mechanics_pass'] and record['mechanics']['minimum_signed_CPRESS_MPa_check']
        cases[name]=arrays
        summary.append(record)
        for z, arr in arrays.items():
            np.savez_compressed(output/(name+'_z'+str(z)+'_histories.npz'),**arr)
    comparisons=[]
    pairs=[('formal_h4_n65','formal_h2_n65'),('formal_h2_n65','formal_h4d3_n65'),('formal_h4d3_n65','formal_h1_n65'),('formal_h1_n65','formal_h0d8_n65'),('nosep_h2_n65','nosep_h4d3_n65'),('nosep_h4d3_n65','nosep_h1_n65'),('nosep_h1_n65','nosep_h0d8_n65'),('formal_h2_n65','formal_h2_n129')]
    for coarse,fine in pairs:
        if coarse not in cases or fine not in cases:
            continue
        temporal=fine.endswith('n129')
        for z in [4,8]:
            a,b=cases[coarse][z],cases[fine][z]
            assert np.array_equal(a['coords'],b['coords'])
            stress=b['S'][::2] if temporal else b['S']
            delta=b['delta'][::2] if temporal else b['delta']
            ra=np.ptp(a['S'],axis=0)
            rb=np.ptp(b['S'],axis=0)
            da=a['D']; db=b['D']
            ia=int(da.argmax()); ib=int(db.argmax())
            rel=abs(da.max()-db.max())/db.max()
            threshold=.05 if temporal else .10
            comparisons.append({'coarse':coarse,'fine':fine,'z_mm':z,'kind':'time' if temporal else 'mesh','coarse_D5max':da.max(),'fine_D5max':db.max(),'D5max_absolute_difference':abs(da.max()-db.max()),'D5max_relative_difference':rel,'threshold':threshold,'passed':bool(rel<=threshold),'coarse_critical_xyz_mm':a['coords'][ia],'fine_critical_xyz_mm':b['coords'][ib],'same_critical_location':bool(ia==ib),'coarse_max_range_MPa':ra.max(),'fine_max_range_MPa':rb.max(),'maximum_site_range_absolute_difference_MPa':abs(ra-rb).max(),'maximum_site_range_difference_scaled':abs(ra-rb).max()/rb.max(),'maximum_aligned_stress_difference_MPa':abs(a['S']-stress).max(),'maximum_incremental_stress_difference_MPa':abs(a['delta']-delta).max(),'relative_incremental_history_L2_difference':np.linalg.norm(a['delta']-delta)/np.linalg.norm(delta),'materialwise_D5_difference_scaled':abs(da-db).max()/db.max(),'fine_controller_coarse_D5':da[ib],'fine_controller_coarse_range_MPa':ra[ib],'fine_controller_fine_range_MPa':rb[ib]})
    for c in comparisons:
        c['maximum_range_relative_difference']=abs(c['coarse_max_range_MPa']-c['fine_max_range_MPa'])/c['fine_max_range_MPa']
        dc=c['fine_controller_coarse_D5'];df=c['fine_D5max']
        rc=c['fine_controller_coarse_range_MPa'];rf=c['fine_controller_fine_range_MPa']
        if min(dc,df,rc,rf)>0:
            kc=dc/(rc/100)**5;kf=df/(rf/100)**5
            c.update(fixed_fine_controller_spectrum_factor_coarse=kc,fixed_fine_controller_spectrum_factor_fine=kf,log_demand_ratio=float(np.log(df/dc)),range_log_contribution=float(5*np.log(rf/rc)),spectrum_log_contribution=float(np.log(kf/kc)),log_decomposition_absolute_error=float(abs(np.log(df/dc)-5*np.log(rf/rc)-np.log(kf/kc))))
    record={'cases':summary,'comparisons':comparisons,'observation_basis':'45 fixed x-y coordinates on each of z = 4 and 8 mm. Nodal stress is recovered by equal-volume element-nodal averaging. Each fixed coordinate is a correlated spatial observation within its finite-element case.'}
    write(output/'mesh_refinement_summary.json',record)
    pd.DataFrame(comparisons).to_csv(output/'mesh_refinement_comparisons.csv',index=False)
    plot={name:{'midplane':value[4],'exterior':value[8]} for name,value in cases.items()}
    write(output/'mesh_refinement_plot_data.json',plot)
    print(json.dumps({'cases':[{'case':x['case'],'mechanics_pass':x['mechanics_pass'],'h_mm':x['h_mm']} for x in summary],'new_comparisons':[x for x in comparisons if 'h1_' in x['fine'] or 'h0d8' in x['fine']]},indent=2,default=plain))

if __name__=='__main__':
    main()

