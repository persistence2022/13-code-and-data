from pathlib import Path
import os,shutil,sys,hashlib,importlib.util,contextlib,io,json

FORMAL=['formal_h4_n65','formal_h2_n65','formal_h2_n129','formal_h4d3_n65','formal_h1_n65']
CONTROLS=[('formal_h2_n65','nosep_h2_n65'),('formal_h4d3_n65','nosep_h4d3_n65'),('formal_h1_n65','nosep_h1_n65')]

def work_model(args,folder,include_responses):
    model=folder/'model';model.mkdir(parents=True,exist_ok=True)
    shutil.copytree(args.root/'models/continuum',model,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__'))
    if include_responses:
        shutil.copytree(args.root/'reference_data/continuum/runs',model/'runs',dirs_exist_ok=True)
        shutil.copytree(args.root/'reference_data/continuum/thickness',model/'thickness',dirs_exist_ok=True)
    return model

def continuum_analysis(args,folder,run):
    model=work_model(args,folder,True);env=os.environ.copy();env['FE_BASELINE_ROOT']=str(model)
    for name in ['analyze_bridge.py','analyze_control.py','analyze_thickness.py','prepare_geometry.py']:run([sys.executable,model/name],model,folder/(name+'.log'),env)
    run([sys.executable,model/'analyze_refinement.py','--baseline',model],model,folder/'refinement.log',env)
    run([sys.executable,model/'prepare_continuum_tables.py'],model,folder/'tables.log',env)
    return model

def reconstruct_inputs(args,folder,save):
    model=work_model(args,folder,False);spec=importlib.util.spec_from_file_location('bridge_builder',model/'build_bridge.py');builder=importlib.util.module_from_spec(spec);spec.loader.exec_module(builder);builder.ROOT=model;rows=[]
    for name in FORMAL:
        source=args.root/'reference_data/continuum/runs'/name;m=json.loads((source/'model_manifest.json').read_text())
        with contextlib.redirect_stdout(io.StringIO()):builder.model(m['h_mm'],name,'formal',len(m['t']))
    for original,name in CONTROLS:
        source=model/'runs'/original;dest=model/'runs'/name;dest.mkdir();(dest/'scratch').mkdir();text=(source/'bridge.inp').read_text();old='*Surface Behavior, pressure-overclosure=HARD';assert text.count(old)==1
        (dest/'bridge.inp').write_text(text.replace(old,'*Surface Behavior, NO SEPARATION'),encoding='ascii');m=json.loads((args.root/'reference_data/continuum/runs'/name/'model_manifest.json').read_text());save(dest/'model_manifest.json',m);shutil.copy2(source/'path.csv',dest/'path.csv')
    for name in FORMAL+[p[1]for p in CONTROLS]:
        a=model/'runs'/name/'bridge.inp';b=args.root/'reference_data/continuum/runs'/name/'bridge.inp';equal=a.read_bytes()==b.read_bytes();assert equal,'Finite-element input differs: '+name
        rows.append({'case':name,'sha256':hashlib.sha256(a.read_bytes()).hexdigest(),'byte_equal':equal})
    return model,{'finite_element_jobs_recomputed':0,'inputs_reconstructed':len(rows),'all_inputs_byte_equal':True,'inputs':rows}

def compute_models(args,folder,run,save):
    model,result=reconstruct_inputs(args,folder,save);env=os.environ.copy();env['FE_BASELINE_ROOT']=str(model);env['ABAQUS_COMMAND']=os.environ.get('RESEARCH_ABAQUS')or json.loads((args.root/'research_config.json').read_text())['executables']['abaqus']
    for name in FORMAL+[p[1]for p in CONTROLS]:run(['powershell','-NoProfile','-File',model/'run_job.ps1','-Name',name],model,folder/(name+'_solve.log'),env)
    for name in [x for x in FORMAL if x.endswith('_n65')]+[x[1] for x in CONTROLS]:
        command=['powershell','-NoProfile','-File',model/'run_thickness.ps1','-Case',name]
        if name.startswith('nosep'):command+=['-Control']
        run(command,model,folder/(name+'_thickness.log'),env)
    for name in ['analyze_bridge.py','analyze_control.py','analyze_thickness.py','prepare_geometry.py']:run([sys.executable,model/name],model,folder/(name+'.log'),env)
    run([sys.executable,model/'analyze_refinement.py','--baseline',model],model,folder/'refinement.log',env)
    run([sys.executable,model/'prepare_continuum_tables.py'],model,folder/'tables.log',env)
    result['finite_element_jobs_recomputed']=len(FORMAL)+len(CONTROLS);return model,result

def compare_continuum(root,folder,compare):
    reference=root/'reference_data/continuum/results';count=0;maximum=0.
    for name in ['control_plot_data.json','thickness_plot_data.json','geometry_plot_data.json','thickness_analysis.json','mesh_refinement_plot_data.json','mesh_refinement_summary.json']:
        a=json.loads((reference/name).read_text());b=json.loads((folder/'results'/name).read_text())
        if name=='mesh_refinement_summary.json':
            for record in (a,b):
                for case in record['cases']:
                    for field in ('dat_errors','dat_warnings','msg_errors','msg_warnings'):
                        case.get('errors',{}).pop(field,None)
        n,d=compare(a,b);count+=n;maximum=max(maximum,d)
    return {'compared_numeric_values':count,'maximum_scaled_difference':maximum,'comparison_scope':'All numerical analysis arrays and mechanical checks. Solver DAT and MSG diagnostic counts are historical solve metadata and are not regenerated by field postprocessing.'}
