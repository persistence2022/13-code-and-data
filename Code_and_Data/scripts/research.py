from pathlib import Path
import argparse,hashlib,json,os,shutil,subprocess,sys,uuid
from verify_science import FUNCTIONS,read
from verify_parameter import verify_parameter
from verify_continuum_extensions import verify_continuum_all
from controller_extensions import continuum_analysis,reconstruct_inputs,compute_models,compare_continuum
from engineering_adapter import verify_engineering_all,compare_engineering
FUNCTIONS.update(parameter=verify_parameter,continuum=verify_continuum_all,engineering=verify_engineering_all)

def save(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);temporary=path.with_name(path.name+'.'+uuid.uuid4().hex+'.tmp')
    try:
        temporary.write_text(json.dumps(data,indent=2,ensure_ascii=False),encoding='utf-8');os.replace(temporary,path)
    finally:
        if temporary.exists():temporary.unlink()
def validate_contract(root,module):
    if module!='decision':return
    cfg=read(root/'model_data/decision/algorithm.json')
    fixed={'max_threads':2,'path_endpoints':33,'demand_exponents':[3,5],'primary_exponent':5,'solver_tolerance_N':1e-7,'demand_width_tolerance':.1,'critical_regret_tolerance':.05,'checkpoints':list(range(33))}
    for name,expected in fixed.items():
        if cfg.get(name)!=expected:raise ValueError('Decision study contract requires '+name+'='+str(expected)+'.')
    import math
    suite=read(root/'model_data/decision/study_inputs.json')
    for group in suite['groups']:
        if len(group['training_Q'])!=27 or any(len(row)!=3 for row in group['training_Q']):raise ValueError('Decision calibration requires 27 three-component load states.')
        for path in group['paths']:
            Q=path['Q']
            if len(Q)!=33 or any(len(row)!=3 or not all(math.isfinite(x)for x in row)for row in Q):raise ValueError('Decision path requires 33 finite three-component load states.')
            if Q[0]!=Q[-1]:raise ValueError('Displacement correction requires identical first and final loads.')
def fingerprint(root,module):
    h=hashlib.sha256()
    for p in [root/'research_config.json',root/'run_research.m']:
        h.update(p.relative_to(root).as_posix().encode());h.update(p.read_bytes())
    for folder in [root/'models'/module,root/'model_data'/module,root/'reference_data'/module,root/'scripts']:
        if folder.exists():
            for p in sorted(folder.rglob('*')):
                if p.is_file()and '__pycache__'not in p.parts:
                    h.update(p.relative_to(root).as_posix().encode());h.update(p.read_bytes())
    return h.hexdigest()
def artifact_hashes(folder):
    return {p.relative_to(folder).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.rglob('*')) if p.is_file() and p.suffix in {'.mat','.json','.csv','.npz','.inp'} and not any(s in p.parts for s in ['preferences','temporary']) and p.name!='numerical_results.json'}
def check_artifacts(record):
    required={'fingerprint','complete','kind','data','artifacts'}
    if not required.issubset(record) or not isinstance(record['artifacts'],dict):raise RuntimeError('Incomplete cache record.')
    if record['complete'] and not record['artifacts']:raise RuntimeError('Complete cache has no numerical artifact inventory.')
    folder=Path(record['data']);missing=[]
    for name,expected in record.get('artifacts',{}).items():
        path=folder/name
        if not path.is_file():missing.append(name)
        elif hashlib.sha256(path.read_bytes()).hexdigest()!=expected:raise RuntimeError('Cached numerical result changed: '+name)
    if not folder.is_dir():missing.append('.')
    return missing
def cache_record(key,kind,folder,complete=True):
    return {'fingerprint':key,'complete':complete,'kind':kind,'data':str(folder),'artifacts':artifact_hashes(folder) if complete else {}}
def run(command,cwd,log,env=None):
    log.parent.mkdir(parents=True,exist_ok=True)
    with log.open('w',encoding='utf-8')as f:p=subprocess.run([str(x)for x in command],cwd=cwd,stdout=f,stderr=subprocess.STDOUT,env=env)
    if p.returncode:raise RuntimeError('Command stopped: '+str(log)+'\n'+log.read_text(encoding='utf-8',errors='replace')[-3000:])
def mq(path):return str(path).replace("'","''")
def matlab(args,expression,work):
    env=os.environ.copy();prefs=work/'preferences';temp=work/'temporary';prefs.mkdir(exist_ok=True);temp.mkdir(exist_ok=True);env.update(MATLAB_PREFDIR=str(prefs),TMP=str(temp),TEMP=str(temp));run([args.matlab,'-wait','-sd',args.root,'-batch',"maxNumCompThreads(2);"+expression],args.root,work/'computation.log',env)
def comparison(a,b):
    import numpy as np
    if isinstance(a,dict):
        values=[comparison(v,b[k])for k,v in a.items()];return(sum(v[0]for v in values),max([0]+[v[1]for v in values]))
    if isinstance(a,list):
        assert len(a)==len(b)
        try:
            x=np.asarray(a,dtype=float);y=np.asarray(b,dtype=float);d=float(np.max(abs(x-y)/np.maximum(1,np.maximum(abs(x),abs(y)))))if x.size else 0;assert d<1e-10;return x.size,d
        except (TypeError,ValueError):
            values=[comparison(x,y)for x,y in zip(a,b)];return(sum(v[0]for v in values),max([0]+[v[1]for v in values]))
    if isinstance(a,(int,float))and not isinstance(a,bool):d=abs(a-b)/max(1,abs(a),abs(b));assert d<1e-10;return 1,d
    assert a==b;return 0,0
def compare_reference(root,module,folder):
    n=0;maximum=0.;reference=root/'reference_data'/module
    if module in ['decision','mechanism']:
        sub='histories'if module=='decision'else'cases'
        for p in (reference/sub).glob('*.json'):
            c,d=comparison(read(p),read(folder/sub/p.name));n+=c;maximum=max(maximum,d)
    if module=='parameter':return read(folder/'array_comparison.json')
    return {'compared_numeric_values':n,'maximum_scaled_difference':maximum}
def reproduce(args,module,folder,key):
    folder.mkdir(parents=True,exist_ok=True)
    if module=='decision':
        expr=f"addpath('{mq(args.root/'models/decision')}');run_decision_model('{mq(args.root/'model_data/decision')}','{mq(folder)}','{key}');";matlab(args,expr,folder);(folder/'histories').mkdir(exist_ok=True)
        for p in folder.glob('*_response.json'):save(folder/'histories'/p.name.replace('_response',''),read(p))
    elif module=='mechanism':
        expr=f"addpath('{mq(args.root/'models/mechanism')}');run_mechanism_model('{mq(args.root/'model_data/mechanism')}','{mq(folder)}','{key}');";matlab(args,expr,folder)
    elif module=='parameter':
        expr=f"addpath('{mq(args.root/'models/parameter')}');run_parameter_model('{mq(args.root/'model_data/parameter')}','{mq(folder)}','{key}','{mq(args.root/'reference_data/parameter')}');";matlab(args,expr,folder)
        env=os.environ.copy();env['PARAMETER_ROOT']=str(folder)
        for name in ['verify_declared_inputs.py','prepare_periodic_figures.py','validate_theory_relationships.py']:run([sys.executable,args.root/'models/parameter'/name],folder,folder/(name+'.log'),env)
    elif module=='engineering':
        expr=f"addpath('{mq(args.root/'models/engineering')}');run_engineering('compute','all','{mq(folder)}');";matlab(args,expr,folder)
        value=verify_engineering_all(args.root,folder);value['reference_comparison']=compare_engineering(args.root,folder);save(folder/'numerical_results.json',value);return value
    elif module=='continuum':
        model=continuum_analysis(args,folder,run);value=FUNCTIONS[module](args.root,model);value['reference_comparison']=compare_continuum(args.root,model,comparison);save(folder/'numerical_results.json',value);return value
    else:raise ValueError('Unknown module.')
    numerical=FUNCTIONS[module](args.root,folder);numerical['reference_comparison']=compare_reference(args.root,module,folder);save(folder/'numerical_results.json',numerical);return numerical
def regenerate_figures(args,module,folder):
    folder.mkdir(parents=True,exist_ok=True);out=folder/'figures';out.mkdir(exist_ok=True);model=args.root/'models'/module;source=args.root/'reference_data'/module
    expr=f"addpath('{mq(model)}');"
    if module=='engineering':
        shutil.copytree(source,folder,dirs_exist_ok=True)
        expr+=f"run_engineering('figures','contact','{mq(folder)}');"
        matlab(args,expr,folder);return {'figure_groups':len(list((folder/'contact/figures').glob('*.fig'))),'output':str(folder/'contact/figures')}
    if module=='parameter':
        for fn in ['plot_phase_maps','plot_periodic_comparison','plot_bound_dominance']:expr+=f"{fn}('{mq(source/'figures')}','{mq(out)}');"
    else:
        function={'decision':'plot_decision_figures','mechanism':'plot_mechanism_figures','continuum':'plot_continuum_figures'}[module];expr+=f"{function}('{mq(source)}','{mq(folder)}');"
        if module=='decision':expr+=f"prepare_certificate_sensitivity('{mq(args.root/'model_data/decision')}','{mq(source)}','{mq(out)}');plot_certificate_sensitivity('{mq(out)}','{mq(out)}');plot_computation_performance('{mq(source)}','{mq(out)}');"
        if module=='continuum':expr+=f"plot_continuum_extensions('{mq(source)}','{mq(out)}');plot_mesh_refinement('{mq(source)}','{mq(out)}');"
    matlab(args,expr,folder);return {'figure_groups':len(list(out.glob('*.fig'))),'output':str(out)}

def finite_elements(args,folder):
    folder.mkdir(parents=True,exist_ok=True);model,result=compute_models(args,folder,run,save);result['numerical_checks']=FUNCTIONS['continuum'](args.root,model);return result

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]);p.add_argument('--mode',default='verify');p.add_argument('--module',default='all');p.add_argument('--matlab');p.add_argument('--output',type=Path);p.add_argument('--summary',type=Path);args=p.parse_args();args.root=args.root.resolve();args.output=args.output or args.root/'results';args.output.mkdir(parents=True,exist_ok=True)
    modules=['decision','mechanism','parameter','engineering','continuum']if args.module=='all'else[args.module]
    if args.mode in ['fe_compute','fe_inputs']:modules=['continuum']
    result={'completed':False,'mode':args.mode,'scientific_results':{}}
    try:
        for module in modules:
            print('Research module: '+module,flush=True);validate_contract(args.root,module);key=fingerprint(args.root,module);cache=args.output/'cache'/(module+'.json');record=read(cache)if cache.exists()else None
            if record and record['fingerprint']!=key:raise RuntimeError('Input/code/reference cache mismatch. Use a new output directory for the changed study.')
            missing=check_artifacts(record) if record else []
            if missing and record['kind']=='reference':raise RuntimeError('Supplied scientific data are absent: '+str(missing))
            if missing:record['complete']=False
            if args.mode=='verify':
                value=FUNCTIONS[module](args.root)
                if record is None:save(cache,cache_record(key,'reference',args.root/'reference_data'/module))
                action='independent numerical verification of supplied scientific data'
            elif args.mode=='compute':
                if record and record['complete']:value={'data':record['data'],'new_equilibrium_solves':0};action='reuse of matching complete results'
                elif record:
                    save(cache,cache_record(key,'computed',Path(record['data']),False));value=reproduce(args,module,Path(record['data']),key);save(cache,cache_record(key,'computed',Path(record['data'])));action='resumed numerical computation'
                else:
                    value=FUNCTIONS[module](args.root);save(cache,cache_record(key,'reference',args.root/'reference_data'/module));action='numerical verification followed by reuse of supplied results'
            elif args.mode=='reproduce':
                folder=args.output/'computed'/uuid.uuid4().hex[:12]/module;save(cache,cache_record(key,'computed',folder,False));value=reproduce(args,module,folder,key);save(cache,cache_record(key,'computed',folder));action='new equilibrium and cyclic-demand computation from model inputs' if module!='continuum' else 'new response analysis from supplied extracted finite-element fields'
            elif args.mode=='figures':value=regenerate_figures(args,module,args.output/'figures'/module);action='figure regeneration from supplied scientific data'
            elif args.mode=='fe_inputs':
                folder=args.output/'input_models'/uuid.uuid4().hex[:12];folder.mkdir(parents=True);_,value=reconstruct_inputs(args,folder,save);action='eight finite-element input reconstructions without solver invocation'
            elif args.mode=='fe_compute':value=finite_elements(args,args.output/'computed'/uuid.uuid4().hex[:12]/module);action='eight new finite-element solutions, thickness extraction and cyclic-demand analysis'
            else:raise ValueError('Unknown mode')
            result['scientific_results'][module]={'action':action,'values':value}
        result['completed']=True
    except Exception as e:result['error']=str(e)
    if args.summary:save(args.summary,result)
    print(json.dumps({'completed':result['completed'],'mode':args.mode,'modules':list(result['scientific_results']),'error':result.get('error')},ensure_ascii=False),flush=True);return 0 if result['completed']else 2
if __name__=='__main__':raise SystemExit(main())
