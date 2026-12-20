from pathlib import Path
import json,csv
import numpy as np
import pandas as pd

def read(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def cycles(x):
    x=np.asarray(x);x=x[np.r_[True,np.diff(x)!=0]]
    if len(x)<2:return np.zeros((0,2))
    sign=np.sign(np.diff(x));turn=x[np.r_[0,np.where(sign[:-1]!=sign[1:])[0]+1,len(x)-1]];stack=[];result=[]
    for value in turn:
        stack.append(float(value))
        while len(stack)>2:
            a=abs(stack[-2]-stack[-3]);b=abs(stack[-1]-stack[-2])
            if a>b:break
            if len(stack)==3:result.append((.5,a));stack.pop(0)
            else:result.append((1.,a));del stack[-3:-1]
    result.extend((.5,abs(b-a))for a,b in zip(stack[:-1],stack[1:]))
    return np.asarray(result).reshape(-1,2)
def demand(S,scale):
    out=np.zeros((S.shape[1],2))
    for j,s in enumerate(S.T):
        c=cycles(s);out[j]=[(c[:,0]*(c[:,1]/scale)**m).sum()for m in (3,5)]
    return out
def operators(model,Q):
    K=np.array(model['K']);kc=np.array(model['kc']);p=np.array(model['p']);gap=np.array(model['gap']);B=np.array(model['B']);C=np.array(model['C']);active=((np.arange(256)[:,None]>>np.arange(8))&1).astype(bool);A=K[None,:,:]+np.eye(8)[None,:,:]*(kc*active)[:,None,:];inverse=np.linalg.inv(A);u0=np.einsum('kij,kj->ki',inverse,-p+kc*active*gap);u1=np.einsum('kij,jt->kti',inverse,B@Q.T)
    return K,kc,p,gap,B,C,active,u0,u1
def equilibrium(op,a=1):
    K,kc,p,gap,B,C,active,u0,u1=op;candidate=u0[:,None,:]+a*u1;good=np.all((2*active[:,None,:]-1)*(gap-candidate)>=-2e-10,axis=2);assert np.all(np.any(good,axis=0));return candidate[np.argmax(good,axis=0),np.arange(u1.shape[1])]
def scaled(a,b):return float(np.max(np.abs(np.asarray(a)-np.asarray(b))/np.maximum(1,np.maximum(np.abs(a),np.abs(b)))))

def verify_decision(root,data=None):
    root=Path(root);data=Path(data)if data else root/'reference_data/decision';suite=read(root/'model_data/decision/study_inputs.json');cfg=read(root/'model_data/decision/algorithm.json');scale=cfg['demand_reference_MPa'];queries={p:0 for p in ['uniform','residual','goal']};max_error=0.;states=0;inclusions=0;max_regret=0.;history_checks=0
    for group in suite['groups']:
        model=group['operator'];beta=np.array(model['Cdual']);S0=np.array(model['S0'])
        for path in group['paths']:
            record=read(data/'histories'/(path['id']+'.json'));Q=np.array(path['Q']);op=operators(model,Q);K,kc,p,gap,B,C=op[:6];U=equilibrium(op);D=demand(U@C.T+S0,scale);max_error=max(max_error,scaled(U,record['reference_U']),scaled(D,record['reference_D']));states+=len(Q);top=D.max(axis=0)
            for policy in record['policies']:
                Uh=np.array(policy['U']);S=Uh@C.T+S0;Dh=demand(S,scale);max_error=max(max_error,scaled(Dh,policy['Dhat']));residual=Uh@K.T+kc*np.minimum(Uh-gap,0)-Q@B.T+p;eta=np.sqrt(np.maximum(np.sum(np.linalg.solve(K,residual.T).T*residual,axis=1),0));max_error=max(max_error,scaled(eta,policy['eta']));E=eta[:,None]*beta;assert np.all(np.abs(S-(U@C.T+S0))<=E+2*cfg['numeric_guard_MPa'])
                lo=np.array(policy['lower']);hi=np.array(policy['upper']);assert np.all(D>=lo-1e-10*np.maximum(1,top))and np.all(D<=hi+1e-10*np.maximum(1,top));inclusions+=D.size;j=np.array(policy['selected_point'],int)-1;assert scaled(Dh[j,np.arange(2)],Dh.max(axis=0))<1e-10;regret=max(0.,1-D[j[1],1]/top[1]);max_regret=max(max_regret,regret);assert regret<=.05+1e-10
                history=policy['history'];history=[history]if isinstance(history,dict)else history;selected=np.atleast_1d(policy['selected_indices']);assert len(set(selected))==len(selected)==history[-1]['budget'];gates=[]
                for h in history:
                    gate=np.array(h['width'])<=.1;gate&=np.array(h['regret'])<=.05;assert np.array_equal(gate,h['gate']);gates.append(bool(gate[1]));history_checks+=1
                assert gates[-1]and not any(gates[:-1]);queries[policy['policy']]+=len(selected)
    assert max_error<1e-10
    return {'paths':72,'exact_equilibrium_states':states,'material_exponent_inclusions':inclusions,'checkpoint_conditions_checked':history_checks,'maximum_scaled_difference':max_error,'maximum_material_selection_regret':max_regret,'exact_queries':queries,'goal_query_reduction_vs_residual':1-queries['goal']/queries['residual']}

def verify_mechanism(root,data=None):
    root=Path(root);data=Path(data)if data else root/'reference_data/mechanism';maxU=maxD=maxRoot=0.;amplitudes=values=0;case_results=[]
    for path in sorted((data/'cases').glob('*.json')):
        d=read(path);Q=np.array(d['Q']);op=operators(d['model'],Q);C=op[5];scale=d['demand_scale'];du=dd=dr=0.
        for sample in d['samples']:
            U=equilibrium(op,sample['amplitude']);D=demand(U@C.T,scale);du=max(du,float(np.max(np.abs(U-np.array(sample['U'])))));dd=max(dd,scaled(D,np.array([sample['D3'],sample['D5']]).T));amplitudes+=1;values+=D.size
        roots=d['strict_roots'];roots=[]if not roots else([roots]if isinstance(roots,dict)else roots)
        for event in roots:
            p=np.array(event['difference_coefficients']);interval=event['interval'];z=(event['amplitude']-np.mean(interval))/((interval[1]-interval[0])/2);rr=np.polynomial.polynomial.polyroots(p);rr=rr[abs(rr.imag)<1e-7].real;dr=max(dr,float(min(abs(rr-z))*(interval[1]-interval[0])/2))
        assert du<1e-8 and dd<1e-8 and dr<1e-8;maxU=max(maxU,du);maxD=max(maxD,dd);maxRoot=max(maxRoot,dr);case_results.append({'case_id':d['case_id'],'first_release':d['first_release'],'control_intersections':roots})
    assert len(case_results)==34
    return {'cases':34,'amplitudes':amplitudes,'material_exponent_values':values,'maximum_displacement_difference_mm':maxU,'maximum_scaled_demand_difference':maxD,'maximum_root_difference':maxRoot,'event_results':case_results}

def verify_continuum(root,data=None):
    root=Path(root);data=Path(data)if data else root/'reference_data/continuum';names=['formal_h4_n65','formal_h2_n65','formal_h2_n129','formal_h4d3_n65','formal_h1_n65'];maximum=0.;count=0;rows=[]
    for name in names:
        table=pd.read_csv(data/'runs'/name/'fixed_material_stress.csv');table=table[table.path_index>=0]
        for z,label in [(4,'midplane'),(8,'surface')]:
            part=table[table.z==z];S=part.pivot(index='path_index',columns='material_id',values='S11').to_numpy();D=demand(S,100)[:,1];stored=pd.read_csv(data/'results'/(name+'_'+label+'_material_demand.csv'));difference=float(max(abs(D-stored.D5.to_numpy())));assert difference<1e-12;coordinates=part[part.path_index==0].sort_values('material_id')[['x','y','z']].to_numpy();assert np.array_equal(coordinates,stored[['x_mm','y_mm','z_mm']].to_numpy());maximum=max(maximum,difference);count+=len(D);rows.append({'case':name,'z_mm':z,'D5max':float(D.max()),'critical_material_id':int(stored.material_id.iloc[D.argmax()]),'maximum_D5_difference':difference})
    return {'finite_element_jobs_recomputed':0,'fixed_material_histories':count,'maximum_absolute_D5_difference':maximum,'material_results':rows}

FUNCTIONS={'decision':verify_decision,'mechanism':verify_mechanism,'continuum':verify_continuum}
