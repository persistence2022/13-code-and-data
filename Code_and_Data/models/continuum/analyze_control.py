from pathlib import Path
import json, hashlib, re, os
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parent; OLD=Path(os.environ.get('FE_BASELINE_ROOT',str(R))); OUT=R/'results';OUT.mkdir(exist_ok=True)
def save(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,default=lambda v:v.tolist()if isinstance(v,np.ndarray)else v.item()),encoding='utf-8')
def cycles(seq):
    x=np.asarray(seq,float);x=x[np.r_[True,np.diff(x)!=0]]
    if len(x)<2:return []
    d=np.sign(np.diff(x));rev=x[np.r_[0,np.flatnonzero(d[:-1]!=d[1:])+1,len(x)-1]];stack=[];res=[]
    for v in rev:
        stack.append(float(v))
        while len(stack)>2:
            old=abs(stack[-2]-stack[-3]);new=abs(stack[-1]-stack[-2])
            if old>new:break
            if len(stack)==3:res.append((.5,old));stack.pop(0)
            else:res.append((1.,old));del stack[-3:-1]
    return res+[(.5,abs(b-a))for a,b in zip(stack[:-1],stack[1:])]
def demand(S,m=5):return np.array([sum(w*(d/100.)**m for w,d in cycles(s))for s in np.asarray(S).T])
def read_case(folder,name):
    m=json.loads((folder/'model_manifest.json').read_text());states=json.loads((folder/'response_summary.json').read_text());e=pd.DataFrame(json.loads((folder/'energy.json').read_text())).set_index('step')
    st=pd.read_csv(folder/'fixed_material_stress.csv');cf=pd.read_csv(folder/'contact_field.csv');b=pd.read_csv(folder/'bolt_section_force.csv');bt=b.groupby(['step','bolt'],sort=False).SF1.mean().unstack()
    md=[];arr={};sums=[];prefixrows=[]
    for z in [4,8]:
        ss=st[(st.path_index>=0)&(st.z==z)];nodes=ss[ss.path_index==0].sort_values(['x','y']).node.to_numpy();coords=ss[ss.path_index==0].set_index('node').loc[nodes,['x','y','z']].to_numpy()
        S=ss.pivot(index='path_index',columns='node',values='S11').loc[:,nodes].to_numpy();D=demand(S);D3=demand(S,3);env=S.max(axis=1);De=demand(env[:,None])[0]
        lock=st[(st.step=='Lock')&(st.z==z)].set_index('node').loc[nodes,'S11'].to_numpy();delta=S-lock
        Q=np.asarray(m['loads']);X=np.column_stack([np.ones(len(Q)),Q]);fit=X@np.linalg.lstsq(X,delta,rcond=None)[0];fitres=delta-fit
        crit=np.argmax(D);pf=np.array([demand(S[:i+1])for i in range(len(S))]);active=np.argmax(pf,axis=1)
        gap=np.sort(pf,axis=1)[:,-1]-np.sort(pf,axis=1)[:,-2];margin=gap/np.maximum(pf.max(axis=1),1e-300)
        md.extend([{'case':name,'z_mm':z,'site_index':j+1,'x_mm':xyz[0],'y_mm':xyz[1],'D5':D[j],'D3':D3[j],'range_MPa':np.ptp(S[:,j]),'lock_S11_MPa':lock[j],'linear_fit_rms_MPa':np.sqrt(np.mean(fitres[:,j]**2))}for j,xyz in enumerate(coords)])
        prefixrows.extend([{'case':name,'z_mm':z,'index':i,'t':m['t'][i],'critical_site':int(active[i]+1),'critical_x':coords[active[i],0],'critical_y':coords[active[i],1],'prefix_D5max':pf[i].max(),'relative_top_margin':margin[i]}for i in range(len(S))])
        sm={'z_mm':z,'D5max':float(D.max()),'D3max':float(D3.max()),'critical_xyz_mm':coords[crit].tolist(),'max_range_MPa':float(np.ptp(S,axis=0).max()),'envelope_D5':float(De),'envelope_to_fixedmax_ratio':float(De/D.max()),'prefix_distinct_argmax_excluding_initial':int(len(set(active[1:]))),'prefix_argmax_switches_excluding_initial':int(np.sum(np.diff(active[1:])!=0)),'prefix_states_margin_over_1percent':int(np.sum(margin[1:]>.01)),'ordinary_load_linear_fit_relative_L2':float(np.linalg.norm(fitres)/max(np.linalg.norm(delta),1e-300)),'ordinary_load_linear_fit_max_abs_MPa':float(abs(fitres).max()),'max_closed_path_S11_difference_MPa':float(abs(S[-1]-S[0]).max()),'stress_translation_invariance_max_abs_D5':float(abs(demand(delta)-D).max())}
        sums.append(sm);arr[z]={'S':S,'D':D,'coords':coords,'lock':lock,'prefix':pf,'t':np.array(m['t']),'linear_fit':fit,'delta':delta}
    rows=[];h=m['h_mm'];key=lambda x,y:(int(round(x/h)),int(round(y/h)))
    area={key(-v[2],v[1]):a for v,a in zip(m['load_basis'],m['load_tributary_area'])}
    for s in states:
        c=cf[cf.step==s['step']];normal=bt.loc[s['step']].to_numpy();am=np.array(s['actual_applied_moments_Nmm']);rm=np.array(s['reaction_moments_Nmm'])
        rows.append({'step':s['step'],'path_index':s['path_index'],'Fz_N':s['Fz_N'],'contact_Fz_N':s['upper_contact_Fz_N'],'bolt1_N':normal[0],'bolt2_N':normal[1],'force_residual_N':np.linalg.norm([s['RFx_N'],s['RFy_N'],s['RFz_N']+s['Fz_N']]),'moment_residual_Nmm':np.linalg.norm(am+rm),'bolt_contact_residual_N':s['upper_contact_Fz_N']+s['Fz_N']-sum(normal),'CPRESS_min_MPa':c.CPRESS.min(),'CPRESS_max_MPa':c.CPRESS.max(),'COPEN_min_mm':c.COPEN.min(),'COPEN_max_mm':c.COPEN.max(),'compressive_area_mm2':sum(area[key(v.x,v.y)]for v in c.itertuples()if v.CPRESS>1e-6),'tensile_area_mm2':sum(area[key(v.x,v.y)]for v in c.itertuples()if v.CPRESS< -1e-6),'positive_open_area_mm2':sum(area[key(v.x,v.y)]for v in c.itertuples()if v.COPEN>1e-5),**e.loc[s['step']].to_dict()})
    f=pd.DataFrame(rows);lock=next(v for v in states if v['step']=='Lock');qscale=max(8000,np.abs(m['loads']).max(axis=0)[0]);mscale=np.abs(np.asarray(m['loads'])[:,1:]).max()
    checks={'preload_relative':float(abs(bt.loc['Pretension']-4000).max()/4000),'locked_U1_max_change_mm':float(max(np.max(abs(np.array(v['pretension_u1_mm'])-lock['pretension_u1_mm']))for v in states if v['path_index']>=0)),'force_relative':float(f.force_residual_N.max()/qscale),'moment_relative':float(f.moment_residual_Nmm.max()/mscale),'bolt_contact_relative':float(f.bolt_contact_residual_N.abs().max()/qscale),'max_penetration_mm':float(max(0,-f.COPEN_min_mm.min())),'max_positive_gap_mm':float(f.COPEN_max_mm.max()),'minimum_signed_CPRESS_MPa':float(f.CPRESS_min_MPa.min()),'energy_residual_over_maxSE':float(f.ETOTAL.abs().max()/f.ALLSE.abs().max()),'maximum_artificial_energy':float(f.ALLAE.abs().max()),'maximum_stabilization_energy':float(f.ALLSD.abs().max())}
    errors={}
    for ext in ['dat','msg']:
        p=folder/(name+'.'+ext)
        if p.exists():
            txt=p.read_text(errors='replace');errors[ext+'_errors']=len(re.findall(r'\*\*\*ERROR',txt));errors[ext+'_warnings']=len(re.findall(r'\*\*\*WARNING',txt))
    threshold={'preload_relative':.001,'locked_U1_max_change_mm':1e-8,'force_relative':1e-4,'moment_relative':.001,'bolt_contact_relative':.01,'max_penetration_mm':.001,'energy_residual_over_maxSE':.01}
    passed=all(checks[k]<=v for k,v in threshold.items())and all(v==0 for k,v in errors.items()if k.endswith('errors'))
    f.to_csv(OUT/(name+'_control_state_metrics.csv'),index=False);pd.DataFrame(md).to_csv(OUT/(name+'_material_metrics.csv'),index=False);pd.DataFrame(prefixrows).to_csv(OUT/(name+'_prefix_identity.csv'),index=False)
    return {'case':name,'input_sha256':hashlib.sha256((folder/'bridge.inp').read_bytes()).hexdigest(),'mechanics':checks,'errors':errors,'mechanics_pass':bool(passed),'layers':sums},arr,f

summary=[];pairs=[];plot={}
for orig,control in [('formal_h2_n65','nosep_h2_n65'),('formal_h4d3_n65','nosep_h4d3_n65'),('formal_h1_n65','nosep_h1_n65')]:
    cp=R/'runs'/control
    if not(cp/'response_summary.json').exists():continue
    a,A,af=read_case(OLD/'runs'/orig,orig);b,B,bf=read_case(cp,control);summary.extend([a,b])
    for z in [4,8]:
        x=A[z];y=B[z];assert np.array_equal(x['coords'],y['coords'])
        pairs.append({'original':orig,'control':control,'z_mm':z,'unilateral_D5max':float(x['D'].max()),'nosep_D5max':float(y['D'].max()),'unilateral_to_nosep_D5max_ratio':float(x['D'].max()/y['D'].max()),'same_final_critical_xyz':bool(np.array_equal(x['coords'][x['D'].argmax()],y['coords'][y['D'].argmax()])),'max_locked_stress_difference_MPa':float(abs(x['lock']-y['lock']).max()),'max_incremental_stress_difference_MPa':float(abs(x['delta']-y['delta']).max()),'unilateral_higher_site_count':int(np.sum(x['D']>y['D'])),'sites':len(x['D'])})
        key=control+('_mid'if z==4 else'_surface');plot[key]={'unilateral':x,'nosep':y}
    plot[control+'_state']={'unilateral':af.select_dtypes('number').to_numpy(),'nosep':bf.select_dtypes('number').to_numpy(),'columns':list(af.select_dtypes('number').columns)}
save(OUT/'control_comparison.json',{'runs':summary,'paired_layers':pairs,'interpretation':'No-separation active during pretension; compare locked states explicitly. Signed tensile contact is expected in the control. Load-linear fit is descriptive and not held-out validation.'})
save(OUT/'control_plot_data.json',plot)
print(json.dumps({'runs':[{'case':s['case'],'mechanics_pass':s['mechanics_pass'],'layers':s['layers']}for s in summary],'paired_layers':pairs},indent=2))
