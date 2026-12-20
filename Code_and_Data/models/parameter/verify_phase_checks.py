from pathlib import Path
import json, sys
import numpy as np
import os
ROOT=Path(os.environ.get('PARAMETER_ROOT',str(Path(__file__).resolve().parent)))

def cycles(x):
    x=np.asarray(x,dtype=float);x=x[np.r_[True,np.diff(x)!=0]]
    if len(x)<2:return []
    dr=np.sign(np.diff(x));turns=x[np.r_[0,np.where(dr[:-1]!=dr[1:])[0]+1,len(x)-1]]
    stack=[];out=[]
    for p in turns:
        stack.append(float(p))
        while len(stack)>2:
            old=abs(stack[-2]-stack[-3]);new=abs(stack[-1]-stack[-2])
            if old>new:break
            if len(stack)==3:out.append((.5,old));stack.pop(0)
            else:out.append((1.,old));del stack[-3:-1]
    out.extend((.5,abs(b-a)) for a,b in zip(stack[:-1],stack[1:]))
    return out

def demands(S,scale):
    result=np.zeros((S.shape[1],2))
    for j in range(S.shape[1]):
        for w,r in cycles(S[:,j]):result[j]+=w*(r/scale)**np.array([3,5])
    return result

def verify(mode):
    inp=json.loads((ROOT/'inputs/phase_amplitude_inputs.json').read_text())
    ops={x['operator_id']:{k:np.asarray(v) if isinstance(v,list) else v for k,v in x.items()} for x in inp['operators']}
    masks=((np.arange(256)[:,None]>>np.arange(8)[None,:])&1).astype(bool)
    branches={k:np.linalg.inv(o['K'][None,:,:]+np.eye(8)[None,:,:]*(o['kc'][None,:]*masks)[:,None,:]) for k,o in ops.items()}
    cases=json.loads((ROOT/'samples/finite_material_samples.json').read_text())
    max_u=0.;max_d=0.;max_closed=0.;max_res=0.;states=0
    for z in cases:
        o=ops[z['operator_id']];Q=np.asarray(z['Q']);a=z['amplitude'];answer=[]
        t=np.asarray(inp['time']);phi=np.deg2rad(z['phase_degrees']);Q_expected=np.column_stack([80000+24000*np.cos(2*np.pi*t),135000*np.sin(2*np.pi*t),110000*np.sin(4*np.pi*t+phi)]);Q_expected[-1]=Q_expected[0]
        assert np.max(np.abs(Q-Q_expected))<1e-7,'Stored loads do not match the declared phase-amplitude family'
        for q in a*Q:
            rhs=o['B']@q-o['p'];R=rhs[None,:]+o['kc'][None,:]*masks*o['gap'][None,:]
            cand=np.einsum('bij,bj->bi',branches[z['operator_id']],R)
            admissible=np.all(np.where(masks,cand<=o['gap']+1e-12,cand>=o['gap']-1e-12),axis=1)
            ok=np.flatnonzero(admissible);assert len(ok)>0
            u=cand[ok[0]];res=o['K']@u+o['kc']*np.minimum(u-o['gap'],0)-rhs
            max_res=max(max_res,float(np.linalg.norm(res)));answer.append(u);states+=1
        U=np.asarray(answer);max_u=max(max_u,float(np.max(np.abs(U-z['U']))))
        D=demands(U@o['C'].T+o['S0'],inp['reference_stress_MPa']);expected=np.asarray(z['D'])
        max_d=max(max_d,float(np.max(np.abs(D-expected)/np.maximum(1,abs(expected)))))
        V=np.linalg.solve(o['K']+np.diag(o['kc']),o['B']@Q.T).T
        Dc=demands(V@o['C'].T,inp['reference_stress_MPa']);expected=np.asarray(z['closed_unit_D'])
        max_closed=max(max_closed,float(np.max(np.abs(Dc-expected)/np.maximum(1,abs(expected)))))
    result={'mode':mode,'case_count':len(cases),'equilibrium_states':states,'material_demand_pairs':len(cases)*384*2,'maximum_displacement_absolute_error_mm':max_u,'maximum_demand_scaled_error':max_d,'maximum_closed_demand_scaled_error':max_closed,'maximum_residual_N':max_res,'method':'NumPy enumeration of all 256 contact masks and independent three-point rainflow with residual half cycles'}
    assert max_u<1e-10 and max_d<1e-10 and max_closed<1e-10
    result['status']='PASS';(ROOT/f'checks/{mode}_independent_verification.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
if __name__=='__main__':verify(sys.argv[1] if len(sys.argv)>1 else 'full')
