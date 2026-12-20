from pathlib import Path
import numpy as np
from verify_science import read,operators,equilibrium,demand,scaled,cycles

def verify_parameter(root,data=None):
    root=Path(root);data=Path(data)if data else root/'reference_data/parameter'
    cfg=read(root/'model_data/parameter/phase_amplitude_inputs.json');models={m['operator_id']:m for m in cfg['operators']};scale=cfg['reference_stress_MPa']
    samples=read(data/'samples/finite_material_samples.json');periodic=read(data/'samples/periodic_material_samples.json')
    key=lambda v:(v['operator_id'],v['phase_degrees'],round(v['amplitude'],12))
    expected={key(v):v for v in periodic};maxQ=maxU=maxD=maxP=maxRotation=maxIncrement=0.;states=materials=rotations=0
    grid=read(data/'results/full/phase_amplitude_map.json');loads={(z['operator_id'],z['phase_degrees']):np.asarray(z['Q'])for z in samples};cells=0
    assert np.array_equal(cfg['time'],np.arange(33)/32)and np.array_equal(cfg['phase_degrees'],np.arange(0,360,10))
    for row in grid['records']:
        time=np.arange(33)/32;phi=float(row['phase_degrees'])*np.pi/180;Q=np.column_stack([80000+24000*np.cos(2*np.pi*time),135000*np.sin(2*np.pi*time),110000*np.sin(4*np.pi*time+phi)]);Q[-1]=Q[0];actual=loads[(row['operator_id'],row['phase_degrees'])]
        assert np.allclose(row['amplitude'],cfg['amplitude'],rtol=0,atol=1e-15)
        for amplitude in cfg['amplitude']:maxQ=max(maxQ,float(np.max(abs(amplitude*(Q-actual)))));cells+=1
        if row['phase_degrees']in[0,90,180,270]:
            means=actual[:-1].mean(axis=0);assert np.max(abs(means-[80000,0,0]))<1e-8;spectrum=abs(np.fft.rfft(actual[:-1]-means,axis=0));peaks=np.argmax(spectrum,axis=0);assert np.array_equal(peaks,[1,1,2]);assert np.max(abs(spectrum[peaks,np.arange(3)]/16-[24000,135000,110000]))<1e-7
    assert cells==4392 and maxQ<1e-7
    for z in samples:
        m=models[z['operator_id']];t=np.asarray(cfg['time']);phi=np.deg2rad(z['phase_degrees'])
        Q=np.column_stack([80000+24000*np.cos(2*np.pi*t),135000*np.sin(2*np.pi*t),110000*np.sin(4*np.pi*t+phi)]);Q[-1]=Q[0]
        maxQ=max(maxQ,float(np.max(abs(Q-z['Q']))));assert maxQ<1e-7
        op=operators(m,Q);U=equilibrium(op,z['amplitude']);C=np.asarray(m['C']);S=U@C.T+np.asarray(m['S0']);D=demand(S,scale)
        maxU=max(maxU,scaled(U,z['U']));maxD=max(maxD,scaled(D,z['D']));states+=len(Q)
        Dc=demand(np.linalg.solve(np.asarray(m['K'])+np.diag(m['kc']),np.asarray(m['B'])@Q.T).T@C.T,scale);maxD=max(maxD,scaled(Dc,z['closed_unit_D']))
        P=np.zeros((384,2))
        for j in range(384):
            x=S[:-1,j];i=int(np.argmax(x));xc=np.r_[x[i:],x[:i],x[i]];P[j]=demand(xc[:,None],scale)[0];materials+=1
            if z['phase_degrees']in[0,90,180,270]and j in[0,127,255,383]:
                for shift in range(32):
                    y=np.roll(x,shift);k=int(np.argmax(y));v=demand(np.r_[y[k:],y[:k],y[k]][:,None],scale)[0];maxRotation=max(maxRotation,scaled(v,P[j]));previous=demand(np.r_[y,y[0]][:,None],scale)[0]
                    for repeats in[2,3,4]:
                        current=demand(np.r_[np.tile(y,repeats),y[0]][:,None],scale)[0];maxIncrement=max(maxIncrement,scaled(current-previous,P[j]));previous=current
                    rotations+=1
        maxP=max(maxP,scaled(P,expected[key(z)]['periodic_D']))
    assert len(samples)==216 and max(maxU,maxD,maxP,maxRotation,maxIncrement)<1e-10
    return {'grid_cells':4392,'independently_sampled_cells':len(samples),'all_declared_phases_checked':72,'equilibrium_states':states,'periodic_material_histories':materials,'rotated_origin_cases':rotations,'repeated_block_increments':3*rotations,'maximum_load_formula_difference_N':maxQ,'maximum_scaled_displacement_difference':maxU,'maximum_scaled_finite_demand_difference':maxD,'maximum_scaled_periodic_demand_difference':maxP,'maximum_scaled_rotation_difference':maxRotation,'maximum_scaled_increment_difference':maxIncrement}
