from pathlib import Path
import json
import numpy as np
from verify_phase_checks import cycles,demands
import os
ROOT=Path(os.environ.get('PARAMETER_ROOT',str(Path(__file__).resolve().parent)))
def key(x):return (x['operator_id'],x['phase_degrees'],round(x['amplitude'],12))
def one(x,scale):
    return sum((w*(r/scale)**np.array([3,5]) for w,r in cycles(x)),start=np.zeros(2))
def run():
    inp=json.loads((ROOT/'inputs/phase_amplitude_inputs.json').read_text());scale=inp['reference_stress_MPa']
    ops={x['operator_id']:x for x in inp['operators']}
    sampled=json.loads((ROOT/'samples/finite_material_samples.json').read_text())
    expected={key(z):np.asarray(z['periodic_D']) for z in json.loads((ROOT/'samples/periodic_material_samples.json').read_text())}
    maxd=0.;maxrot=0.;maxinc=0.;rotations=0;materials=0
    for z in sampled:
        op=ops[z['operator_id']];S=np.asarray(z['U'])@np.asarray(op['C']).T+np.asarray(op['S0']);D=np.zeros((384,2))
        for j in range(384):
            x=S[:-1,j];i=int(np.argmax(x));xr=np.r_[x[i:],x[:i],x[i]];D[j]=one(xr,scale);materials+=1
            if z['phase_degrees'] in [0,90,180,270] and j in [0,127,255,383]:
                for shift in range(32):
                    xx=np.roll(x,shift);ii=int(np.argmax(xx));canonical=np.r_[xx[ii:],xx[:ii],xx[ii]]
                    maxrot=max(maxrot,float(np.max(np.abs(one(canonical,scale)-D[j])/np.maximum(1,D[j]))))
                    prev=one(np.r_[xx,xx[0]],scale)
                    for n in [2,3,4]:
                        nxt=one(np.r_[np.tile(xx,n),xx[0]],scale)
                        maxinc=max(maxinc,float(np.max(np.abs(nxt-prev-D[j])/np.maximum(1,D[j]))));prev=nxt
                    rotations+=1
        maxd=max(maxd,float(np.max(np.abs(D-expected[key(z)])/np.maximum(1,D))))
    assert max(maxd,maxrot,maxinc)<1e-10
    receipt={'independent_python_material_histories':materials,'independent_exponent_values':2*materials,'cyclic_origin_tests':rotations,'repeated_cycle_increment_tests':3*rotations,'maximum_scaled_matlab_comparison_difference':maxd,'maximum_scaled_rotation_difference':maxrot,'maximum_scaled_increment_difference':maxinc,'status':'PASS','sample':'216 grid cells: all phases, amplitude .01, .61, 1.2; arbitrary-origin tests use phases 0/90/180/270 and points 1/128/256/384'}
    (ROOT/'checks/periodic_independent_verification.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
if __name__=='__main__':run()
