from pathlib import Path
import json,hashlib
import numpy as np
import os
ROOT=Path(os.environ.get('PARAMETER_ROOT',str(Path(__file__).resolve().parent)))
def run():
    cfg=json.loads((ROOT/'inputs/phase_amplitude_inputs.json').read_text())
    data=json.loads((ROOT/'results/full/phase_amplitude_map.json').read_text())
    sample=json.loads((ROOT/'samples/finite_material_samples.json').read_text())
    Qs={(z['operator_id'],z['phase_degrees']):np.asarray(z['Q']) for z in sample}
    times=np.arange(33,dtype=float)/32
    assert np.array_equal(times,np.asarray(cfg['time']))
    phases=np.arange(0,360,10);amplitudes=np.r_[np.arange(60)*.02+.01,1.2]
    assert np.allclose(cfg['amplitude'],amplitudes,atol=1e-15,rtol=0)
    assert np.array_equal(cfg['phase_degrees'],phases)
    maximum=0.;cells=0;special=[]
    for op in ['O3','O4']:
        rr={r['phase_degrees']:r for r in data['records'] if r['operator_id']==op}
        assert set(rr)==set(phases)
        for phase in phases:
            phi=float(phase)*np.pi/180
            expected=np.column_stack([80000+24000*np.cos(2*np.pi*times),135000*np.sin(2*np.pi*times),110000*np.sin(4*np.pi*times+phi)])
            expected[-1]=expected[0];actual=Qs[(op,int(phase))]
            assert actual.shape==(33,3) and np.array_equal(actual[-1],actual[0])
            assert np.allclose(rr[phase]['amplitude'],amplitudes,atol=1e-15,rtol=0)
            for amplitude in amplitudes:
                difference=float(np.max(np.abs(amplitude*actual-amplitude*expected)));maximum=max(maximum,difference);cells+=1
                assert difference<1e-7
            if phase in [0,90,180,270]:
                means=actual[:-1].mean(axis=0);assert np.max(np.abs(means-[80000,0,0]))<1e-8
                spectrum=np.abs(np.fft.rfft(actual[:-1]-means,axis=0));peaks=np.argmax(spectrum,axis=0)
                assert np.array_equal(peaks,[1,1,2]);amps=spectrum[peaks,np.arange(3)]/16
                assert np.max(np.abs(amps-[24000,135000,110000]))<1e-7
                spectrum[peaks,np.arange(3)]=0;assert np.max(spectrum)<1e-7
                special.append({'operator':op,'phase':int(phase),'frequencies_cycles_per_period':peaks.tolist(),'means':means.tolist(),'harmonic_amplitudes_N':amps.tolist()})
    assert cells==4392
    result={'status':'PASS','independent_formula':'numpy.pi; t=arange(33)/32; q=[80000+24000cos(2*pi*t),135000sin(2*pi*t),110000sin(4*pi*t+phi)]','operator_phase_pairs':len(Qs),'amplitude_phase_operator_cells':cells,'scalar_load_comparisons':cells*33*3,'maximum_absolute_load_difference_N':maximum,'exact_duplicate_closure':True,'special_phase_frequency_checks':special,'source_sha256':hashlib.sha256((Path(__file__).resolve().parent/'run_phase_amplitude.m').read_bytes()).hexdigest()}
    (ROOT/'checks/declared_input_formula_verification.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='special_phase_frequency_checks'},indent=2))
if __name__=='__main__':run()
