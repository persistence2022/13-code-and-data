from pathlib import Path
import importlib.util,json
import numpy as np

def verifier(root):
    path=Path(root)/'models/engineering/utilities/verify_engineering.py'
    spec=importlib.util.spec_from_file_location('independent_engineering',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module.verify

def verify_engineering_all(root,data=None):
    root=Path(root);source=Path(data) if data else root/'reference_data/engineering';fn=verifier(root)
    return {study:fn(source/study/'results',root/'models/engineering/models'/study/'engineering_protocol.json') for study in ['raw','contact']}

def compare_engineering(root,data):
    reference=Path(root)/'reference_data/engineering';data=Path(data);count=0;maximum=0.
    def compare(a,b,key=''):
        nonlocal count,maximum
        if any(s in key.lower() for s in ['second','elapsed','fingerprint','source_hash','timestamp']):return
        if isinstance(a,dict):
            for k,v in a.items():
                if k in b:compare(v,b[k],k)
                else:raise AssertionError('Missing numerical field '+k)
        elif isinstance(a,list):
            assert len(a)==len(b)
            try:
                x=np.asarray(a,dtype=float);y=np.asarray(b,dtype=float)
            except (TypeError,ValueError):
                for x,y in zip(a,b):compare(x,y,key)
                return
            if x.size:
                error=float(np.max(abs(x-y)));scale=float(np.max(abs(x)))
                assert np.allclose(x,y,rtol=1e-10,atol=1e-12),key
                maximum=max(maximum,error/max(1e-14,scale));count+=x.size
        elif isinstance(a,(float,int)) and not isinstance(a,bool):
            assert np.isclose(a,b,rtol=1e-10,atol=1e-12),key
            maximum=max(maximum,abs(a-b)/max(1e-14,abs(a)));count+=1
        else:assert a==b,(key,a,b)
    files=0
    for study in ['raw','contact']:
        for pattern in ['history_*.json','policy_*.json','ablation_*.json','finite_element_operators.json']:
            for p in (reference/study/'results').glob(pattern):
                b=data/study/'results'/p.name
                compare(json.loads(p.read_text()),json.loads(b.read_text()));files+=1
    return {'files_compared':files,'numeric_values_compared':count,'maximum_scaled_difference':maximum}
