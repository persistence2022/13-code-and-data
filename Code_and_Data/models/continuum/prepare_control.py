from pathlib import Path
import argparse, hashlib, json, shutil, difflib, datetime, os
R=Path(__file__).resolve().parent
OLD=Path(os.environ.get('FE_BASELINE_ROOT',str(R)))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,o): p.write_text(json.dumps(o,ensure_ascii=False,indent=2),encoding='utf-8')
def prepare(source,name):
    src=OLD/'runs'/source; dst=R/'runs'/name
    if dst.exists(): raise RuntimeError('Refuse existing run directory: '+str(dst))
    dst.mkdir(parents=True);(dst/'scratch').mkdir()
    original=(src/'bridge.inp').read_text()
    old='*Surface Behavior, pressure-overclosure=HARD'
    new='*Surface Behavior, NO SEPARATION'
    assert original.count(old)==1
    replacement=original.replace(old,new)
    (dst/'bridge.inp').write_text(replacement,encoding='ascii')
    assert replacement.replace(new,old)==original
    m=json.loads((src/'model_manifest.json').read_text())
    m.update(name=name,contact_mode='NO SEPARATION; frictionless tangential behavior',source_run=source,source_input_sha256=sha(src/'bridge.inp'),input_sha256=sha(dst/'bridge.inp'),control_definition='Normal separation is prevented after first contact throughout seating, pretension, lock and external path. It is a numerical counterfactual, not a bonded or tested specimen. Geometry, discretization, steel law, all loads, boundary conditions, and outputs are otherwise identical.')
    write(dst/'model_manifest.json',m);shutil.copy2(src/'path.csv',dst/'path.csv')
    print(json.dumps({'created':str(dst),'input_sha256':m['input_sha256'],'solid_elements':m['solid_elements']},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',required=True);p.add_argument('--name',required=True);a=p.parse_args();prepare(a.source,a.name)
