from pathlib import Path
import sys
if len(sys.argv)>2 or (len(sys.argv)==2 and sys.argv[1] in ("-h","--help")):
    raise SystemExit('Usage: python prefix.py ["repository root"]')
import numpy as np
z=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[2]
def read(path):return (z/path).read_text(encoding="utf-8-sig")
base='Code_and_Data/'
import csv
from collections import defaultdict
def rf(s):
    s=np.array(s)
    ind=np.r_[True,np.diff(s)!=0]
    s=s[ind]
    if len(s)<2:return [0,0,0,0]
    turns=np.flatnonzero(np.r_[True,np.diff(s)[1:]*np.diff(s)[:-1]<0,True])
    stack=[]; pairs=[]
    for v in s[turns]:
        stack.append(v)
        while len(stack)>2:
            a,b,c=stack[-3:]
            if abs(a-b)>abs(b-c):break
            if len(stack)==3:
                pairs.append((.5,abs(a-b)))
                stack.pop(0)
            else:
                pairs.append((1,abs(a-b)))
                stack[-3:-1]=[]
    pairs.extend((.5,abs(a-b)) for a,b in zip(stack,stack[1:]))
    demand=sum(w*(r/100)**5 for w,r in pairs)
    full=sum(w*(r/100)**5 for w,r in pairs if w==1)
    return [demand,full,sum(w==1 for w,r in pairs),len(pairs)]
for cond in ['nosep_h1_n65','nosep_h4d3_n65','nosep_h2_n65','formal_h1_n65']:
    rows=csv.DictReader(read(base+'reference_data/continuum/runs/'+cond+'/fixed_material_stress.csv').splitlines())
    d=defaultdict(list)
    for r in rows:
        if float(r['z'])==8 and int(r['path_index'])>=0:
            d[(float(r['x']),float(r['y']))].append(float(r['S11']))
    print(cond,len(d),len(next(iter(d.values()))))
    assert len(d)==45 and all(len(s)==65 for s in d.values())
    last=None
    for i in range(1,65):
        results=[(rf(s[:i+1]),pt) for pt,s in d.items()];results.sort(reverse=True)
        (dmax,full,nfull,n),pt=results[0]
        if pt!=last or i==64:
            print(i,pt,'Dmax=',dmax,'nfull',nfull,'npairs',n,'full_fraction',full/dmax,'next gap',1-results[1][0][0]/dmax,'other points max full',max(row[0][1] for row in results))
            last=pt
