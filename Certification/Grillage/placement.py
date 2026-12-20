from itertools import combinations,product
from pathlib import Path
import argparse
import numpy as np
from grillage import P,ALL,ACCESS,loads,Solver,G,GAP,CLOSED,reference,losses,write

def run(out):
    out.mkdir(exist_ok=True,parents=True)
    rows,sets = [],[]
    for method in ('base','time','combined'):
        lower,upper,exact,widths = [],[],[],[]
        for n,level,angle in product(P['samples'],P['amplitude_kN'],P['angle_deg']):
            f = loads(n,level,angle)
            solver = Solver(method)
            u = np.array([solver.linear(y,G@solver.linear(y,CLOSED)<GAP) for y in f])
            _,_,lo,hi = solver.bounds(u,f)

            _,ref = reference(f)
            assert np.all(lo<=ref+1.e-12*(1+ref)) and np.all(hi>=ref-1.e-12*(1+ref))

            l = 1-losses(lo,hi)
            h = np.minimum(1,hi/lo.max()) if lo.max()>0 else np.ones_like(hi)
            p = ref/ref.max()
            assert np.all(l<=p+1.e-9) and np.all(p<=h+1.e-9)
            lower.append(l)
            upper.append(h)
            exact.append(p)
            width = 2*(hi.max()-lo.max())/(hi.max()+lo.max())
            widths.append(width)
            for i in ALL:
                rows.append(dict(method=method,samples=n,amplitude_kN=level,angle_deg=angle,
                                 anchor=i+1,width=width,lower=l[i],upper=h[i],actual=p[i]))

        for size in range(1,len(ALL)+1):
            for ids in combinations(ALL,size):
                def best(data):
                    return np.max(np.array(data)[:,ids],axis=1)
                l,h,p = best(lower),best(upper),best(exact)
                target = 1.-P['loss']
                ok = l>=target
                fail = h<target
                sets.append(dict(method=method,anchors='-'.join(str(i+1) for i in ids),
                                 size=size,positive=sum(ok),negative=sum(fail),
                                 undecided=sum(~ok & ~fail),
                                 joint=sum(ok & (np.array(widths)<=P['width'])),
                                 actual=sum(p>=target),min_lower=l.min(),
                                 min_actual=p.min(),min_upper=h.min()))
    write(out,'retention',rows)
    write(out,'placement',sets)

if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=Path(__file__).resolve().parent/'computed')
    run(parser.parse_args().out)
