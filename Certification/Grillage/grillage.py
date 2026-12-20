import os
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[var] = '1'

import argparse
import csv
import json
import tracemalloc
from itertools import product
from pathlib import Path
from time import perf_counter
import numpy as np

ROOT = Path(__file__).resolve().parent
P = json.loads((ROOT/'model.json').read_text(encoding='utf-8'))
SIG = P['reference_MPa']
M = P['exponent']
ALL = np.arange(8)
ACCESS = dict(fixed=np.array(P['fixed'])-1, restricted=np.array(P['restricted'])-1, free=ALL)
METHODS = ('warm','cache','residual','base','time','combined')

def grid():

    E, h, side = P['E_MPa'], P['pitch_mm'], P['beam_side_mm']
    K = np.zeros((60,60))
    ke = E*side**4/(12*h**3)*np.array([
        [12,6,-12,6], [6,4,-6,2], [-12,-6,12,-6], [6,2,-6,4]])
    for i,j in product(range(5),range(4)):
        n = 3*(5*j+i)
        for axis,step,exists in ((1,3,i<4),(2,15,j<3)):
            if exists:
                ids = [n,n+axis,n+step,n+step+axis]
                K[np.ix_(ids,ids)] += ke
    pins = [3*(5*j+i) for i,j in P['anchors_ij']]
    G = np.eye(60)[pins]
    rod = E*P['rod_area_mm2']/P['rod_length_mm']
    pad = P['pad_stiffness_N_mm']
    preload = 1.e3*np.array(P['preload_kN'])
    K += rod*G.T@G
    C = rod*G/P['rod_area_mm2']
    return K,G,C,preload,pad

K,G,C,PRE,PAD = grid()
GAP = PRE/PAD
OFFSET = PRE/P['rod_area_mm2']
CLOSED = np.ones(8,dtype=bool)

def loads(n,amplitude,angle):

    t = np.arange(n-1)*2*np.pi/(n-1)
    a = np.deg2rad(angle)
    f = np.zeros((n-1,60))
    for i,j in product(range(5),range(4)):
        x,y = (i-2)/2, (j-1.5)/1.5
        d = x*np.cos(a)+y*np.sin(a)
        e = -x*np.sin(a)+y*np.cos(a)
        f[:,3*(j*5+i)] = amplitude*1000*(.60+.32*np.sin(t)+.08*np.sin(3*t+.2)
                                      +.35*d*np.cos(t)+.20*e*np.sin(2*t+.50))
    return f

def excursions(x,rad=None):

    p = [0]
    for i in range(1,len(x)):
        if x[i] == x[p[-1]]:
            continue
        while len(p)>1 and (x[i]-x[p[-1]])*(x[p[-1]]-x[p[-2]])>0:
            p.pop()
        p.append(i)
    resolved = rad is not None and np.all(abs(np.diff(x))>rad[1:]+rad[:-1])
    stack,edges = [],[]
    for i in p:
        stack.append(i)
        while len(stack)>2:
            a,b,c = stack[-3:]
            y,z = abs(x[a]-x[b]),abs(x[b]-x[c])
            if resolved and abs(y-z) <= rad[a]+2*rad[b]+rad[c]:
                resolved = False
            if y>z:
                break
            edges.append((a,b))
            if len(stack)==3:
                stack.pop(0)
            else:
                edges.append((a,b))
                del stack[-3:-1]
    edges.extend(zip(stack,stack[1:]))
    return edges,resolved

def demand(x):
    edges,_ = excursions(x)
    return .5*sum((abs(x[a]-x[b])/SIG)**M for a,b in edges)

def single(x,e):
    edges,stable = excursions(x,e)
    ranks = np.zeros(len(x)-1)
    margin = np.zeros_like(ranks)
    for i,(a,b) in enumerate(edges):
        ranks[i] = abs(x[a]-x[b])/SIG
        margin[i] = (e[a]+e[b])/SIG
    d = .5*sum(ranks**M)
    p = d**(1/M)
    w = (2**(M-1)*(.5*e[0]**M + .5*e[-1]**M + sum(e[1:-1]**M)))**(1/M)/SIG
    v = 2*max(e)/SIG
    l = max(max(0,p-w)**M,.5*sum(np.maximum(0.,ranks-v)**M))
    h = min((p+w)**M,.5*sum((ranks+v)**M))
    if stable:
        l = max(l,.5*sum(np.maximum(0.,ranks-margin)**M))
        h = min(h,.5*sum((ranks+margin)**M))
    return d,l,h

def project(lo,hi):
    y = np.empty_like(lo)
    x = hi[-1]
    for a,b in zip(lo[::-1],hi[::-1]):
        x = min(max(x,a),b)
    for i,(a,b) in enumerate(zip(lo,hi)):
        x = min(max(x,a),b)
        y[i] = x
    return y

def envelope(lo,hi):

    n,s = lo.shape
    pos = np.full((n,s),-np.inf)
    neg = pos.copy()
    best = pos.copy()
    best[0],pos[0],neg[0] = 0.,hi[0],-lo[0]
    for t in range(1,n):
        l,h = lo[t],hi[t]
        left = np.maximum(pos[:t]-l,neg[:t]+l)
        right = np.maximum(pos[:t]-h,neg[:t]+h)
        b = slice(1,t+1)
        best[b] = np.maximum(best[b],np.maximum(left,right))
        pos[b] = np.maximum(pos[b],np.maximum(left+l,right+h))
        neg[b] = np.maximum(neg[b],np.maximum(left-l,right-h))
        pos[0] = np.maximum(pos[0],h)
        neg[0] = np.maximum(neg[0],-l)
    up = []

    for seq in np.maximum.accumulate(best,axis=0).T:
        hull = []
        for i,y in enumerate(seq):
            while len(hull)>1:
                a,b = hull[-2:]
                if (seq[b]-seq[a])*(i-b) > (y-seq[b])*(b-a):
                    break
                hull.pop()
            hull.append(i)
        up.append(.5*sum((b-a)*((seq[b]-seq[a])/((b-a)*SIG))**M
                          for a,b in zip(hull,hull[1:])))
    return np.array(up)

def losses(l,h):
    rival = np.max(np.where(np.eye(8,dtype=bool),0,h),axis=1)
    return np.maximum(0,1-np.divide(l,rival,out=np.ones_like(l),where=rival>0))

def choose(box,eligible,policy):
    d,shift,l,h = box
    score = dict(nominal=d,translated=shift,lower=l,minimax=-losses(l,h))[policy]
    j = eligible[np.argmax(score[eligible])]
    width = 2*(max(h)-max(l))/(max(h)+max(l))
    risk = losses(l,h)[j]
    return j,width,risk

class Solver:
    def __init__(self,method):
        self.method = method
        self.maps = {}
        self.factorizations = self.mechanical = self.states = self.output = self.checks = 0
        self.bound_s = 0.
        self.B = self.inverse(~CLOSED)
        self.beta = np.sqrt(np.diag(C@self.B@C.T))
        self.output += 8
        if method=='combined':
            self.A = self.inverse(CLOSED)
            self.H = self.B-self.A
            self.gamma = np.sqrt(np.maximum(0,np.diag(C@self.H@C.T)))
            self.output += 8

    def inverse(self,mask):
        key = mask.tobytes()
        if key not in self.maps:
            self.maps[key] = np.linalg.inv(K+PAD*G[mask].T@G[mask])
            self.factorizations += 1
        return self.maps[key]

    def linear(self,f,mask):
        rhs = f-G.T@(PRE*(~mask))
        self.mechanical += 1
        if self.method=='warm':
            self.factorizations += 1
            return np.linalg.solve(K+PAD*G[mask].T@G[mask],rhs)
        return self.inverse(mask)@rhs

    def residual(self,u,f):
        return K@u+G.T@(PRE+PAD*np.minimum(G@u-GAP,0.))-f

    def equilibrium(self,f,mask):
        for k in range(20):
            u = self.linear(f,mask)
            mask = G@u<GAP
            if np.linalg.norm(self.residual(u,f)) <= P['tolerance_N']:
                return u,mask
        raise RuntimeError('Active set iteration failed')

    def bounds(self,u,f):
        start = perf_counter()
        self.checks += 1
        raw = u@C.T+OFFSET
        r = u@K.T+(PRE+PAD*np.minimum(u@G.T-GAP,0.))@G-f
        b = r@self.B.T
        self.states += len(f)
        e = np.sqrt(np.maximum(0,(b*r).sum(1)))[:,None]*self.beta
        x = raw-.5*b@C.T
        guard = P['guard_MPa']
        def repeat(z):
            return np.concatenate([z,z[:1]],axis=0)
        def evaluate(z,eps):
            return np.array([single(v,w) for v,w in zip(repeat(z).T,repeat(eps).T)]).T
        d,l,h = evaluate(raw,e+guard)
        shift,l2,h2 = evaluate(x,.5*e+guard)
        l,h = np.maximum(l,l2),np.minimum(h,h2)
        if self.method in ('time','combined'):
            if self.method=='combined':
                a = r@self.A.T
                self.states += len(f)
                x = raw-.5*(a+b)@C.T
                delta = .5*np.sqrt(np.maximum(0,((b-a)*r).sum(1)))[:,None]*self.gamma+guard
                _,l3,h3 = evaluate(x,delta)
                l,h = np.maximum(l,l3),np.minimum(h,h3)
            else:
                delta = .5*e+guard
            lo,hi = repeat(x-delta),repeat(x+delta)
            lb = np.array([demand(project(a,b)) for a,b in zip(lo.T,hi.T)])
            l,h = np.maximum(l,lb),np.minimum(h,envelope(lo,hi))
        self.bound_s += perf_counter()-start
        return d,shift,l,h

    def solve(self,f,visit=None):
        u = np.empty_like(f)
        order = []
        if self.method in ('warm','cache'):
            mask = CLOSED
            for t,load in enumerate(f):
                u[t],mask = self.equilibrium(load,mask)
            queries = len(f)
        else:
            for t,load in enumerate(f):
                trial = self.linear(load,CLOSED)
                u[t] = self.linear(load,G@trial<GAP)
            r = np.array([self.residual(x,y) for x,y in zip(u,f)])
            failed = np.linalg.norm(r,axis=1)>P['tolerance_N']
            if self.method=='residual':
                for t in np.flatnonzero(failed):
                    u[t],_ = self.equilibrium(f[t],G@u[t]<GAP)
                queries = int(failed.sum())
            else:
                rho = (r@self.B.T*r).sum(1)
                self.states += len(f)
                order = [k for k in np.argsort(-rho,kind='stable') if failed[k]]
                queries = 0
        for q in range(len(order)+1):
            if q:
                t = order[q-1]
                u[t],_ = self.equilibrium(f[t],G@u[t]<GAP)
                queries += 1
            box = self.bounds(u,f)
            j,w,risk = choose(box,ALL,'nominal')
            if visit is not None:
                visit(q,box,u)
            elif w<=P['width'] and risk<=P['loss']:
                break
        assert w<=P['width'] and risk<=P['loss']
        return dict(queries=queries,checks=self.checks,site=j+1,width=w,risk=risk,
                    factorizations=self.factorizations,mechanical=self.mechanical,
                    residual_actions=self.states,observation_actions=self.output,
                    bound_s=self.bound_s)

def reference(f):

    S = np.linalg.solve(K,G.T)
    compliance = G@S
    disp = np.linalg.solve(K,f.T).T
    filled = np.zeros(len(f),dtype=bool)
    solution = np.empty_like(f)
    for k in range(256):
        active = ((k>>ALL)&1).astype(bool)
        h = np.diag(active*PAD)
        q = disp@G.T - (PRE*(~active))@compliance
        y = np.linalg.solve(np.eye(8)+compliance@h,q.T).T
        valid = ((y-GAP)*(2*active-1)<=1.e-12).all(1)
        if valid.any():
            candidate = disp[valid]-(y[valid]@h+PRE*(~active))@S.T
            solution[valid] = candidate
            filled[valid] = True
    assert filled.all()
    sigma = solution@C.T+OFFSET
    return solution,np.array([demand(s) for s in np.r_[sigma,sigma[:1]].T])

def compare(meta,method,f,ref,truth):
    options = [(a,k) for a in ACCESS for k in ('nominal','translated','lower','minimax')]
    initial,first,last = {},{},{}
    def record(q,box,u):
        d,shift,l,h = box
        assert np.all((l<=truth+1.e-12*(1+truth)) & (h>=truth-1.e-12*(1+truth)))
        for key in options:
            access,choice = key
            site,width,risk = choose(box,ACCESS[access],choice)
            loss = 1.-truth[site]/max(truth)
            assert loss<=risk+1.e-9
            z = dict(queries=q,site=site+1,width=width,risk=risk,loss=loss)
            if width<=P['width'] and key not in initial:
                initial[key] = z
            if width<=P['width'] and risk<=P['loss'] and key not in first:
                first[key] = z
            last[key] = z
    handler = Solver(method)
    handler.solve(f,record)
    for key in options:
        a,k = key
        end = first.get(key,last[key])
        best = 1.-max(truth[ACCESS[a]])/max(truth)
        assert (best<=P['loss'])==(key in first)
        yield dict(**meta,method=method,access=a,policy=k,
                   best_possible_loss=best,accepted=int(key in first),
                   **{'width_'+x:y for x,y in initial[key].items()},**end)

def write(out,name,rows):
    with (out/(name+'.csv')).open('w',newline='',encoding='utf-8') as h:
        table = csv.DictWriter(h,fieldnames=list(rows[0]))
        table.writeheader()
        table.writerows(rows)

def run(out,repeat,memory):
    out.mkdir(exist_ok=True,parents=True)
    cases = []
    raw,selector,timers,resources = [],[],[],[]
    for n,level,a in product(P['samples'],P['amplitude_kN'],P['angle_deg']):
        f = loads(n,level,a)
        ref,truth = reference(f)
        meta = dict(samples=n,amplitude_kN=level,angle_deg=a)
        sets = np.unique(ref@G.T<GAP,axis=0)
        res = ref@K.T+(PRE+PAD*np.minimum(ref@G.T-GAP,0.))@G-f
        assert np.max(np.linalg.norm(res,axis=1)) < P['tolerance_N']
        raw.append(dict(**meta,sets=len(sets),min_closed=min(sets.sum(1)),
                        min_stress_MPa=(ref@C.T+OFFSET).min(),site=1+truth.argmax(),
                        **{f'D{i+1}':d for i,d in enumerate(truth)}))
        for method in ('base','time','combined'):
            selector.extend(compare(meta,method,f,ref,truth))
        cases.append((meta,f,truth))
    write(out,'reference',raw)
    write(out,'selection',selector)
    for method in METHODS:
        Solver(method).solve(cases[0][1])
    for rep in range(repeat):
        for path,(meta,f,truth) in enumerate(cases):
            start = (rep+path)%len(METHODS)
            for method in METHODS[start:]+METHODS[:start]:
                t = perf_counter()
                result = Solver(method).solve(f)
                total = perf_counter()-t
                loss = 1.-truth[result['site']-1]/max(truth)
                assert loss <= result['risk']+1.e-9
                if rep==0:
                    resources.append(dict(**meta,method=method,loss=loss,
                                          **{k:v for k,v in result.items() if k!='bound_s'}))
                timers.append(dict(repeat=rep+1,**meta,method=method,
                                   seconds=total,bound_s=result['bound_s']))
    write(out,'cost',resources)
    write(out,'timing',timers)
    if memory:
        for entry in resources:
            f = loads(entry['samples'],entry['amplitude_kN'],entry['angle_deg'])
            tracemalloc.start()
            Solver(entry['method']).solve(f)
            _,peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            entry['traced_peak_bytes'] = peak
        write(out,'cost',resources)
    for method in METHODS:
        rows = [r for r in resources if r['method']==method]
        duration = [sum(r['seconds'] for r in timers if r['method']==method and r['repeat']==i+1)
                    for i in range(repeat)]
        print(method, {k:sum(r[k] for r in rows) for k in
                       ('queries','mechanical','residual_actions','factorizations','checks')},
              'median seconds',round(np.median(duration),6))

if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=ROOT/'computed')
    parser.add_argument('--repeats',type=int,default=P['repeats'])
    parser.add_argument('--skip-memory',action='store_true')
    args = parser.parse_args()
    run(args.out,args.repeats,not args.skip_memory)
