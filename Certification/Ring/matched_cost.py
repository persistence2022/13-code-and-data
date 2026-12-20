from pathlib import Path
from time import perf_counter
import argparse
import csv
import ctypes
import json
import os
import platform
import sys
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[key] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent
METHODS = ('direct', 'compressed', 'cached', 'local', 'combined_inclusive', 'combined_rival',
           'ordered_inclusive', 'ordered_rival')
RIDGE = (.01, 1., .01, .01, .01, 1.)
EXPECTED = (2304, 582, 89, 1474, 1239, 1225, 1235, 1219)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def runtime():
    details = getattr(np.__config__, 'CONFIG', {}).get('Build Dependencies', {}).get('blas', {})
    threads = 'not probed'
    if sys.platform == 'win32' and details.get('name') == 'scipy-openblas':
        for dll in (Path(np.__file__).parent.parent/'numpy.libs').glob('*openblas*.dll'):
            lib = ctypes.CDLL(str(dll))
            for name in ('scipy_openblas_get_num_threads64_', 'scipy_openblas_get_num_threads'):
                if hasattr(lib, name):
                    threads = getattr(lib, name)()
                    require(threads == 1, 'A single BLAS thread is required')
                    break
    return dict(system=platform.system(), release=platform.release(), version=platform.version(),
                machine=platform.machine(), python=platform.python_version(), numpy=np.__version__,
                blas=details.get('name'), blas_version=details.get('version'),
                requested_threads=1, verified_blas_threads=threads)


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def records(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def save(out, name, rows):
    with (out/name).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def inputs(root):
    folder = root/'Code_and_Data'
    groups = read(folder/'model_data/decision/study_inputs.json')['groups']
    config = read(folder/'model_data/decision/algorithm.json')
    data = []
    truth = {}
    for group, lam in zip(groups, RIDGE, strict=True):
        op = group['operator']
        paths = [(a['id'], np.asarray(a['Q'])) for a in group['paths']]
        for name, q in paths:
            require(q.shape == (33, 3) and np.array_equal(q[0], q[-1]), name)
            history = read(folder/f'reference_data/decision/histories/{name}.json')
            truth[name] = np.asarray(history['reference_D'])[:, 1]
        data.append(([np.asarray(op[key]) for key in ('K','kc','gap','p','B','C','S0')],
                     np.asarray(group['training_Q']), lam, paths))
    reference = {}
    ring = root/'Certification/Ring'
    for row in records(ring/'online.csv'):
        if row['bounds'] == 'local' and row['priority'] == 'cycle':
            reference['local', row['path']] = row
    for row in records(ring/'ordered_online.csv'):
        prefix = 'combined' if row['method'] == 'combined' else 'ordered'
        reference[prefix+'_'+row['rule'], row['path']] = row
    require(len(truth) == 72 and len(reference) == 360, 'Unexpected reference population')
    return data, config, truth, reference


def equilibrium(A, q, work):
    K, k, g, p, B, C, S0 = A
    rhs = q @ B.T - p
    v = np.zeros_like(rhs)
    it = np.zeros(len(q), int)
    for step in range(1, 12):
        ix = np.flatnonzero(it == 0)
        if not ix.size:
            break
        ac = k*(v[ix] < g)
        v[ix] = np.linalg.solve(K+ac[:,:,None]*np.eye(8), (rhs[ix]+ac*g)[:,:,None])[:,:,0]
        r = v[ix]@K.T+k*np.minimum(v[ix]-g, 0)-rhs[ix]
        it[ix[np.linalg.norm(r, axis=1) < 1.e-7]] = step
    require(it.all(), 'Contact iteration did not converge')
    work['calls'] += len(q)
    work['contact_factors'] += int(it.sum())
    work['largest_iterations'] = max(work['largest_iterations'], int(it.max()))
    return v


def fit(T, Y, lam):
    n = len(T)
    theta = np.arange(8)*np.pi/4
    directions = np.array([np.ones(8), 2*np.sin(theta), -2*np.cos(theta)])
    sector = T@directions/8
    mean, scale = T.mean(0), T.std(0, ddof=1)
    mu, std = sector.mean(0), sector.std(0, ddof=1)
    knots = np.quantile((sector-mu)/std, [.25,.5,.75], axis=0).T

    def features(q):
        linear = np.column_stack([np.ones(len(q)), (q-mean)/scale])
        s = (q@directions/8-mu)/std
        return linear, np.maximum(0., s[:,:,None]-knots).reshape(len(q),24)

    linear, h = features(T)
    norm = np.maximum(h.std(0, ddof=1), 1.e-12)
    h /= norm
    proj = np.eye(n)-linear@np.linalg.pinv(linear)
    R = proj@h
    b = np.linalg.solve(R.T@R+lam*np.eye(24), R.T@proj@Y)
    a = np.linalg.lstsq(linear, Y-h@b, rcond=None)[0]

    def predict(q):
        x, z = features(q)
        return x@a+(z/norm)@b

    return predict


def prepare(data):
    training = counters()
    start = perf_counter()
    beta = [np.sqrt((A[5]*np.linalg.solve(A[0], A[5].T).T).sum(1)) for A, T, lam, paths in data]
    setup = perf_counter()-start
    start = perf_counter()
    Y = [equilibrium(A, T, training) for A, T, lam, paths in data]
    calibration = perf_counter()-start
    start = perf_counter()
    models = [fit(T, y, lam) for (_, T, lam, _), y in zip(data, Y)]
    fitting = perf_counter()-start
    cases = [(A, b, model, paths) for (A, T, lam, paths), b, model in zip(data, beta, models)]
    costs = dict(common_s=setup, calibration_s=calibration, fitting_s=fitting,
                 calibration_states=training['calls'], calibration_factors=training['contact_factors'],
                 fits=len(models))
    return cases, costs


def rain(s, error, sig, weighted, ordered):
    n, t = s.shape
    diff = np.diff(s, axis=1)
    require(not np.any(diff == 0), 'The ring kernel requires unequal neighbouring stresses')
    ok = (np.abs(diff) > error[:,1:]+error[:,:-1]).all(1)
    turn = np.ones_like(s, dtype=bool)
    turn[:,1:-1] = np.signbit(diff[:,1:]) != np.signbit(diff[:,:-1])
    stack = np.zeros((n,t), int)
    h = np.zeros(n, int)
    D = np.zeros(n)
    low = np.zeros(n)
    up = np.zeros(n)
    if ordered:
        ranges = np.zeros((n,t-1))
        used = np.zeros(n,int)

    def add(idx, u, v, wt):
        z = np.abs(s[idx,u]-s[idx,v])/sig
        delta = (error[idx,u]+error[idx,v])/sig
        D[idx] += wt*z**5
        low[idx] += wt*np.maximum(0,z-delta)**5
        up[idx] += wt*(z+delta)**5
        if ordered:
            ranges[idx,used[idx]] = z
            used[idx] += 1
            if np.ndim(wt):
                full = idx[wt==1]
                ranges[full,used[full]] = z[wt==1]
                used[full] += 1

    for j in range(t):
        ix = np.flatnonzero(turn[:,j])
        stack[ix,h[ix]] = j
        h[ix] += 1
        ix = ix[h[ix]>=3]
        while len(ix):
            u,v,w = (stack[ix,h[ix]-d] for d in (3,2,1))
            x = np.abs(s[ix,u]-s[ix,v])
            y = np.abs(s[ix,v]-s[ix,w])
            ok[ix] &= np.abs(x-y) > error[ix,u]+2*error[ix,v]+error[ix,w]
            shut = x<=y
            ix = ix[shut]
            half = h[ix]==3
            add(ix,u[shut],v[shut],np.where(half,.5,1.))
            stack[ix[half],0] = v[shut][half]
            h[ix] -= np.where(half,1,2)
            stack[ix,h[ix]-1] = j
            ix = ix[h[ix]>=3]
    for j in range(1,h.max()):
        ix = np.flatnonzero(h>j)
        add(ix,stack[ix,j-1],stack[ix,j],.5)
    p = D**.2
    if weighted:
        rho = (16*((error[:,1:-1]**5).sum(1)+.5*(error[:,0]**5+error[:,-1]**5)))**.2/sig
    else:
        rho = 2*16**.2*error.max(1)/sig
    lo = np.maximum(np.maximum(0,p-rho)**5, np.where(ok,low,0.))
    hi = np.minimum((p+rho)**5, np.where(ok,up,np.inf))
    if ordered:
        ranges.sort(axis=1)
        r = ranges[:,::-1]
        radius = 2*error.max(1)[:,None]/sig
        lo = np.maximum(lo,.5*(np.maximum(r-radius,0.)**5).sum(1))
        hi = np.minimum(hi,.5*((r+radius)**5).sum(1))
    return D, lo, hi

def pairs(x):
    turns = np.where(np.r_[True,np.diff(np.sign(np.diff(x)))!=0,True])[0]
    stack = []
    for t in turns:
        stack.append(t)
        while len(stack)>=3:
            a,b,c = stack[-3:]
            if abs(x[a]-x[b])>abs(x[b]-x[c]):
                break
            if len(stack)==3:
                yield a,b,.5
                stack.pop(0)
            else:
                yield a,b,1.
                del stack[-3:-1]
    for a,b in zip(stack,stack[1:]):
        yield a,b,.5


def choose(s, lo, hi, eta, beta, sig, selected):
    wt = np.zeros(33)
    for site in np.argsort(-hi,kind='stable')[:4]:
        if hi[site] < lo.max():
            break
        for i,j,weight in pairs(s[site]):
            value = weight*5*(abs(s[site,i]-s[site,j])/sig)**4*beta[site]*(hi[site]-lo[site])/max(hi[site],np.finfo(float).tiny)
            wt[i] += value
            wt[j] += value
    wt[0] += wt[-1]
    wt = wt[:-1]
    wt = wt+.25*(np.roll(wt,1)+np.roll(wt,-1))
    score = eta[:-1].copy()
    if wt.max()>0:
        score *= 1+8*wt/wt.max()
    score[selected] = -np.inf
    return int(score.argmax())


def assess(A, beta, q, base, method, config, work):
    K,k,g,p,B,C,S0 = A
    sig = config['demand_reference_MPa']
    guard = config['numeric_guard_MPa']
    adaptive = method in METHODS[3:]
    combined = method in METHODS[4:]
    ordered = method.startswith('ordered')
    rival = method.endswith('rival')
    selected = []
    U = base
    if adaptive:
        corrections = np.zeros_like(base)
    for step in range(33):
        residual = U@K.T+k*np.minimum(U-g,0)-(q@B.T-p)
        v = np.linalg.solve(K,residual.T).T
        eta = np.sqrt((residual*v).sum(1))
        s = C@U.T+S0[:,None]
        e = beta[:,None]*eta[None,:]
        D,lo,hi = rain(s,e+guard,sig,combined,False)
        work['checks'] += 1
        if combined:
            shifted = s-.5*(C@v.T)
            _,lower,upper = rain(shifted,.5*e+guard,sig,True,ordered)
            lo = np.maximum(lo,lower)
            hi = np.minimum(hi,upper)
        site = int(D.argmax())
        l,u = lo.max(),hi.max()
        width = 2*(u-l)/(u+l) if u>0 else 0.
        competitor = u
        if rival:
            h = hi.copy()
            h[site] = 0.
            competitor = h.max()
        loss = max(0.,1-lo[site]/competitor) if competitor>0 else 0.
        if width<=.1 and loss<=.05:
            return selected,site,width,loss,lo,hi
        require(adaptive and step<32,'No acceptance at full budget')
        i = choose(s,lo,hi,eta,beta,sig,selected)
        selected.append(i)
        corrections[i] = equilibrium(A,q[i:i+1],work)[0]-base[i]
        ids = np.sort(selected)
        U = base+np.column_stack([np.interp(np.arange(33),ids,z,period=32) for z in corrections[ids].T])


def cached(A, q, maps, work):
    K,k,g,p,B,C,S0 = A
    states = []
    for load in q:
        vec = np.r_[load,1.]
        for mask,matrix in maps.items():
            work['map_tests'] += 1
            curr = matrix@vec
            if tuple(curr<g)==mask:
                break
        else:
            work['calls'] += 1
            mask = tuple(g>0)
            for i in range(1,41):
                if mask not in maps:
                    kk = k*np.array(mask)
                    maps[mask] = np.linalg.solve(K+np.diag(kk),np.column_stack((B,kk*g-p)))
                    work['contact_factors'] += 1
                curr = maps[mask]@vec
                if tuple(curr<g)==mask:
                    work['largest_iterations'] = max(work['largest_iterations'], i)
                    break
                mask = tuple(curr<g)
            else:
                raise ArithmeticError('No consistent contact set')
        states.append(curr)
    return np.asarray(states)


def counters():
    return dict(calls=0, contact_factors=0, largest_iterations=0, checks=0, map_tests=0, compression_trials=0)


def batch(cases, method, config):
    work = counters()
    outcomes = []
    for A,beta,model,paths in cases:
        K,k,g,p,B,C,S0 = A
        if method == 'compressed':
            matrix = np.linalg.solve(K+np.diag(k),B)
            work['contact_factors'] += 1
        maps = {}
        for name,q in paths:
            loads = q[:-1]
            if method == 'direct':
                U = equilibrium(A,loads,work)
            elif method == 'compressed':
                U = loads@matrix.T
                work['compression_trials'] += len(loads)
                bad = np.any(U>g,axis=1)
                if bad.any():
                    U[bad] = equilibrium(A,loads[bad],work)
            elif method == 'cached':
                U = cached(A,loads,maps,work)
            else:
                U = model(q)
            if method in METHODS[:3]:
                U = np.vstack([U,U[0]])
            outcomes.append((name,assess(A,beta,q,U,method,config,work)))
    return work, outcomes


def validate(method, results, truth, reference):
    rows = []
    for name,(ids,j,w,b,lo,hi) in results:
        d = truth[name]
        actual = 1-d[j]/d.max()
        missed = np.count_nonzero((lo>d)|(hi<d))
        require(missed == 0 and actual<=b+1.e-10 and w<=.10 and b<=.05,name)
        order = ' '.join(str(i+1) for i in ids)
        if method in METHODS[3:]:
            ref = reference[method,name]
            require(len(ids)==int(ref['queries']) and j+1==int(ref['site']),f'{method} {name}: stop')
            require(order==ref['order'],f'{method} {name}: order {order} expected {ref["order"]}')
        rows.append(dict(method=method,path=name,site=j+1,width=w,loss_bound=b,observed_loss=actual,
                         excluded_sites=missed,adaptive_order=order))
    return rows


def stats(column):
    return (min(column),float(np.median(column)),max(column))


def summarize(rows):
    summary = []
    for method in METHODS:
        selected = [row for row in rows if row['method']==method]
        row = {k:selected[0][k] for k in ('method','calibration_states','fits','calls','checks','contact_factors',
                                        'largest_iterations','compression_trials','map_tests','stress_histories',
                                        'ordered_histories','excluded_sites','max_observed_loss')}
        for metric in ('online_s','total_s'):
            for k,value in zip(('min','median','max'),stats([x[metric] for x in selected])):
                row[k+'_'+metric] = value
        summary.append(row)
    return summary


def paired(rows):
    contrasts = [('combined_inclusive','ordered_inclusive'),('combined_rival','ordered_rival'),
                 ('local','combined_inclusive'),('direct','ordered_rival'),('compressed','ordered_rival')]
    pairs = []
    for repeat in sorted(set(x['repeat'] for x in rows)):
        times = {x['method']:x for x in rows if x['repeat']==repeat}
        for a,b in contrasts:
            pairs.append(dict(repeat=repeat,baseline=a,comparison=b,
                              calls_saved=times[a]['calls']-times[b]['calls'],
                              online_delta_s=times[b]['online_s']-times[a]['online_s'],
                              online_ratio=times[b]['online_s']/times[a]['online_s'],
                              total_ratio=times[b]['total_s']/times[a]['total_s']))
    return pairs


def run():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,default=HERE.parents[1])
    parser.add_argument('--out',type=Path,default=HERE/'timing_results')
    parser.add_argument('--repeats',type=int,default=4)
    args = parser.parse_args()
    require(args.repeats>=1,'At least one repeat is required')
    data,config,truth,reference = inputs(args.root)
    environment = runtime()
    print(environment,flush=True)
    setups,rows,paths = [],[],[]
    for rep in range(args.repeats+1):
        cases,cost = prepare(data)
        if rep:
            setups.append(dict(repeat=rep,**cost))
        offset = (3*((rep-1)//2))%len(METHODS) if rep else 0
        order = METHODS[offset:]+METHODS[:offset]
        if rep and rep%2==0:
            order = order[::-1]
        for position,method in enumerate(order,1):
            start = perf_counter()
            work, outcomes = batch(cases,method,config)
            online = perf_counter()-start
            checks = validate(method,outcomes,truth,reference)
            del outcomes
            require(work['calls']==EXPECTED[METHODS.index(method)],method)
            print(rep,position,method,work['calls'],round(online,5),flush=True)
            if rep==0:
                continue
            if rep==1:
                paths.extend(checks)
            learn = method in METHODS[3:]
            extra = cost['calibration_s']+cost['fitting_s'] if learn else 0.
            rows.append(dict(repeat=rep,position=position,method=method,
                             calibration_states=cost['calibration_states'] if learn else 0,
                             fits=cost['fits'] if learn else 0,**work,
                             stress_histories=work['checks']*384*(2 if method in METHODS[4:] else 1),
                             ordered_histories=work['checks']*384 if method.startswith('ordered') else 0,
                             excluded_sites=sum(x['excluded_sites'] for x in checks),
                             max_observed_loss=max(x['observed_loss'] for x in checks),
                             online_s=online,total_s=online+extra+cost['common_s']))
    args.out.mkdir(exist_ok=True,parents=True)
    for name,table in [('environment',[environment]),('setup',setups),('paths',paths),('sweeps',rows),
                       ('summary',summarize(rows)),('paired',paired(rows))]:
        save(args.out,'cost_'+name+'.csv',table)


if __name__ == '__main__':
    run()
