from pathlib import Path
from time import perf_counter
import argparse
import sys

sys.dont_write_bytecode = True
import adaptive_temporal as adaptive
from intervals import HERE, ring, bench, np

METHODS = ('direct', 'cached', 'ordered_rival', 'midpoint', 'secant_temporal')


def two_centres(C, S0, beta, u, v, eta):
    s = C@u.T+S0[:, None]
    e = beta[:, None]*eta[None, :]
    d, lo, hi = bench.rain(s, e+ring.guard, ring.sig, True, False)
    x = s-.5*(C@v.T)
    _, a, b = bench.rain(x, .5*e+ring.guard, ring.sig, True, True)
    return d, s, np.maximum(lo, a), np.minimum(hi, b)


def midpoint_path(A, beta, q, base, matrix, work):
    K, k, g, p, B, C, S0 = A
    rhs = q@B.T-p
    chosen = []
    u = base
    corrections = np.zeros_like(u)
    for _ in range(33):
        r = u@K.T+k*np.minimum(u-g, 0)-rhs
        v = np.linalg.solve(K, r.T).T
        eta = np.sqrt((r*v).sum(1))
        d, s, lo, hi = two_centres(C, S0, beta, u, v, eta)
        site = int(d.argmax())
        work['checks'] += 1
        use = np.linalg.norm(r, axis=1) > 1.e-7
        n = int(use.sum())
        if n:
            work['update_checks'] += 1
            work['updates_33'] += n
            work['updates_32'] += n-int(use[-1])
            y = u.copy()
            y[use] -= r[use]@matrix.T
            z = y[use]
            r1 = z@K.T+k*np.minimum(z-g, 0)-rhs[use]
            v[use] = np.linalg.solve(K, r1.T).T
            eta1 = eta.copy()
            eta1[use] = np.sqrt((r1*v[use]).sum(1))
            _, _, a, b = two_centres(C, S0, beta, y, v, eta1)
            lo, hi = np.maximum(lo, a), np.minimum(hi, b)
        l, h = lo.max(), hi.max()
        width = 2*(h-l)/(h+l) if h > 0 else 0.
        rival = hi.copy()
        rival[site] = 0.
        bound = max(0., 1-lo[site]/rival.max()) if rival.max() > 0 else 0.
        if width <= .10 and bound <= .05:
            return chosen, site, width, bound, lo, hi
        bench.require(len(chosen) < 32, 'No acceptance at full budget')
        i = bench.choose(s, lo, hi, eta, beta, ring.sig, chosen)
        chosen.append(i)
        corrections[i] = bench.equilibrium(A, q[i:i+1], work)[0]-base[i]
        ids = np.sort(chosen)
        u = base+np.column_stack([np.interp(np.arange(33), ids, z, period=32)
                                  for z in corrections[ids].T])


def midpoint_batch(cases):
    work = dict(**bench.counters(), updates_32=0, updates_33=0, update_checks=0)
    outcomes = []
    for A, beta, model, paths in cases:
        K, k = A[:2]
        matrix = .5*(np.linalg.inv(K)+np.linalg.inv(K+np.diag(k)))
        for name, q in paths:
            decisions = midpoint_path(A, beta, q, model(q), matrix, work)
            outcomes.append((name, decisions))
    return work, outcomes


def workload(method, work, nops):
    for key in ('envelopes', 'updates_32', 'updates_33', 'update_checks'):
        work.setdefault(key, 0)
    checks, updates = work['checks'], work['updates_33']
    temporal = method == 'secant_temporal'
    centres = 1 if method in METHODS[:2] else (3 if temporal else 2)
    work.update(certificate_residuals=33*checks+updates, structural_rhs=33*checks+updates,
                explicit_inverses=2*nops if method in METHODS[3:] else 0,
                midpoint_actions=updates, sum_actions=33*checks if temporal else 0,
                difference_actions=33*checks if temporal else 0,
                difference_site_actions=384*nops if temporal else 0,
                rain_histories=384*(checks*centres+2*work['update_checks']),
                ordered_histories=384*(checks*(centres-1)+work['update_checks']),
                projected_histories=384*checks if temporal else 0)
    return work


def summarize(sweeps):
    summary = []
    for method in METHODS:
        runs = [r for r in sweeps if r['method'] == method]
        row = {k: v for k, v in runs[0].items()
               if k not in ('repetition', 'position') and not k.endswith('_s')}
        for k, v in row.items():
            bench.require(all(r[k] == v for r in runs), f'{method} inconsistent {k}')
        for metric in ('online_s', 'total_s'):
            for label, v in zip(('min', 'median', 'max'), bench.stats([r[metric] for r in runs])):
                row[label+'_'+metric] = v
        summary.append(row)
    return summary


def online(out, repeats):
    bench.require(repeats > 0, 'At least one timed repetition is required')
    out.mkdir(exist_ok=True, parents=True)
    data, config, truth, reference = bench.inputs(HERE.parents[1])
    prior = {(x['method'], x['path']): x for x in bench.records(HERE/'online_paths.csv')}
    bench.save(out, 'control_runtime.csv', [bench.runtime()])
    sweeps, paths, sequences = [], [], {}
    for rep in range(repeats+1):
        cases, cost = bench.prepare(data)
        offset = ((rep-1)//2) % len(METHODS) if rep else 0
        order = METHODS[offset:]+METHODS[:offset]
        if rep and rep % 2 == 0:
            order = order[::-1]
        for pos, method in enumerate(order, 1):
            start = perf_counter()
            if method == 'midpoint':
                work, outcomes = midpoint_batch(cases)
            elif method == 'secant_temporal':
                work, outcomes = adaptive.batch(cases)
            else:
                work, outcomes = bench.batch(cases, method, config)
            elapsed = perf_counter()-start
            work = workload(method, work, len(cases))
            checked = adaptive.evaluate(method, outcomes, truth, reference)
            del outcomes
            for row in checked:
                row['queries'] = len(row['adaptive_order'].split())
                key = method, row['path']
                if method != 'midpoint':
                    bench.require(row['adaptive_order'] == prior[key]['adaptive_order']
                                  and row['site'] == int(prior[key]['site']), str(key))
                if not rep:
                    sequences[key] = row['adaptive_order']
                else:
                    bench.require(sequences[key] == row['adaptive_order'], str(key))
            print(rep, method, work['calls'], work['checks'], round(elapsed, 4), flush=True)
            if not rep:
                continue
            if rep == 1:
                paths.extend(checked)
            learns = method in METHODS[2:]
            if learns:
                bench.require(work['calls'] == sum(r['queries'] for r in checked)
                              and work['checks'] == work['calls']+len(checked), method)
            setup = cost['common_s']
            calibration = cost['calibration_s'] if learns else 0.
            fitting = cost['fitting_s'] if learns else 0.
            sweeps.append(dict(repetition=rep, position=pos, method=method, **work,
                               calibration_states=cost['calibration_states'] if learns else 0,
                               calibration_factors=cost['calibration_factors'] if learns else 0,
                               fits=cost['fits'] if learns else 0,
                               max_width=max(row['width'] for row in checked),
                               max_loss_bound=max(row['loss_bound'] for row in checked),
                               max_loss=max(row['observed_loss'] for row in checked),
                               common_s=setup, calibration_s=calibration, fitting_s=fitting,
                               online_s=elapsed, total_s=setup+calibration+fitting+elapsed))
        if rep:
            bench.save(out, 'control_sweeps.csv', sweeps)
            bench.save(out, 'control_paths.csv', paths)
    bench.save(out, 'control_totals.csv', summarize(sweeps))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=HERE/'recomputed')
    parser.add_argument('--repeats', type=int, default=4)
    parser.add_argument('--online', action='store_true', help='Time the five online methods')
    args = parser.parse_args()
    if not args.online:
        parser.error('Specify --online to start the experiment')
    online(args.out, args.repeats)
