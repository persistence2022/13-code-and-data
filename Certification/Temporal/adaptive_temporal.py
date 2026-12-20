from pathlib import Path
from time import perf_counter
import argparse
import sys

sys.dont_write_bytecode = True
from intervals import HERE, ring, bench, np, tighten, sector_matrices, sector

METHODS = ('direct', 'cached', 'ordered_rival', 'secant_temporal')
NEW = METHODS[-1]

def adaptive(A, beta, q, base, matrices, work):
    K, k, g, p, B, C, S0 = A
    chosen = []
    U = base
    corrections = np.zeros_like(base)
    for _ in range(33):
        residual = U@K.T+k*np.minimum(U-g, 0)-(q@B.T-p)
        v = np.linalg.solve(K, residual.T).T
        eta = np.sqrt((residual*v).sum(1))
        s = C@U.T+S0[:, None]
        e = beta[:, None]*eta[None, :]
        d, lo, hi = bench.rain(s, e+ring.guard, ring.sig, True, False)
        shifted = s-.5*(C@v.T)
        _, a, b = bench.rain(shifted, .5*e+ring.guard, ring.sig, True, True)
        lo, hi = np.maximum(lo, a), np.minimum(hi, b)

        x, radius = sector(s, residual[None, ...], C, matrices)
        _, a, b = bench.rain(x, radius, ring.sig, True, True)
        lo, hi = np.maximum(lo, a), np.minimum(hi, b)
        site = int(d.argmax())
        lo, hi, _, mask, _ = tighten(x, radius, lo, hi, np.array([site]), len(C))
        work['checks'] += 1
        work['envelopes'] += int(mask.sum())
        l, u = lo.max(), hi.max()
        width = 2*(u-l)/(u+l) if u > 0 else 0.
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
        U = base+np.column_stack([np.interp(np.arange(33), ids, z, period=32)
                                  for z in corrections[ids].T])

def batch(cases):
    work = dict(**bench.counters(), envelopes=0)
    outcomes = []
    for A, beta, model, paths in cases:
        matrices = sector_matrices(A[0], A[1], A[5])
        for name, q in paths:
            decisions = adaptive(A, beta, q, model(q), matrices, work)
            outcomes.append((name, decisions))
    return work, outcomes

def evaluate(method, outcomes, truth, reference):
    if method != NEW:
        return bench.validate(method, outcomes, truth, reference)
    rows = []
    for name, (ids, site, w, bound, lo, hi) in outcomes:
        d = truth[name]
        actual = 1-d[site]/d.max()
        missing = int(((lo > d) | (hi < d)).sum())
        bench.require((lo <= hi).all() and missing == 0, name)
        bench.require(actual <= bound+1.e-11 and w <= .10 and bound <= .05, name)
        rows.append(dict(method=method, path=name, site=site+1, width=w,
                         loss_bound=bound, observed_loss=actual, excluded_sites=missing,
                         adaptive_order=' '.join(str(i+1) for i in ids)))
    return rows

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=HERE/'recomputed')
    parser.add_argument('--repeats', type=int, default=4)
    args = parser.parse_args()
    if args.repeats < 1:
        raise ValueError('The experiment requires at least one timed repetition')
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    data, config, truth, reference = bench.inputs(HERE.parents[1])
    bench.save(out, 'runtime.csv', [bench.runtime()])
    sweeps, paths, sequences = [], [], {}
    for rep in range(args.repeats+1):
        cases, cost = bench.prepare(data)
        offset = ((rep-1)//2) % len(METHODS) if rep else 0
        order = METHODS[offset:]+METHODS[:offset]
        if rep and rep % 2 == 0:
            order = order[::-1]
        for pos, method in enumerate(order, 1):
            start = perf_counter()
            if method == NEW:
                work, outcomes = batch(cases)
            else:
                work, outcomes = bench.batch(cases, method, config)
                work['envelopes'] = 0
            elapsed = perf_counter()-start
            checked = evaluate(method, outcomes, truth, reference)
            del outcomes
            for row in checked:
                row['queries'] = len(row['adaptive_order'].split())
                key = method, row['path']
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
            setup = cost['common_s']
            calibration = cost['calibration_s'] if learns else 0.
            fitting = cost['fitting_s'] if learns else 0.
            sweeps.append(dict(repetition=rep, position=pos, method=method, **work,
                               calibration_states=cost['calibration_states'] if learns else 0,
                               max_loss=max(row['observed_loss'] for row in checked),
                               common_s=setup, calibration_s=calibration, fitting_s=fitting,
                               online_s=elapsed, total_s=setup+calibration+fitting+elapsed))
        if rep:
            bench.save(out, 'online_sweeps.csv', sweeps)
            bench.save(out, 'online_paths.csv', paths)
    summary = []
    for method in METHODS:
        runs = [r for r in sweeps if r['method'] == method]
        record = {k: runs[0][k] for k in ('method', 'calls', 'contact_factors', 'checks',
                                          'envelopes', 'max_loss')}
        for metric in ('online_s', 'total_s'):
            for label, value in zip(('min', 'median', 'max'), bench.stats([r[metric] for r in runs])):
                record[label+'_'+metric] = value
        summary.append(record)
    bench.save(out, 'online_totals.csv', summary)

if __name__ == '__main__':
    main()
