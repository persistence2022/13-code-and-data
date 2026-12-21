from pathlib import Path
import argparse
import sys

sys.dont_write_bytecode = True
from replay_temporal import HERE, bench, ring, np, histories, interpolated, frozen

METHODS = ('baseline', 'midpoint', 'secant_lower', 'secant_temporal')


def stop(interval, index, reference):
    tol = 1.e-14*(1+reference)
    lo, hi = (x.reshape(-1, len(reference)) for x in interval)
    bench.require((lo <= hi).all() and (lo <= reference+tol).all()
                  and (hi >= reference-tol).all(), 'Invalid site interval')
    width, _, risk = ring.decisions(interval, index)
    loss = 1-reference[index]/reference.max()
    bench.require((loss <= risk+1.e-11).all(), 'Invalid loss bound')
    k = int(np.flatnonzero((width <= .10) & (risk <= .05))[0])
    return k, index[k]+1, width[k], risk[k], loss[k]


def compare(family, name, q, pred, archive):
    exact, _ = ring.solve(q)
    stress = ring.C@exact.T+ring.S0[:, None]
    reference = ring.rain(stress, np.zeros_like(stress))[0]
    midpoint = .5*(np.linalg.inv(ring.K)+np.linalg.inv(ring.K+np.diag(ring.k)))
    for policy in ('interpolated', 'frozen'):
        saved = archive[name, policy]
        order = [int(x)-1 for x in saved['order'].split()]
        if policy == 'interpolated':
            states = list(interpolated(pred, exact, order))
        else:
            states, ids = frozen(pred, q, exact)
            bench.require(ids == order, name)
        u = np.asarray(states)
        bench.require(len(u) == int(saved['checks']) and family == saved['family'], name)
        d, _, _, bounds = ring.bounds(u, q)
        sites = d.reshape(-1, len(reference)).argmax(1)
        lower, upper = bounds['add_both']
        baseline = stop((lower, upper), sites, reference)[0]
        bench.require(baseline == int(saved['baseline']), name)
        r = u@ring.K.T+ring.k*np.minimum(u-ring.g, 0)-(q@ring.B.T-ring.p)
        mask = np.linalg.norm(r, axis=-1) > 1.e-7
        v = u.copy()
        v[mask] -= r[mask]@midpoint.T
        updated = ring.bounds(v, q)[3]['add_both']
        result = stop(ring.intersect((lower, upper), updated), sites, reference)
        k, site, width, risk, loss = result
        bench.require(k <= baseline, name)
        yield dict(family=family, path=name, predictor=policy, baseline=baseline,
                   midpoint=k, secant_lower=int(saved['secant_lower']),
                   secant_temporal=int(saved['secant_temporal']), midpoint_site=site,
                   midpoint_W=width, midpoint_risk=risk, midpoint_loss=loss,
                   updates_32=int(mask[:k+1, :-1].sum()), updates_33=int(mask[:k+1].sum()))


def execute(out):
    out.mkdir(exist_ok=True, parents=True)
    archive = {(x['path'], x['predictor']): x for x in bench.records(HERE/'fixed_paths.csv')}
    results = []
    for family, name, q, pred in histories():
        results.extend(compare(family, name, q, pred, archive))
        if len(results) % 48 == 0:
            print('Histories', len(results)//2, flush=True)
    bench.require(len(archive) == len(results) == 576, 'Unexpected number of histories')
    bench.save(out, 'update_paths.csv', results)
    totals = []
    for policy in ('interpolated', 'frozen'):
        for family in ('principal', 'additional', 'all'):
            rows = [r for r in results if r['predictor'] == policy and
                    (family == 'all' or r['family'] == family)]
            totals.append(dict(predictor=policy, family=family, paths=len(rows),
                               **{m: sum(r[m] for r in rows) for m in METHODS},
                               updates_32=sum(r['updates_32'] for r in rows),
                               updates_33=sum(r['updates_33'] for r in rows),
                               max_midpoint_loss=max(r['midpoint_loss'] for r in rows),
                               midpoint_before_baseline=sum(r['midpoint'] < r['baseline'] for r in rows),
                               midpoint_before_temporal=sum(r['midpoint'] < r['secant_temporal'] for r in rows),
                               midpoint_tied_temporal=sum(r['midpoint'] == r['secant_temporal'] for r in rows),
                               midpoint_after_temporal=sum(r['midpoint'] > r['secant_temporal'] for r in rows)))
    bench.save(out, 'update_totals.csv', totals)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=HERE/'recomputed')
    execute(parser.parse_args().out)
