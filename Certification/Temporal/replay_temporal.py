from pathlib import Path
import argparse
import sys

sys.dont_write_bytecode = True
from intervals import (HERE, RING, ring, site_choice, bench, np, paired,
                       tighten, sector_matrices, sector)

def histories():
    for i, (name, q, pred) in enumerate(ring.study()):
        yield 'principal', name, q, pred
        if i % 12 != 11:
            continue
        gi = i//12
        t = np.array(ring.groups[gi]['training_Q'])
        y, _ = ring.solve(t)
        for amp, phase, q in site_choice.fixed_grid():
            pred = ring.predict(q, t, y, bench.RIDGE[gi])
            yield 'additional', f'N{gi+1}_A{amp}_F{phase}', q, pred

def interpolated(pred, exact, ids):
    yield pred
    for k in range(1, len(ids)+1):
        ix = np.sort(ids[:k])
        yield pred+np.column_stack([np.interp(np.arange(33), ix, z, period=32)
                                    for z in (exact[ix]-pred[ix]).T])

def frozen(pred, q, exact):
    active = ring.k*(pred[:-1] < ring.g)
    rhs = q[:-1]@ring.B.T-ring.p
    y = np.linalg.solve(ring.K+active[:, :, None]*np.eye(8),
                        (rhs+active*ring.g)[:, :, None])[:, :, 0]
    r = y@ring.K.T+ring.k*np.minimum(y-ring.g, 0)-rhs
    rho = np.einsum('ij,ij->i', r, np.linalg.solve(ring.K, r.T).T)
    ids = [i for i in np.argsort(-rho, kind='stable') if np.linalg.norm(r[i]) > 1.e-7]
    states = [np.vstack((y, y[0]))]
    for i in ids:
        y[i] = exact[i]
        states.append(np.vstack((y, y[0])))
    return states, ids

def replay(family, name, q, pred, record):
    exact, _ = ring.solve(q)
    truth = ring.C@exact.T+ring.S0[:, None]
    ref = ring.rain(truth, np.zeros_like(truth))[0]
    assert abs(ref.max()-float(record['peak'])) < 1.e-11
    order = [int(x)-1 for x in record['queries'].split()]
    fixed = (list(interpolated(pred, exact, order)), order)
    hold = frozen(pred, q, exact)
    for policy, (states, ids) in [('interpolated', fixed), ('frozen', hold)]:
        u = np.asarray(states)
        d, eta, s, variants = ring.bounds(u, q)
        index = d.reshape(-1, len(ref)).argmax(1)
        L, H = variants['add_both']
        row = dict(family=family, path=name, predictor=policy,
                   contact_sets=record['contact_sets'], checks=len(u),
                   order=' '.join(str(i+1) for i in ids))

        def measure(method, lo, hi):
            lower, upper = [v.reshape(-1, len(ref)) for v in (lo, hi)]
            assert (lower <= ref+1.e-14*(1+ref)).all()
            assert (upper >= ref-1.e-14*(1+ref)).all()
            w, _, risk = ring.decisions((lo, hi), index)
            b = int(np.flatnonzero((w <= .1) & (risk <= .05))[0])
            c = int(np.flatnonzero(w <= .1)[0])
            loss = 1-ref[index]/ref.max()
            assert (loss <= risk+1.e-11).all()
            row[method] = b
            row[method+'_width'] = c
            row[method+'_width_loss'] = loss[c]
            row[method+'_site'] = index[b]+1
            row[method+'_loss'] = loss[b]
            row[method+'_W'] = w[b]
            row[method+'_risk'] = risk[b]

        measure('baseline', L, H)
        if policy == 'interpolated':
            assert row['baseline'] == int(record['rival_count'])
            assert row['baseline_width'] == int(record['width_count'])
        r = u@ring.K.T+ring.k*np.minimum(u-ring.g, 0)-(q@ring.B.T-ring.p)
        x0 = s-.5*(np.linalg.solve(ring.K, r.reshape(-1, 8).T).T.reshape(r.shape)
                   @ring.C.T).swapaxes(-1, -2).reshape(s.shape)
        e0 = .5*(eta[:, None, :]*ring.beta[None, :, None]).reshape(s.shape)+ring.guard
        x1, e1 = sector(s, r, ring.C, sector_matrices(ring.K, ring.k, ring.C))
        assert (np.abs(x1-x0)+e1 <= e0+1.e-10).all()
        for label, x, e in [('translated', x0, e0), ('secant', x1, e1)]:
            shape = (-1, len(ref), 33)
            assert (np.abs(x.reshape(shape)-truth) <= e.reshape(shape)+1.e-11).all()
            _, _, local, ordered, ranges, _ = ring.single(x, e)
            lo, hi = ring.intersect((L, H), ring.intersect(local, ordered))
            if label == 'secant':
                measure(label, lo, hi)
            lower, upper, floor, mask, bound = tighten(x, e, lo, hi, index, len(ref))
            pair = paired(ranges, e)
            assert (bound <= pair[mask]+1.e-14*(1+pair[mask])).all()
            measure(label+'_lower', lower, hi)
            measure(label+'_paired', lower, np.minimum(hi, pair))
            measure(label+'_temporal', lower, upper)
            row[label+'_envelopes'] = int(mask.sum())
        yield row

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=HERE/'recomputed')
    out = parser.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    records = {r['path']: r for r in bench.records(RING/'selection_paths.csv')}
    results = []
    for family, name, q, pred in histories():
        results.extend(replay(family, name, q, pred, records[name]))
        if len(results) % 24 == 0:
            print('Histories', len(results)//2, flush=True)
    assert len(results) == 576
    bench.save(out, 'fixed_paths.csv', results)
    totals = []
    for policy in ('interpolated', 'frozen'):
        for family in ('principal', 'additional', 'all'):
            rows = [r for r in results if r['predictor'] == policy and
                    (family == 'all' or r['family'] == family)]
            for method in ('baseline', 'translated_lower', 'translated_paired',
                           'translated_temporal', 'secant', 'secant_lower',
                           'secant_paired', 'secant_temporal'):
                b = np.array([r[method] for r in rows])
                old = np.array([r['baseline'] for r in rows])
                assert (b <= old).all()
                totals.append(dict(predictor=policy, family=family, method=method,
                                   paths=len(rows), checks=sum(r['checks'] for r in rows),
                                   width_queries=sum(r[method+'_width'] for r in rows),
                                   queries=b.sum(), earlier=(b < old).sum(), same=(b == old).sum(),
                                   max_width_loss=max(r[method+'_width_loss'] for r in rows),
                                   max_joint_loss=max(r[method+'_loss'] for r in rows)))
    bench.save(out, 'fixed_totals.csv', totals)

if __name__ == '__main__':
    main()
