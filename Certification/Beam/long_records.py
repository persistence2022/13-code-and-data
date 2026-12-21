import argparse
import csv
import os
import platform
import sys
from pathlib import Path
from time import perf_counter

for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[key] = '1'
sys.dont_write_bytecode = True
import numpy as np
import two_beams as model

ROOT = Path(__file__).resolve().parent
K, G, C = model.K, model.G, model.C
M, SIG, GUARD = model.M, model.SREF, model.GUARD
WIDTH, LOSS = .10, .05
METHODS = ('warm', 'shifted', 'ordered', 'projection', 'secant_projection', 'temporal')


def bounds(x, e, ordered):
    n = len(x)
    jumps = np.diff(x, axis=0)
    certain = (abs(jumps) > e[1:] + e[:-1]).all(0)
    turning = np.ones_like(x, dtype=bool)
    turning[1:-1] = jumps[1:] * jumps[:-1] < 0.
    turns = np.nonzero(turning.T)
    indices = np.split(turns[1], np.cumsum(turning.sum(0))[:-1])
    weights = e ** M
    root = (2 ** (M - 1) * (weights[1:-1].sum(0) + .5 * (weights[0] + weights[-1]))) ** (1/M) / SIG
    margin = 2 * e.max(0) / SIG
    result = np.empty((len(C), 3))
    repeats = (jumps == 0.).any(0)
    for j, (s, radius, ids) in enumerate(zip(x.T, e.T, indices)):
        stable = certain[j]
        if repeats[j]:
            ix = np.r_[0, 1 + np.flatnonzero(jumps[:, j])]
            diff = np.diff(s[ix])
            ids = ix[np.r_[0, 1 + np.flatnonzero(diff[1:] * diff[:-1] < 0.), len(ix)-1]]
        stack = []
        value = sl = sh = ol = oh = 0.
        v = margin[j]
        used = 0
        pairs = []
        for k in ids:
            stack.append(k)
            while len(stack) >= 3:
                a, b, c = stack[-3:]
                y, z = abs(s[a]-s[b]), abs(s[b]-s[c])
                if stable and abs(y-z) <= radius[a] + 2*radius[b] + radius[c]:
                    stable = False
                if y > z:
                    break
                if len(stack) == 3:
                    pairs.append((a, b, 1))
                    stack.pop(0)
                else:
                    pairs.append((a, b, 2))
                    del stack[-3:-1]
        pairs.extend((a, b, 1) for a, b in zip(stack, stack[1:]))
        for a, b, mul in pairs:
            r = abs(s[a]-s[b]) / SIG
            value += mul * r ** M
            if stable:
                h = (radius[a] + radius[b]) / SIG
                sl += mul * max(0., r-h) ** M
                sh += mul * (r+h) ** M
            if ordered:
                used += mul
                ol += mul * max(0., r-v) ** M
                oh += mul * (r+v) ** M
        value *= .5
        p = value ** (1/M)
        low = max(0., p-root[j]) ** M
        high = (p+root[j]) ** M
        if stable:
            low = max(low, .5*sl)
            high = min(high, .5*sh)
        if ordered:
            low = max(low, .5*ol)
            high = min(high, .5*(oh + (n-1-used)*v**M))
        result[j] = value, low, high
    return result.T


def project(lo, hi):
    y = np.empty_like(lo)
    z = hi[-1]
    for i in range(len(lo)-2, -1, -1):
        z = np.minimum(np.maximum(z, lo[i]), hi[i])
    y[0] = z
    for i in range(1, len(lo)):
        y[i] = np.minimum(np.maximum(y[i-1], lo[i]), hi[i])
    return y


def envelope(lo, hi):
    n = len(lo)
    pos = np.full(n, -np.inf)
    neg, best = pos.copy(), pos.copy()
    best[0], pos[0], neg[0] = 0., hi[0], -lo[0]
    for t in range(1, n):
        l, h = lo[t], hi[t]
        left = np.maximum(pos[:t]-l, neg[:t]+l)
        right = np.maximum(pos[:t]-h, neg[:t]+h)
        k = slice(1, t+1)
        best[k] = np.maximum(best[k], np.maximum(left, right))
        pos[k] = np.maximum(pos[k], np.maximum(left+l, right+h))
        neg[k] = np.maximum(neg[k], np.maximum(left-l, right-h))
        pos[0] = max(pos[0], h)
        neg[0] = max(neg[0], -l)
    seq = np.maximum.accumulate(best)
    hull = []
    for i, value in enumerate(seq):
        while len(hull) > 1:
            a, b = hull[-2:]
            if (seq[b]-seq[a])*(i-b) > (value-seq[b])*(b-a):
                break
            hull.pop()
        hull.append(i)
    return .5*sum((b-a)*((seq[b]-seq[a])/((b-a)*SIG))**M for a, b in zip(hull, hull[1:]))


def turning_box(lo, hi):
    up, down = lo[1:] > hi[:-1], hi[1:] < lo[:-1]
    keep = np.ones(len(lo), dtype=bool)
    keep[1:-1] = ~((up[1:] & up[:-1]) | (down[1:] & down[:-1]))
    return lo[keep], hi[keep]


def decision(j, low, high):
    bottom, top = max(low), max(high)
    rival = max(np.max(high[:j], initial=0.), np.max(high[j+1:], initial=0.))
    width = 2 * (top-bottom) / (top+bottom) if top > 0. else 0.
    risk = max(0., 1.-low[j]/rival) if rival > 0. else 0.
    return width, risk


def pass_joint(j, low, high):
    width, risk = decision(j, low, high)
    return width <= WIDTH and risk <= LOSS


class Run:
    def __init__(self, method, f, reference=None):
        self.method, self.f, self.reference = method, f, reference
        self.ordered = method not in ('warm', 'shifted')
        self.secant = method in ('secant_projection', 'temporal')
        self.cache = {}
        self.mechanical = set()
        self.rhs = self.structural = self.secant_actions = 0
        self.anchors = self.corrections = self.checks = 0
        self.envelopes = self.dp_samples = self.excluded = self.rejected = 0
        self.minimum = self.maximum = self.envelope_error = 0.
        self.check_time = 0.
        self.free = self.inverse(~model.FULL)
        self.beta = np.sqrt(np.maximum(np.sum((C @ self.free)*C, axis=1), 0.))
        if self.secant:
            self.closed = self.inverse(model.FULL)
            self.gamma = np.sqrt(np.maximum(np.sum((C @ (self.free-self.closed))*C, axis=1), 0.))
        self.raw = np.empty((len(f), len(C)))
        self.shift = np.empty_like(self.raw)
        self.radius = np.empty_like(self.raw)
        if self.secant:
            self.mid = np.empty_like(self.raw)
            self.sec_radius = np.empty_like(self.raw)

    def inverse(self, mask):
        key = mask.tobytes()
        if key not in self.cache:
            g = G[mask]
            self.cache[key] = np.linalg.inv(K + model.KC*g.T@g)
        return self.cache[key]

    def solve(self, i, mask, frozen=False):
        f = self.f[i]
        for _ in range(40):
            self.rhs += 1
            self.mechanical.add(mask.tobytes())
            u = self.inverse(mask) @ f
            if frozen or np.linalg.norm(model.residual(u, f)) <= model.TOL:
                return u
            mask = G @ u < 0.
        raise RuntimeError('The contact iteration did not converge.')

    def update(self, ids):
        start = perf_counter()
        u, f = self.u[ids], self.f[ids]
        r = model.residual(u, f)
        b = r @ self.free.T
        self.structural += len(ids)
        norm = np.sqrt(np.maximum(np.sum(r*b, axis=1), 0.))
        self.raw[ids] = u @ C.T
        self.shift[ids] = self.raw[ids] - .5*b @ C.T
        self.radius[ids] = norm[:, None]*self.beta
        if self.secant:
            a = r @ self.closed.T
            self.secant_actions += len(ids)
            self.mid[ids] = self.raw[ids] - .5*(a+b) @ C.T
            eta = np.sqrt(np.maximum(np.sum((b-a)*r, axis=1), 0.))
            self.sec_radius[ids] = .5*eta[:, None]*self.gamma + GUARD
        self.check_time += perf_counter()-start
        return r, norm

    def temporal_upper(self, j, low, high, centre_demand, left, right):
        if pass_joint(j, low, high):
            return
        if not pass_joint(j, low, np.minimum(centre_demand, high)):
            self.excluded += 1
            return
        threshold = max(low) * (2+WIDTH)/(2-WIDTH)
        targets = np.full(len(C), min(threshold, low[j]/(1-LOSS)))
        targets[j] = threshold
        for k in np.argsort(targets-high, kind='stable'):
            if high[k] < targets[k] * (1.-1.e-13):
                break
            lower, upper = turning_box(left[:, k], right[:, k])
            value = envelope(lower, upper)
            self.envelopes += 1
            self.dp_samples += len(lower)
            if self.reference is not None:
                full = envelope(left[:, k], right[:, k])
                error = abs(full-value)/(1+full)
                self.envelope_error = max(self.envelope_error, error)
                assert error < 1.e-10
            high[k] = min(high[k], value)
            if high[k] > targets[k] * (1.+1.e-13):
                self.rejected += 1
                break
            if pass_joint(j, low, high):
                break

    def evaluate(self):
        start = perf_counter()
        self.checks += 1
        x, e = self.shift, .5*self.radius+GUARD
        d, low, high = bounds(x, e, self.ordered)
        j = int(d.argmax())
        centres = [(x, e)]
        if self.ordered:
            centres.append((self.raw, self.radius+GUARD))
        if self.secant:
            centres.append((self.mid, self.sec_radius))
        for x, e in centres[1:]:
            centre_demand, other_low, other_high = bounds(x, e, True)
            low = np.maximum(low, other_low)
            high = np.minimum(high, other_high)
        if self.method in ('projection', 'secant_projection', 'temporal'):
            x, e = centres[-1] if self.secant else centres[0]
            left, right = x-e, x+e
            y = project(left, right)
            floor = model.counts(y, np.zeros_like(y))[0]
            low = np.maximum(low, floor)
            if self.method == 'temporal':
                self.temporal_upper(j, low, high, centre_demand, left, right)
        self.check_time += perf_counter()-start
        if self.reference is not None:
            sr, dr = self.reference
            for x, e in centres:
                self.minimum = max(self.minimum, np.max(abs(x-sr)-e))
            self.maximum = max(self.maximum, np.max(np.maximum(low-dr, dr-high))/max(dr))
            assert self.minimum < 1.e-8 and self.maximum < 1.e-10
            assert np.all(low <= high + 1.e-10*max(dr))
        self.j, self.d, self.low, self.high = j, d, low, high
        return pass_joint(j, low, high)

    def run(self):
        n = len(self.f)
        self.u = u = np.empty_like(self.f)
        if self.method == 'warm':
            for i in range(n):
                u[i] = self.solve(i, G @ u[i-1] < 0. if i else model.FULL)
            self.update(np.arange(n))
            self.queries = n
            if not self.evaluate():
                raise RuntimeError('The direct decision failed.')
            return
        anchors = np.arange(0, n, 16)
        self.anchors = len(anchors)
        for i in anchors:
            u[i] = self.solve(i, model.FULL)
        interp = np.column_stack([np.interp(np.arange(n), anchors, v) for v in u[anchors].T])
        for i in range(n):
            if i % 16:
                u[i] = self.solve(i, G @ interp[i] < 0., True)
        r, norm = self.update(np.arange(n))
        ids = np.flatnonzero(np.linalg.norm(r, axis=1) > model.TOL)
        order = ids[np.argsort(-norm[ids], kind='stable')]
        assert not np.any(order % 16 == 0)
        budgets = set(range(0, len(order)+1, 8)) | set(range(max(0, len(order)-8), len(order)+1))
        for b in sorted(budgets):
            new = order[self.corrections:b]
            for i in new:
                u[i] = self.solve(i, G @ u[i] < 0.)
            if len(new):
                self.update(new)
            self.corrections = b
            self.queries = self.anchors + b
            if self.evaluate():
                return
        raise RuntimeError('No checkpoint was accepted.')

    def metrics(self, truth):
        width, risk = decision(self.j, self.low, self.high)
        loss = max(0., 1.-truth[self.j]/max(truth))
        assert loss <= risk + 1.e-10
        return dict(anchors=self.anchors, corrections=self.corrections, queries=self.queries,
                    rhs=self.rhs, mechanical_matrices=len(self.mechanical), matrices=len(self.cache),
                    structural_actions=self.structural, secant_actions=self.secant_actions,
                    observation_actions=len(C)*(1+int(self.secant)), checks=self.checks,
                    excluded=self.excluded, rejected=self.rejected, envelopes=self.envelopes,
                    dp_samples=self.dp_samples, site=self.j+1, truth_site=truth.argmax()+1,
                    lower=max(self.low), upper=max(self.high), truth=max(truth),
                    width=width, risk=risk, loss=loss, nominal=max(self.d),
                    nominal_error=abs(max(self.d)/max(truth)-1.),
                    stress_excess_MPa=self.minimum, demand_excess=self.maximum,
                    envelope_difference=self.envelope_error)


COUNT_COLUMNS = ('anchors', 'corrections', 'queries', 'rhs', 'mechanical_matrices', 'matrices',
                 'structural_actions', 'secant_actions', 'observation_actions', 'checks', 'excluded',
                 'rejected', 'envelopes', 'dp_samples')
MAX_COLUMNS = ('width', 'risk', 'loss', 'nominal_error', 'stress_excess_MPa', 'demand_excess',
               'envelope_difference')


def write(out, name, rows):
    with (out / ('long_' + name + '.csv')).open('w', encoding='utf-8', newline='') as handle:
        table = csv.DictWriter(handle, fieldnames=list(rows[0]))
        table.writeheader()
        table.writerows(rows)


def validate(inputs):
    with Path(model.__file__).with_name('beam_stops.csv').open(encoding='utf-8') as handle:
        stops = {(int(r['samples']), int(r['phase_deg'])): int(r['rival_corrections'])
                 for r in csv.DictReader(handle) if r['method'] == 'shifted_weighted_trace'}
    paths, totals = [], []
    for n, forces in inputs.items():
        for i, f in enumerate(forces):
            sr = model.direct(f, False)[0] @ C.T
            dr = model.counts(sr, np.zeros_like(sr))[0]
            for method in METHODS:
                runner = Run(method, f, (sr, dr))
                runner.run()
                metrics = runner.metrics(dr)
                if method == 'shifted':
                    assert runner.corrections == stops[n, 45*i]
                paths.append(dict(samples=n, phase_deg=45*i, method=method, **metrics))
        for method in METHODS:
            picked = [r for r in paths if r['samples'] == n and r['method'] == method]
            counts = {k: sum(r[k] for r in picked) for k in COUNT_COLUMNS}
            maxima = {'max_'+k: max(r[k] for r in picked) for k in MAX_COLUMNS}
            totals.append(dict(samples=n, method=method, **counts, **maxima))
    return paths, totals


def measure(inputs, paths, repeats):
    records, summary = [], []
    expected = {(r['samples'], r['phase_deg'], r['method']): r for r in paths}
    for index in range(repeats):
        shift = index//2 % len(METHODS)
        order = METHODS[shift:] + METHODS[:shift]
        if index % 2:
            order = order[::-1]
        for position, method in enumerate(order):
            for n, forces in inputs.items():
                batch = []
                start = perf_counter()
                for f in forces:
                    runner = Run(method, f)
                    runner.run()
                    batch.append(runner)
                elapsed = perf_counter()-start
                for i, run in enumerate(batch):
                    ref = expected[n, 45*i, method]
                    assert run.queries == ref['queries'] and run.rhs == ref['rhs']
                    assert run.j + 1 == ref['site'] and run.envelopes == ref['envelopes']
                    assert np.allclose(decision(run.j, run.low, run.high), [ref['width'], ref['risk']],
                                       rtol=1.e-10, atol=1.e-12)
                records.append(dict(samples=n, method=method, sweep=index+1, position=position+1,
                                    total_s=elapsed, bounds_s=sum(run.check_time for run in batch)))
                del batch, runner, run
    for n in inputs:
        for method in METHODS:
            picked = [r for r in records if r['samples'] == n and r['method'] == method]
            times = [r['total_s'] for r in picked]
            summary.append(dict(samples=n, method=method, sweeps=repeats,
                                minimum_s=min(times), median_s=np.median(times), maximum_s=max(times),
                                median_bounds_s=np.median([r['bounds_s'] for r in picked])))
    return records, summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=ROOT/'recomputed')
    parser.add_argument('--repeats', type=int, default=4)
    args = parser.parse_args()
    if not __debug__ or args.repeats < 0:
        raise ValueError('Enable assertions and specify a nonnegative repetition count.')
    inputs = {n: [model.loads(n, i*np.pi/4) for i in range(8)] for n in (257, 1025)}
    args.out.mkdir(parents=True, exist_ok=True)
    paths, totals = validate(inputs)
    write(args.out, 'paths', paths)
    write(args.out, 'counts', totals)
    if args.repeats:
        records, summary = measure(inputs, paths, args.repeats)
        write(args.out, 'sweeps', records)
        write(args.out, 'timing', summary)
        write(args.out, 'runtime', [dict(python=platform.python_version(), numpy=np.__version__,
                                         os=platform.system(), cpu=platform.processor(), blas_threads=1)])


if __name__ == '__main__':
    main()
