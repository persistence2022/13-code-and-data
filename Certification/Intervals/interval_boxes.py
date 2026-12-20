from argparse import ArgumentParser
from csv import DictWriter
from functools import lru_cache
from itertools import accumulate, combinations_with_replacement, groupby, product
from math import fsum
from pathlib import Path

import numpy as np

TOLERANCE = 5.e-9

def ranges(s):

    a = [x for x, _ in groupby(s)]
    if len(a) == 1:
        return (0.,) * (len(s)-1)
    pivots = [a[0]]
    pivots.extend(y for x, y, z in zip(a, a[1:], a[2:]) if (x < y) != (y < z))
    pivots.append(a[-1])
    stack = []
    result = []
    for value in pivots:
        stack.append(value)
        while len(stack) >= 3:
            x, y, z = stack[-3:]
            old = abs(y - x)
            if abs(z - y) < old:
                break
            result.append(old)
            if len(stack) == 3:
                del stack[0]
            else:
                result.append(old)
                del stack[-3:-1]
    result.extend(abs(x-y) for x, y in zip(stack, stack[1:]))
    result.extend([0.] * (len(s)-1-len(result)))
    return tuple(sorted(result, reverse=True))

def cost(r, m=5):
    return 0.5 * fsum(q**m for q in r)

def project(x, interval):
    return min(interval[1], max(x, interval[0]))

def forward(initial, box):
    return tuple(accumulate(box[1:], project, initial=initial))

def minimizer(box):
    x = box[-1][1]
    for interval in box[-2::-1]:
        x = project(x, interval)
    return forward(x, box)

def signals(box):

    lo0, hi0 = box[0]
    near = None
    for lo, hi in box[1:]:
        if hi < lo0 or lo > hi0:
            near = forward(lo0 if hi < lo0 else hi0, box)
            break
    alternating = tuple(bounds[i % 2] for i, bounds in enumerate(box))

    mean = fsum((lo+hi)*0.5 for lo, hi in box)/len(box)
    far = tuple(hi if abs(hi-mean) > abs(lo-mean) else lo for lo, hi in box)
    return near, alternating, far

def concave_slopes(values):

    stack = []
    for x, y in zip(values, values[1:]):
        total, width = y-x, 1
        while stack and stack[-1][0]*width < total*stack[-1][1]:
            dt, dn = stack.pop()
            total += dt
            width += dn
        stack.append((total, width))
    return tuple(v/n for v, n in stack for _ in range(n))

def temporal(box):

    n = len(box)
    negative = -float('inf')
    a = [0.] + [negative]*(n-1)
    pos, neg = [negative]*n, [negative]*n
    for i, (lo, hi) in enumerate(box):
        for k in range(i, 0, -1):
            for z in (lo, hi):
                value = max(pos[k-1]-z, neg[k-1]+z)
                a[k] = max(a[k], value)
                pos[k] = max(pos[k], value+z)
                neg[k] = max(neg[k], value-z)
        pos[0] = max(pos[0], hi)
        neg[0] = max(neg[0], -lo)
    return concave_slopes(list(accumulate(a, max)))

def global_bounds(box, m=5):
    x = tuple((lo+hi)/2 for lo, hi in box)
    e = tuple((hi-lo)/2 for lo, hi in box)
    r = ranges(x)
    d = sorted(e+e[1:-1], reverse=True)
    paired = tuple(v+d[2*i]+d[2*i+1] for i, v in enumerate(r))
    ordered = tuple(v+2*d[0] for v in r)
    radius = (2**(m-2)*fsum(v**m for v in d))**(1/m)
    weighted = (cost(r, m)**(1/m)+radius)**m
    return cost(paired, m), cost(ordered, m), weighted

def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def assess(box, rfun, grid=False):

    length = len(box)
    peak_prefix = [0.] * length
    ceiling = 0.
    for corner in product(*(tuple(dict.fromkeys(pair)) for pair in box)):
        rr = rfun(corner)
        ceiling = max(ceiling, cost(rr))
        for k, v in enumerate(accumulate(rr), start=1):
            peak_prefix[k] = max(peak_prefix[k], v)
    b = temporal(box)
    ref = concave_slopes(peak_prefix)
    assert max(abs(u-v) for u, v in zip(b, ref)) <= 2.e-12*(1+peak_prefix[-1])
    low = cost(rfun(minimizer(box)))
    if grid:
        values = product(*(range(lo, hi+1) for lo, hi in box))
        grid_min = min(cost(rfun(s)) for s in values)
        assert low == grid_min
    nearest, alternating, farthest = signals(box)
    near = None if nearest is None else cost(rfun(nearest))
    alt, far = [cost(rfun(s)) for s in (alternating, farthest)]
    upper = cost(b)
    pair, ordered, weighted = global_bounds(box)
    tol = TOLERANCE
    assert low <= min(alt, far, ceiling)+tol
    assert near is None or low-tol <= near <= ceiling+tol
    assert max(alt, far) <= ceiling+tol
    assert ceiling <= upper+tol <= pair+2*tol
    assert pair <= min(ordered, weighted)+tol
    return dict(minimum=low, nearest=near, alternating=alt, farthest=far,
                maximum=ceiling, temporal=upper, paired=pair, ordered=ordered,
                weighted=weighted)

def summary(n, rows):
    d = dict(n=n, boxes=len(rows), nearest_defined=0, nearest_above=0,
             alternating_below=0, farthest_below=0, both_below=0, temporal_above=0)
    for r in rows:
        peak = r['maximum']
        tol = TOLERANCE
        if r['nearest'] is not None:
            d['nearest_defined'] += 1
            d['nearest_above'] += int(r['nearest'] > r['minimum']+tol)
        d['alternating_below'] += int(r['alternating'] < peak-tol)
        d['farthest_below'] += int(r['farthest'] < peak-tol)
        d['both_below'] += int(max(r['farthest'], r['alternating']) < peak-tol)
        d['temporal_above'] += int(r['temporal'] > peak+tol)
    return d

def discrete(out):
    cache = lru_cache(None)(ranges)
    ints = list(combinations_with_replacement(range(3), 2))
    data = []
    for n in range(2, 7):
        rows = [assess(b, cache, True) for b in product(ints, repeat=n)]
        data.append(summary(n, rows))
    write(out/'integer_boxes.csv', data)

def stress_tests(out):
    rng = np.random.default_rng(137)
    data, allrows, inputs = [], [], []
    for n in range(3, 11):
        lower = rng.normal(size=(120, n))
        upper = lower + rng.uniform(0, 2, size=lower.shape)
        rows = []
        for j, (lo, hi) in enumerate(zip(lower.tolist(), upper.tolist()), 1):
            box = tuple(zip(lo, hi))
            inputs.extend(dict(n=n, case=j, t=i, lower=x, upper=y)
                          for i, (x, y) in enumerate(box, 1))
            rows.append(dict(n=n, case=j, **assess(box, ranges)))
        allrows.extend(rows)
        data.append(summary(n, rows))
    write(out/'sample_intervals.csv', inputs)
    write(out/'sample_demands.csv', allrows)
    write(out/'real_boxes.csv', data)
    result = []
    for key in ('ordered', 'weighted', 'paired', 'temporal'):
        ratios = [r[key]/r['maximum'] for r in allrows]
        result.append(dict(method=key, mean_ratio=fsum(ratios)/len(ratios),
                           median_ratio=float(np.median(ratios)), maximum_ratio=max(ratios)))
    write(out/'enclosure_ratios.csv', result)

def long_blocks(out):
    rng = np.random.default_rng(32817)
    rows = []
    for n in (3, 5, 9, 17, 33, 65, 129):
        x = rng.normal(size=(512, n)).cumsum(1)
        delta = rng.exponential(scale=.12, size=x.shape)
        delta[rng.random(x.shape) < .2] = 0.
        ratios = []
        for l, h in zip((x-delta).tolist(), (x+delta).tolist()):
            box = tuple(zip(l, h))
            lower, upper = cost(ranges(minimizer(box))), cost(temporal(box))
            middle = cost(ranges(tuple((lo+hi)/2 for lo, hi in box)))
            pair, ordered, weighted = global_bounds(box)
            smaller = min(ordered, weighted)
            for a, b in ((lower, middle), (middle, upper), (upper, pair),
                         (pair, smaller)):
                assert a <= b + 1.e-10*(1.+b)
            ratios.append(upper/smaller)
        rows.append(dict(n=n, boxes=len(ratios), median_ratio=float(np.median(ratios))))
    write(out/'length_series.csv', rows)

def main():
    args = ArgumentParser(description=__doc__)
    args.add_argument('--out', type=Path, default=Path(__file__).parent/'recomputed')
    out = args.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    examples = [((0, 2), (0, 1), (3, 4)), ((0, 0), (0, 3), (0, 4))]
    rows = [dict(case=i, **assess(box, ranges, True)) for i, box in enumerate(examples, 1)]
    write(out/'three_samples.csv', rows)
    discrete(out)
    stress_tests(out)
    long_blocks(out)

if __name__ == '__main__':
    main()
