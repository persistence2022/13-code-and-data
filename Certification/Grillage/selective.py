from pathlib import Path
from itertools import product
from time import perf_counter
import argparse
import placement_work as p
from placement_work import g, m, np

FAMILY = ((129, 0, 180), 'quadratic')
TARGET = 0.95
METHODS = ('secant_project', 'selective', 'combined', 'midpoint', 'cache')


def record(kind, n, scale, angle, k):
    f = g.loads(n, scale, angle) if kind == 'original' else m.force(n, scale, angle, kind, k/1000)
    band = []
    interval, _ = p.calculation(f, 'secant_project', kind != 'original', band)
    return interval, band, angle


def refine(records, k):
    bounds = [p.retention(r[0]) for r in records]
    a, b, unique, possible, sure = initial = p.decide(bounds, TARGET)
    if unique or a != b or len(sure) != 1:
        return initial, []
    alternatives = [x for x in possible if x != sure[0]]
    eligible = []
    for i, interval in enumerate(bounds):
        mask = int((interval[1] >= TARGET) @ (1 << g.ALL))
        hits = {alt & mask for alt in alternatives}
        if len(hits) != 1:
            continue
        bit = hits.pop()
        if bit.bit_count() == 1:
            j = bit.bit_length()-1
            eligible.append((float(interval[1, j]), i, j))
    if not eligible:
        return initial, []
    before, i, j = min(eligible)
    (lo, hi), (l, h), angle = records[i]
    upper = hi.copy()
    upper[j] = min(hi[j], g.envelope(l[:, j:j+1], h[:, j:j+1])[0])
    bounds[i] = p.retention((lo, upper))
    final = p.decide(bounds, TARGET)
    return final, [dict(c=k/1000, record=i+1, angle=angle, rod=j+1,
                        alternatives=m.rods(alternatives), guaranteed=m.rods(sure),
                        before=before, after=bounds[i][1, j], unique=final[2])]


def targeted():
    common = [record('original', n, scale, angle, 0) for n, scale, angle in
              product(g.P['samples'], g.P['amplitude_kN'], g.P['angle_deg'])]
    outcomes, calls = {}, []
    for k in p.MAIN:
        case = common + [record('quadratic', 129, 24, angle, k) for angle in (0, 180)]
        outcomes[k, TARGET], used = refine(case, k)
        calls.extend(used)
    return outcomes, calls


def measure(method):
    start = perf_counter()
    if method == 'selective':
        outcomes, calls = targeted()
        number = len(calls)
    else:
        outcomes, cost = p.sweep(FAMILY, method)
        number = cost['envelopes']
        calls = []
    return outcomes, calls, number, perf_counter()-start


def run(out, repeats):
    out.mkdir(exist_ok=True, parents=True)
    reference = {key: measure(key) for key in METHODS}
    target, calls, _, _ = reference['selective']
    assert target == reference['cache'][0] == reference['combined'][0]
    g.write(out, 'selective_calls', calls)
    timings = []
    for i in range(repeats):
        order = METHODS[i//2:] + METHODS[:i//2]
        for pos, name in enumerate(order[::-1] if i % 2 else order):
            result, used, count, elapsed = measure(name)
            assert (result, used, count) == reference[name][:3]
            timings.append(dict(repeat=i+1, position=pos+1, method=name,
                                unique=sum(x[2] for x in result.values()),
                                envelopes=count, seconds=elapsed))
    if timings:
        g.write(out, 'selective_times', timings)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Single-site refinement for minimum installations')
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parent/'computed_placement')
    parser.add_argument('--repeats', type=int, default=4)
    args = parser.parse_args()
    run(args.out, args.repeats)
