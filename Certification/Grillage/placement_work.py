import argparse
from collections import Counter
from itertools import product
from pathlib import Path
from time import perf_counter

import grillage as g
import modes as m
import numpy as np


ROOT = Path(__file__).resolve().parent
FAMILIES = tuple(product(m.PAIRS, m.SHAPES))
METHODS = ("base", "project", "secant", "secant_project", "time", "combined",
           "one", "midpoint", "cache")
MAIN = tuple(range(0, 401, 5))
EXTRA = (294, 296)
TARGETS = (m.TARGET, 0.96)
GUARD = g.P["guard_MPa"]
TOL = g.P["tolerance_N"]


class ActiveSet(g.Solver):
    def __init__(self):
        self.method = "cache"
        self.maps = {}
        self.factorizations = self.mechanical = 0


def local(x, radius):
    intervals = [g.single(v, e)[1:] for v, e in zip(m.repeat(x).T, m.repeat(radius).T)]
    return np.array(intervals).T


def intersect(pair, other):
    return np.maximum(pair[0], other[0]), np.minimum(pair[1], other[1])


def two_centres(raw, r, b, beta):
    e = np.sqrt(np.maximum(0., (r*b).sum(1)))[:, None]*beta
    x = raw - 0.5*b@g.C.T
    radius = 0.5*e + GUARD
    return intersect(local(raw, e+GUARD), local(x, radius)), x, radius


def calculation(f, method, extra, band=None):
    n = len(f)
    cost = Counter(records=1, states=n, linear_solves=0, inverses=0,
                   equilibrium_states=0, residuals=0, inverse_actions=0,
                   output_actions=0, updates=0, local_histories=0,
                   projections=0, envelopes=0, direct_histories=0)
    if method == "cache":
        op = ActiveSet()
        mask = g.CLOSED
        u = np.empty_like(f)
        for t, load in enumerate(f):
            u[t], mask = op.equilibrium(load, mask)
        d = np.array([g.demand(v) for v in m.repeat(u@g.C.T+g.OFFSET).T])
        cost.update(equilibrium_states=n, linear_solves=op.mechanical,
                    inverses=op.factorizations, residuals=op.mechanical,
                    direct_histories=len(d))
        return (d, d), cost
    secant = method in ("secant", "secant_project", "combined")
    op = g.Solver("combined" if secant else "base")
    u = np.empty_like(f)
    for t, load in enumerate(f):
        trial = op.linear(load, g.CLOSED)
        u[t] = op.linear(load, g.G@trial < g.GAP)
    raw = u@g.C.T + g.OFFSET
    r = m.residual(u, f)
    b = r@op.B.T
    interval, x, radius = two_centres(raw, r, b, op.beta)
    cost.update(residuals=n, inverse_actions=n, output_actions=op.output, local_histories=16)
    if secant:
        a = r@op.A.T
        x = raw - 0.5*(a+b)@g.C.T
        e = np.sqrt(np.maximum(0., (r*(b-a)).sum(1)))[:, None]*op.gamma
        radius = 0.5*e + GUARD
        interval = intersect(interval, local(x, radius))
        cost.update(inverse_actions=n, local_histories=8)
    if method in ("project", "secant_project", "time", "combined"):
        lo, hi = m.repeat(x-radius), m.repeat(x+radius)
        if band is not None:
            band.extend((lo, hi))
        projected = np.array([g.demand(g.project(v, w)) for v, w in zip(lo.T, hi.T)])
        interval = np.maximum(interval[0], projected), interval[1]
        cost.update(projections=8)
        if method in ("time", "combined"):
            interval = interval[0], np.minimum(interval[1], g.envelope(lo, hi))
            cost.update(envelopes=8)
    if extra and method in ("one", "midpoint"):
        failed = np.flatnonzero(np.linalg.norm(r, axis=1) > TOL)
        if len(failed):
            if method == "midpoint":
                changed = failed
                a = r[changed]@op.inverse(g.CLOSED).T
                u[changed] -= 0.5*(a+b[changed])
                cost.update(updates=len(changed), inverse_actions=len(changed))
            else:
                i = failed[np.argmax((r[failed]*b[failed]).sum(1))]
                changed = np.array([i])
                u[i], _ = op.equilibrium(f[i], g.G@u[i] < g.GAP)
                cost.update(equilibrium_states=1, residuals=op.mechanical-2*n)
            raw[changed] = u[changed]@g.C.T + g.OFFSET
            r[changed] = m.residual(u[changed], f[changed])
            b[changed] = r[changed]@op.B.T
            interval = intersect(interval, two_centres(raw, r, b, op.beta)[0])
            cost.update(residuals=len(changed), inverse_actions=len(changed),
                        local_histories=16)
    cost.update(linear_solves=op.mechanical, inverses=op.factorizations)
    return interval, cost


def retention(interval):
    lo, hi = interval
    low = 1.0-g.losses(lo, hi)
    high = np.minimum(1.0, hi/lo.max()) if lo.max() > 0 else np.ones_like(hi)
    return np.stack((low, high))


def minimum(values, target):
    allowed = (values >= target) @ (1 << g.ALL)
    passes = np.all((m.MASKS[:, None] & allowed[None, :]) != 0, axis=1)
    if not passes.any():
        return None, ()
    size = int(m.SIZE[passes].min())
    return size, tuple(int(x) for x in m.MASKS[passes & (m.SIZE == size)])


def decide(records, target):
    low, high = np.stack(records, axis=1)
    a, candidates = minimum(high, target)
    b, sufficient = minimum(low, target)
    unique = int(a == b and len(candidates) == 1)
    return a, b, unique, candidates, sufficient


def sweep(family, method, capture=None):
    (n, first, second), shape = family
    cost = Counter()

    def solve(key):
        kind, samples, scale, angle, k = key
        f = (g.loads(samples, scale, angle) if kind == "original"
             else m.force(samples, scale, angle, kind, k/1000))
        interval, work = calculation(f, method, kind != "original")
        if capture is not None:
            capture(key, interval, work, f)
        if k in MAIN:
            cost.update(work)
        return retention(interval)

    common = [solve(("original", size, scale, angle, 0)) for size, scale, angle in
              product(g.P["samples"], g.P["amplitude_kN"], g.P["angle_deg"])]
    decisions = {}
    grid = MAIN
    if capture is not None and family == ((129, 0, 180), "quadratic"):
        grid = sorted(MAIN+EXTRA)
    for k in grid:
        added = [solve((shape, n, 24, angle, k)) for angle in (first, second)]
        for threshold in (TARGETS if capture is not None else TARGETS[:1]):
            decisions[k, threshold] = decide(common+added, threshold)
    return decisions, cost


def reference(f):
    u, d = g.reference(f)
    stress = u@g.C.T + g.OFFSET
    assert np.max(np.linalg.norm(m.residual(u, f), axis=1)) < TOL
    assert stress.min() > 0 and d.max() > 0
    np.testing.assert_allclose(d, [m.recount(s) for s in m.repeat(stress).T],
                               rtol=1e-9, atol=1e-14)
    return d


def family_labels(family):
    (samples, first, second), shape = family
    return dict(shape=shape, samples=samples, angle_a=first, angle_b=second)


def collect(out):
    sites, references, results, costs = {}, {}, {}, {}
    scans, summaries, work_rows = [], [], []
    for family in FAMILIES:
        (n, first, second), shape = family
        meta = family_labels(family)
        for method in METHODS:
            def capture(key, interval, work, f):
                if key not in references:
                    references[key] = reference(f)
                    kind, samples, scale, angle, k = key
                    grid = "common" if kind == "original" else "main" if k in MAIN else "extra"
                    sites[key] = [dict(shape=kind, grid=grid, samples=samples, amplitude_kN=scale,
                                       angle_deg=angle, c=k/1000, rod=i+1, demand=d)
                                  for i, d in enumerate(references[key])]
                truth = references[key]
                l, h = interval
                lower, upper = retention(interval)
                assert np.all(l <= h)
                assert np.all(l <= truth + 1e-11) and np.all(truth <= h + 1e-11)
                assert np.all(lower <= truth/truth.max() + 1e-9)
                assert np.all(truth/truth.max() <= upper + 1e-9)
                for i, row in enumerate(sites[key]):
                    if method == "midpoint":
                        row["updates"] = work["updates"]
                    if method == "one":
                        row["queries"] = work["equilibrium_states"]
                    row[method+"_L"] = l[i]
                    row[method+"_U"] = h[i]
                    row[method+"_lower"] = lower[i]
                    row[method+"_upper"] = upper[i]

            results[family, method], costs[family, method] = sweep(family, method, capture)
            work_rows.append(dict(**meta, method=method, **costs[family, method]))
        for k, target in results[family, "base"]:
            records = [d/d.max() for key, d in references.items() if key[0] == "original"]
            for angle in (first, second):
                d = references[shape, n, 24, angle, k]
                records.append(d/d.max())
            assert len(records) == 26
            exact, optimal = minimum(np.stack(records), target)
            for method in METHODS:
                a, b, unique, possible, sure = results[family, method][k, target]
                assert a <= exact and (b is None or exact <= b)
                if unique:
                    assert possible == optimal == sure
                if method == "cache":
                    assert a == b == exact and possible == optimal == sure
                scans.append(dict(**meta, grid="main" if k in MAIN else "extra", c=k/1000,
                                  target=target, method=method, minimum=exact, rods=m.rods(optimal),
                                  min_possible=a, min_sufficient=b, unique=unique,
                                  possible=m.rods(possible), sufficient=m.rods(sure)))
        for target, method in product(TARGETS, METHODS):
            grid = [results[family, method][k, target] for k in MAIN]
            summaries.append(dict(**meta, target=target, method=method, points=len(grid),
                                  count_identified=sum(r[0] == r[1] for r in grid),
                                  unique_identified=sum(r[2] for r in grid)))
    g.write(out, "placement_bounds", [row for records in sites.values() for row in records])
    g.write(out, "placement_decisions", scans)
    g.write(out, "placement_totals", summaries)
    g.write(out, "placement_cost", work_rows)
    return results, costs


def run(out, repeats):
    out.mkdir(exist_ok=True, parents=True)
    results, costs = collect(out)
    times = []
    for i in range(repeats):
        families = FAMILIES[i % len(FAMILIES):] + FAMILIES[:i % len(FAMILIES)]
        for j, family in enumerate(families):
            offset = (i*2+j) % len(METHODS)
            for method in METHODS[offset:]+METHODS[:offset]:
                start = perf_counter()
                decisions, work = sweep(family, method)
                elapsed = perf_counter()-start
                assert work == costs[family, method]
                assert decisions == {key: results[family, method][key] for key in decisions}
                times.append(dict(repeat=i+1, **family_labels(family), method=method, seconds=elapsed))
    if times:
        g.write(out, "placement_times", times)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Placement decisions and costs for redistributed grillage loads.")
    parser.add_argument("--out", type=Path, default=ROOT/"computed_placement")
    parser.add_argument("--repeats", type=int, default=g.P["repeats"])
    args = parser.parse_args()
    run(args.out, args.repeats)

