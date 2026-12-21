import argparse
from itertools import groupby, product
from pathlib import Path

import grillage as g
import numpy as np


ROOT = Path(__file__).resolve().parent
TARGET = 1.0 - g.P["loss"]
METHODS = ("base", "project", "time", "secant", "combined", "one")
PAIRS = ((129, 0, 180), (33, 90, 270))
SHAPES = ("quadratic", "saddle")
MASKS = np.arange(1, 1 << len(g.ALL))
SIZE = np.array([int(mask).bit_count() for mask in MASKS])


def force(n, scale, angle, shape, c):
    force = g.loads(n, scale, angle)
    x = np.tile(np.linspace(-1, 1, 5), 4)
    y = np.repeat(np.linspace(-1, 1, 4), 5)
    mode = {"quadratic": 2*x*x - 1, "saddle": x*y}[shape]
    t = 2*np.pi*np.arange(n-1)/(n-1)
    increment = c*scale*1000*np.sin(t)[:, None]*mode
    resultants = increment @ np.stack((np.ones_like(x), x, y)).T
    assert np.max(np.abs(resultants)) < 1e-8
    force[:, ::3] += increment
    return force


def repeat(values):
    return np.concatenate((values, values[:1]), axis=0)


def recount(stress):
    points = [value for value, _ in groupby(stress)]
    if len(points) < 2:
        return 0.0
    middle = [b for a, b, c in zip(points, points[1:], points[2:])
              if (b-a)*(c-b) < 0]
    stack = [points[0], *middle, points[-1]]
    ranges = []
    while True:
        first = next((i for i in range(len(stack)-2)
                      if abs(stack[i+1]-stack[i]) <= abs(stack[i+2]-stack[i+1])), None)
        if first is None:
            break
        count = 1 if first == 0 else 2
        ranges.extend([abs(stack[first+1]-stack[first])]*count)
        del stack[first:first+count]
    ranges.extend(abs(x-y) for x, y in zip(stack, stack[1:]))
    return 0.5*sum((d/g.SIG)**g.M for d in ranges)


def residual(u, f):
    support = g.PRE + g.PAD*np.minimum(u@g.G.T - g.GAP, 0.0)
    return u@g.K.T + support@g.G - f


def predictions(f, extra_record):
    solver = g.Solver("base")
    u = np.array([solver.linear(load, g.G@solver.linear(load, g.CLOSED) < g.GAP)
                  for load in f])
    _, _, lo, hi = solver.bounds(u, f)
    boxes = {"base": (lo, hi)}

    raw = u@g.C.T + g.OFFSET
    r = residual(u, f)
    z = r@solver.B.T
    squared = (r*z).sum(axis=1)
    x = raw - 0.5*z@g.C.T
    e = 0.5*np.sqrt(np.maximum(0, squared))[:, None]*solver.beta + g.P["guard_MPa"]
    projected = [g.demand(g.project(a, b)) for a, b in zip(repeat(x-e).T, repeat(x+e).T)]
    boxes["project"] = np.maximum(lo, projected), hi

    temporal = g.Solver("time")
    enhanced = g.Solver("combined")
    for name, model in (("time", temporal), ("combined", enhanced)):
        _, _, left, right = model.bounds(u, f)
        boxes[name] = left, right

    a = r@enhanced.A.T
    x = raw - 0.5*(z+a)@g.C.T
    scale = np.sqrt(np.maximum(0, (r*(z-a)).sum(axis=1)))
    e = 0.5*scale[:, None]*enhanced.gamma + g.P["guard_MPa"]
    _, left, right = np.array([g.single(v, w) for v, w in zip(repeat(x).T, repeat(e).T)]).T
    boxes["secant"] = np.maximum(lo, left), np.minimum(hi, right)

    boxes["one"] = boxes["base"]
    failed = np.linalg.norm(r, axis=1) > g.P["tolerance_N"]
    corrected = 0
    if extra_record and failed.any():
        i = np.argmax(np.where(failed, squared, -np.inf))
        changed = u.copy()
        changed[i], _ = solver.equilibrium(f[i], g.G@u[i] < g.GAP)
        _, _, left, right = solver.bounds(changed, f)
        boxes["one"] = np.maximum(lo, left), np.minimum(hi, right)
        corrected = int(i+1)
    return boxes, int(failed.sum()), corrected


def evaluate(f, extra_record):
    boxes, failed, corrected = predictions(f, extra_record)
    solution, demand = g.reference(f)
    stress = solution@g.C.T + g.OFFSET
    assert np.max(np.linalg.norm(residual(solution, f), axis=1)) < g.P["tolerance_N"]
    assert np.min(stress) > 0 and np.max(demand) > 0
    np.testing.assert_allclose(demand, [recount(s) for s in repeat(stress).T],
                               rtol=1e-9, atol=1e-14)
    true = demand / demand.max()
    sites = {"direct": (true, true)}
    for name, (lo, hi) in boxes.items():
        assert np.all(lo <= hi)
        assert np.all(lo <= demand + 1e-11) and np.all(demand <= hi + 1e-11)
        lower = 1.0 - g.losses(lo, hi)
        upper = np.minimum(1, hi/lo.max()) if lo.max() > 0 else np.ones_like(hi)
        assert np.all(lower <= true + 1e-9) and np.all(true <= upper + 1e-9)
        sites[name] = lower, upper
    contacts = np.unique(solution@g.G.T < g.GAP, axis=0)
    details = dict(contact_sets=len(contacts), unbalanced=failed, corrected_sample=corrected)
    for name, (lo, hi) in boxes.items():
        details[name+"_width"] = 2*(hi.max()-lo.max())/(hi.max()+lo.max())
    return sites, demand, details


def cover(retention):
    eligible = np.sum((retention >= TARGET)*(1 << g.ALL), axis=1)
    passes = np.all((MASKS[:, None] & eligible[None, :]) != 0, axis=1)
    if not passes.any():
        return None, ()
    size = int(SIZE[passes].min())
    return size, tuple(int(v) for v in MASKS[passes & (SIZE == size)])


def installations(records, method):
    lower, upper = zip(*(record[method] for record in records))
    possible, candidates = cover(np.stack(upper))
    sufficient, certified = cover(np.stack(lower))
    assert possible is not None
    assert sufficient is None or possible <= sufficient
    unique = int(possible == sufficient and len(candidates) == 1)
    if unique:
        assert candidates == certified
    return possible, sufficient, unique, candidates, certified


def rods(masks):
    return " | ".join("-".join(str(i+1) for i in g.ALL if (1 << i) & mask)
                      for mask in masks)


def site_details(rows, meta, angle, sites, demand, details):
    for i in g.ALL:
        row = dict(**meta, angle_deg=angle, rod=int(i+1), demand=demand[i],
                   retention=sites["direct"][0][i], **details)
        for method in METHODS:
            lower, upper = sites[method]
            row[method+"_lower"] = lower[i]
            row[method+"_upper"] = upper[i]
        rows.append(row)


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    scan, summaries, individual = [], [], []
    common = []
    for n, scale, angle in product(g.P["samples"], g.P["amplitude_kN"], g.P["angle_deg"]):
        sites, demand, details = evaluate(g.loads(n, scale, angle), False)
        common.append(sites)
        meta = dict(shape="original", grid="common", samples=n, amplitude_kN=scale, c=0.)
        site_details(individual, meta, angle, sites, demand, details)
    assert len(common) == 24

    for (n, first, second), shape in product(PAIRS, SHAPES):
        family = dict(shape=shape, samples=n, angle_a=first, angle_b=second)
        coefficients = list(range(0, 401, 5))
        if shape == "quadratic" and n == 129:
            coefficients += [294, 296]
        sweep = []
        for k in sorted(coefficients):
            grid = "main" if k % 5 == 0 else "extra"
            c = k/1000
            row = dict(**family, grid=grid, c=c)
            records = list(common)
            for key, angle in (("a", first), ("b", second)):
                sites, demand, details = evaluate(force(n, 24, angle, shape, c), True)
                records.append(sites)
                row["retention_"+key] = float(np.max(sites["direct"][0][[1, 5]]))
                meta = dict(shape=shape, grid=grid, samples=n, amplitude_kN=24, c=c)
                site_details(individual, meta, angle, sites, demand, details)
            actual, _, _, optima, _ = installations(records, "direct")
            row.update(minimum=actual, rods=rods(optima))
            for name in METHODS:
                a, b, unique, possible, sure = installations(records, name)
                assert a <= actual and (b is None or actual <= b)
                if unique:
                    assert possible == optima
                row[name+"_min"] = a
                row[name+"_max"] = b
                row[name+"_unique"] = unique
                row[name+"_possible"] = rods(possible)
                row[name+"_sufficient"] = rods(sure)
            scan.append(row)
            if grid == "main":
                sweep.append(row)

        assert len(sweep) == 81
        for name in METHODS:
            count = sum(r[name+"_min"] == r[name+"_max"] for r in sweep)
            unique = sum(r[name+"_unique"] for r in sweep)
            summaries.append(dict(**family, method=name, points=len(sweep),
                                  count_identified=count, unique_identified=unique))

    g.write(out, "mode_scan", scan)
    g.write(out, "mode_sites", individual)
    g.write(out, "mode_summary", summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Instrument placement with self-equilibrated nodal force increments.')
    parser.add_argument("--out", type=Path, default=ROOT/"computed_modes")
    run(parser.parse_args().out)
