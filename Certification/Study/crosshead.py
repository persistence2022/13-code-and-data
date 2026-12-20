from argparse import ArgumentParser
from csv import DictWriter
from itertools import product
from math import isclose, sqrt, tanh, atanh
from pathlib import Path

histories = {
    'Ramp': (0, 100, 200, 350, 500, 650, 800, 950, 1100),
    'Pulse': (0, 200, 500, 800, 1100, 850, 600, 350, 100),
    'TwoPeaks': (0, 200, 500, 750, 300, 600, 1100, 450, 100),
    'Return': (0, 200, 500, 800, 1100, 850, 600, 350, 0)
}
areas = (100., 99.9, 99.5)
powers = (3, 5)
rules = ('width', 'inclusive', 'rival', 'optional')
guard = 1.e-8
sigma = 100.
width_limit = .10
loss_limit = .05


def translation(f):
    return f / 20000 if f <= 200 else (f - 100) / 10000


def equilibrium(f, e):
    c = translation(f)
    p = f * e / 100
    if f == 200:
        return (c - p / 27500, c + p / 13750) if p >= 0 else (c - p / 13750, c + p / 27500)
    d = p / (25000 if f < 200 else 15000)
    return c - d, c + d


def residual(u, f, e):
    r = []
    for i, sign in enumerate((-1, 1)):
        rod = 100 + 10000 * u[i]
        pad = 10000 * min(u[i] - .01, 0)
        coupling = 2500 * (u[i] - u[1-i])
        r.append(rod + pad + coupling - f * (1 + sign * e / 100))
    return r


def reference(f, e):
    solutions = []
    for a, b in product((0, 1), repeat=2):
        ll, rr = 12500 + 10000 * a, 12500 + 10000 * b
        det = ll * rr - 2500**2
        x = f * (1 - e / 100) - 100 + 100 * a
        y = f * (1 + e / 100) - 100 + 100 * b
        u = ((rr*x + 2500*y) / det, (ll*y + 2500*x) / det)
        if all((z - .01) * (2 * k - 1) <= 1.e-14 for z, k in zip(u, (a, b))):
            assert max(map(abs, residual(u, f, e))) < 1.e-9
            solutions.append(u)
    assert solutions
    assert all(max(abs(a-b) for a, b in zip(solutions[0], v)) < 1.e-13 for v in solutions)
    return solutions[0]


def eta(f, e):
    return abs(f*e/100)*sqrt(2/15000)


def stress(u, site, area):
    return (100 + 10000*u[site])/area


def ranges(x, radii):
    resolved = all(abs(x[j] - x[j-1]) > radii[j] + radii[j-1] for j in range(1, len(x)))
    pivots = [0]
    for j in range(1, len(x)-1):
        if (x[j] - x[j-1]) * (x[j+1] - x[j]) < 0:
            pivots.append(j)
    pivots.append(len(x)-1)
    stack = []
    pairs = []
    for t in pivots:
        stack.append(t)
        while len(stack) >= 3:
            a, b, c = stack[-3:]
            first, second = abs(x[a]-x[b]), abs(x[b]-x[c])
            if abs(first - second) <= radii[a] + 2*radii[b] + radii[c]:
                resolved = False
            if first > second:
                break
            if len(stack) == 3:
                pairs.append((a, b, .5))
                stack.pop(0)
            else:
                pairs.append((a, b, 1.))
                del stack[-3:-1]
    pairs.extend((i, j, .5) for i, j in zip(stack, stack[1:]))
    return pairs, resolved


def interval(x, radii, m):
    assert all(a != b for a, b in zip(x, x[1:]))
    pairs, resolved = ranges(x, radii)
    d = 0.
    low = 0.
    high = 0.
    for i, j, w in pairs:
        r, h = abs(x[i]-x[j]), radii[i]+radii[j]
        d += w * (r/sigma)**m
        low += w * (max(0., r-h)/sigma)**m
        high += w * ((r+h)/sigma)**m
    radius = 2*max(radii)/sigma*((len(x)-1)/2)**(1/m)
    if not radius:
        return d, d, d, int(resolved)
    lo, hi = max(0., d**(1/m)-radius)**m, (d**(1/m)+radius)**m
    if resolved:
        lo, hi = max(lo, low), min(hi, high)
    assert 0 <= lo <= hi
    return d, lo, hi, int(resolved)


def checkpoint(forces, e, area, m, corrected):
    u = [corrected.get(f, (translation(f),)*2) for f in forces]
    z = [0. if f in corrected else eta(f, e) for f in forces]
    result = []
    for i, a in enumerate((area, 100.)):
        x = [stress(v, i, a) for v in u]
        beta = (10000/a)/sqrt(12000)
        result.append(interval(x, [beta*h + guard for h in z], m))
    d, l, h, tr = [list(q) for q in zip(*result)]
    w = 2*(max(h)-max(l))/(max(h)+max(l))
    site = int(d[1] > d[0])
    inc = 1 - l[site]/max(h)
    risk = [max(0., 1-l[i]/h[1-i]) if h[1-i] > 0 else 0. for i in (0, 1)]
    pick = site if risk[site] <= loss_limit else int(risk[1] < risk[0])
    assert risk[site] <= inc + 1.e-13
    return dict(d_left=d[0], d_right=d[1], l_left=l[0], u_left=h[0],
                l_right=l[1], u_right=h[1], local_left=tr[0], local_right=tr[1],
                nominal=site+1, width=w, inclusive=inc, rival=risk[site],
                optional_site=pick+1, optional=risk[pick])


def sequence(forces, e, area, m):
    loads = list(dict.fromkeys(forces))
    order = sorted((f for f in loads if eta(f, e) > 0), key=lambda f: -eta(f, e))
    for f in loads:
        r, s = residual((translation(f),)*2, f, e)
        assert isclose(eta(f,e), sqrt((r+s)**2/20000 + (r-s)**2/30000), abs_tol=1.e-13)
    corrected = {}
    rows, stop = [], {}
    for budget in range(len(order)+1):
        if budget:
            q = order[budget-1]
            corrected[q] = equilibrium(q, e)
            assert max(map(abs, residual(corrected[q], q, e))) < 1.e-9
        out = checkpoint(forces, e, area, m, corrected)
        rows.append(dict(budget=budget, last_force_N=order[budget-1] if budget else '', **out))
        if out['width'] <= width_limit:
            for rule in rules:
                if rule not in stop and (rule == 'width' or out[rule] <= loss_limit):
                    stop[rule] = budget
    assert stop['width'] <= stop['optional'] <= stop['rival'] <= stop['inclusive']
    return rows, stop, order


def ramp_limits(area, m):
    ratio = area/100
    kappa = (1-loss_limit)**(1/m)
    slope = 1100/(100*15000*.1)
    lower = (1-kappa*ratio)/(1+kappa*ratio)/slope
    width_ratio = tanh(atanh(width_limit/2)/m)
    slope_radius = 11*sqrt(2/15000)/sqrt(12000)/.1
    upper = (width_ratio - 2*guard*area/1000)/slope_radius
    return lower, upper


def evaluate(h, e, a, m):
    forces = histories[h]
    inputs = dict(history=h, eccentricity_mm=e, left_area_mm2=a, exponent=m)
    rows, stop, order = sequence(forces, e, a, m)
    exact = [reference(f, e) for f in forces]
    assert all(min(v) >= -1.e-14 for v in exact)
    assert all(abs(equilibrium(f, e)[i]-v[i]) < 1.e-13 for f, v in zip(forces, exact) for i in (0, 1))
    truth = []
    for j, area in enumerate((a, 100.)):
        x = [stress(v, j, area) for v in exact]
        truth.append(interval(x, [0.]*len(x), m)[0])
    losses = [1-v/max(truth) for v in truth]
    for row in rows:
        for j, side in enumerate(('left', 'right')):
            assert row['l_'+side] <= truth[j] <= row['u_'+side]
        assert losses[row['nominal']-1] <= row['rival'] + 1.e-12
        assert losses[row['optional_site']-1] <= row['optional'] + 1.e-12
    r = dict(**inputs, reference_left=truth[0], reference_right=truth[1],
             governing=int(truth[1] > truth[0])+1,
             load_order_N=' '.join(map(str, order)), distinct_loads=len(set(forces)))
    for test in rules:
        budget = stop[test]
        cp = rows[budget]
        j = cp['optional_site'] if test == 'optional' else cp['nominal']
        bound = cp['rival'] if test == 'width' else cp[test]
        actual = losses[j-1]
        if test != 'width':
            assert actual <= loss_limit + 1.e-12
        r.update({test+'_queries':budget, test+'_extra':budget-stop['width'],
                  test+'_site':j, test+'_width':cp['width'], test+'_bound':bound,
                  test+'_loss':actual, test+'_slack':bound-actual,
                  test+'_changed':int(j != rows[stop['width']]['nominal'])})
    r['optional_reassigned'] = int(r['optional_site'] != rows[stop['optional']]['nominal'])
    r['width_violation'] = int(r['width_loss'] > loss_limit)
    if h == 'Ramp':
        low, high = ramp_limits(a, m)
        assert (r['width_queries']==0) == (abs(e)<=high)
        assert (r['width_queries']==0 and r['width_violation']==1) == (low<e<=high)
    return r, [dict(**inputs, **row) for row in rows]


def summarize(h, a, m, rows):
    s = dict(history=h, left_area_mm2=a, exponent=m, cases=len(rows),
             optional_reassigned=sum(r['optional_reassigned'] for r in rows))
    for rule in rules:
        s[rule+'_queries'] = sum(r[rule+'_queries'] for r in rows)
        s[rule+'_extra'] = sum(r[rule+'_extra'] for r in rows)
        s[rule+'_delays'] = sum(r[rule+'_extra'] > 0 for r in rows)
        s[rule+'_safe_delays'] = sum(r[rule+'_extra'] > 0 and not r['width_violation'] for r in rows)
        s[rule+'_violations'] = sum(r[rule+'_loss'] > loss_limit for r in rows)
        s[rule+'_worst_loss'] = max(r[rule+'_loss'] for r in rows)
        s[rule+'_changed'] = sum(r[rule+'_changed'] for r in rows)
    return s


def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    cli = ArgumentParser()
    cli.add_argument('--out', type=Path, default=Path(__file__).resolve().parent/'recomputed')
    out = cli.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    cases, budgets = [], []
    for h, a, m, i in product(histories, areas, powers, range(-20, 21)):
        r, steps = evaluate(h, i/10, a, m)
        cases.append(r)
        budgets.extend(steps)
    summary = []
    for h, a, m in product(('all', *histories), ('all', *areas), ('all', *powers)):
        subset = [r for r in cases if (h=='all' or h==r['history']) and
                  (a=='all' or a==r['left_area_mm2']) and (m=='all' or m==r['exponent'])]
        summary.append(summarize(h, a, m, subset))
    thresholds = []
    for a, m in product(areas, powers):
        low, high = ramp_limits(a, m)
        thresholds.append(dict(left_area_mm2=a, exponent=m, loss_lower_open_mm=low,
                               width_upper_closed_mm=high, violations=sum(low<i/10<=high for i in range(-20, 21))))
    assert len(cases)==984
    write(out/'crosshead_cases.csv', cases)
    write(out/'crosshead_budgets.csv', budgets)
    write(out/'crosshead_summary.csv', summary)
    write(out/'crosshead_thresholds.csv', thresholds)


if __name__ == '__main__':
    main()