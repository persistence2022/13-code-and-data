import argparse
import csv
import itertools
import json
import os
import platform
from collections import Counter
from pathlib import Path
from time import perf_counter as clock

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def dense(matrix):
    a = np.zeros(matrix["shape"])
    np.add.at(a, (np.array(matrix["row"])-1, np.array(matrix["column"])-1), matrix["value"])
    return a


class Strip:
    def __init__(self, operators, config):
        self.config = config
        self.K, G, self.C = [dense(operators[key]) for key in ("K", "G", "C")]
        self.k = np.array(operators["kc"])
        self.F = np.column_stack([operators["B"], operators["fpre"]])
        c = self.c = G.argmax(axis=1)
        assert self.K.shape == (1169, 1169) and self.C.shape == (95, 1169)
        assert len(c) == 65 and np.array_equal(G, np.eye(len(self.K))[c])
        r = self.r = np.setdiff1d(np.arange(len(self.K)), c)
        Krc = self.K[np.ix_(r, c)]
        block = np.linalg.solve(self.K[np.ix_(r, r)], np.column_stack([Krc, self.F[r]]))
        self.H, self.L = block[:, :len(c)], block[:, len(c):]
        self.A = self.K[np.ix_(c, c)] - Krc.T @ self.H
        self.P = self.F[c] - Krc.T @ self.L
        self.compliance = np.linalg.solve(self.K, np.eye(len(self.K)))
        self.beta = np.sqrt(np.sum((self.C @ self.compliance) * self.C, axis=1))

    def lift(self, v, loads):
        u = np.empty((len(loads), len(self.K)))
        u[:, self.c] = v
        u[:, self.r] = loads @ self.L.T - v @ self.H.T
        return u

    def residual(self, u, loads):
        r = u @ self.K.T - loads @ self.F.T
        r[:, self.c] += self.k * np.minimum(u[:, self.c], 0)
        return r

    def candidate(self, mask, load, cache, counts):
        counts["candidate_evaluations"] += 1
        if cache is not None:
            key = mask.tobytes()
            if key in cache:
                counts["map_hits"] += 1
                return cache[key] @ load
        tangent = self.A.copy()
        tangent.flat[::len(tangent)+1] += mask * self.k
        counts["factorizations"] += 1
        if cache is None:
            counts["rhs_columns"] += 1
            return np.linalg.solve(tangent, self.P @ load)
        counts["rhs_columns"] += 4
        cache[key] = np.linalg.solve(tangent, self.P)
        return cache[key] @ load

    def equilibrium(self, load, mask, cache, counts):
        counts["active_set_calls"] += 1
        for _ in range(80):
            v = self.candidate(mask, load, cache, counts)
            new = v < 0
            if np.array_equal(mask, new):
                return v
            mask = new
        raise RuntimeError("Contact iteration failed to stabilize")

    def solve(self, loads, method, cache, predictor):
        n = len(loads)
        counts = Counter({k: 0 for k in ("active_set_calls", "candidate_evaluations",
                                         "factorizations", "rhs_columns", "map_hits",
                                         "screened_states", "retained_states")})
        v = np.empty((n, len(self.k)))
        trial, deferred = None, None
        if method.startswith("learned_"):
            masks = predictor(loads[:, :3]) < 0
            for i, load in enumerate(loads):
                v[i] = self.candidate(masks[i], load, cache, counts)
            trial = self.lift(v, loads)
            force = np.max(np.abs(self.residual(trial, loads)), axis=1)
            failed = np.flatnonzero(force > self.config["solver_residual_tolerance_N"])
            counts["screened_states"] = n
            counts["retained_states"] = n - len(failed)
            if method == "learned_defer" and len(failed):
                deferred = failed[np.argmin(force[failed])]
                failed = failed[failed != deferred]
            for i in failed:
                v[i] = self.equilibrium(loads[i], v[i] < 0, cache, counts)
        else:
            for i, load in enumerate(loads):
                mask = v[i-1] < 0 if i and method != "cold" else np.zeros(len(self.k), bool)
                v[i] = self.equilibrium(load, mask, cache, counts)
        return self.lift(v, loads), counts, trial, deferred

    def certify(self, u, loads, deferred=None):
        r = self.residual(u, loads)
        imbalance = np.max(np.abs(r))
        solved = np.ones(len(u), bool)
        if deferred is not None:
            solved[deferred] = False
        solved_imbalance = np.max(abs(r[solved]))
        if solved_imbalance > self.config["solver_residual_tolerance_N"]:
            raise ValueError(f"Nodal residual {imbalance:g} N exceeds the tolerance")
        eta = np.sqrt(np.maximum(0, np.sum((r @ self.compliance) * r, axis=1)))
        eps = np.max(eta)*self.beta + self.config["numeric_guard_MPa"]
        s = u @ self.C.T
        s = np.vstack([s, s[0]])
        scale = self.config["demand_reference_MPa"]
        d = np.array([rainflow(x, scale) for x in s.T])
        m = np.array([3, 5])
        radius = 2 * eps[:, None] * (len(u) / 2)**(1 / m) / scale
        root = d**(1 / m)
        lo, hi = np.maximum(root-radius, 0)**m, (root+radius)**m
        i = np.argmax(d, axis=0)
        a, b = self.config["primary_threshold"]

        def metrics():
            lower, upper = lo.max(axis=0), hi.max(axis=0)
            return 2*(upper-lower)/(upper+lower), 1-lo[i, np.arange(2)]/upper

        width, loss = metrics()
        valid = 0
        global_width, global_loss = width[1], loss[1]
        if global_width > a or global_loss > b:
            e = np.r_[eta, eta[0]][:, None]*self.beta + self.config["numeric_guard_MPa"]
            for j in range(len(self.beta)):
                pair = local_bounds(s[:, j], e[:, j], scale, m)
                if pair is not None:
                    valid += 1
                    lo[j] = np.maximum(lo[j], pair[0])
                    hi[j] = np.minimum(hi[j], pair[1])
            if np.any(lo > hi):
                raise ValueError("Empty local certificate")
            width, loss = metrics()
        row = dict(max_residual_N=imbalance, exact_max_residual_N=solved_imbalance,
                   accepted=int(width[1] <= a and loss[1] <= b), valid_local=valid,
                   global_width5=global_width, global_loss5=global_loss, max_stress_radius_MPa=eps.max(),
                   width3=width[0], loss3=loss[0], site3=i[0]+1,
                   width5=width[1], loss5=loss[1], site5=i[1]+1)
        return row, s, d, lo, hi


def local_bounds(s, e, scale, powers):
    l, h = s-e, s+e
    inc, dec = l[1:] > h[:-1], h[1:] < l[:-1]
    if not np.all(inc | dec):
        return None
    turns = [0, *(np.flatnonzero(inc[:-1] != inc[1:])+1), len(s)-1]

    def ranges(i, j):
        return max(0., l[i]-h[j], l[j]-h[i]), max(h[i]-l[j], h[j]-l[i])

    stack, cycles = [], []
    for i in turns:
        stack.append(i)
        while len(stack) >= 3:
            x, y, z = stack[-3:]
            a, b = ranges(x, y)
            c, d = ranges(y, z)
            if a > d:
                break
            if b >= c:
                return None
            if len(stack) == 3:
                cycles.append((.5, a, b))
                del stack[0]
            else:
                cycles.append((1., a, b))
                del stack[-3:-1]
    cycles.extend((.5, *ranges(i, j)) for i, j in zip(stack, stack[1:]))
    return sum(w*(np.array([a, b])[:, None]/scale)**powers for w, a, b in cycles)


def rainflow(x, scale):
    points = [x[0]]
    for y in x[1:]:
        if y != points[-1]:
            points.append(y)
    if len(points) == 1:
        return [0., 0.]
    turns = [points[0]]
    for l, y, r in zip(points, points[1:], points[2:]):
        if (l < y) != (y < r):
            turns.append(y)
    turns.append(points[-1])
    stack, cycles = [], []
    for y in turns:
        stack.append(y)
        while len(stack) >= 3:
            span = abs(stack[-2] - stack[-3])
            if span > abs(stack[-1] - stack[-2]):
                break
            if len(stack) == 3:
                cycles.append((0.5, span/scale))
                del stack[0]
            else:
                cycles.append((1., span/scale))
                del stack[-3:-1]
    cycles.extend((.5, abs(a-b)/scale) for a, b in zip(stack, stack[1:]))
    return [sum(w * v**m for w, v in cycles) for m in (3, 5)]


def hinge(q, y, ridge, quantiles):
    theta = np.arange(8)*np.pi/4
    basis = np.column_stack([np.ones(8), 2*np.sin(theta), -2*np.cos(theta)])/8
    mean, std = q.mean(0), q.std(0, ddof=1)
    sectors = q @ basis.T
    center, spread = sectors.mean(0), sectors.std(0, ddof=1)
    knots = np.quantile((sectors-center)/spread, quantiles, axis=0).T

    def features(x):
        a = np.column_stack((np.ones(len(x)), (x-mean)/std))
        h = np.maximum(((x @ basis.T-center)/spread)[:, :, None]-knots, 0.)
        return a, h.reshape(len(x), -1)

    a, h = features(q)
    scale = np.maximum(h.std(0, ddof=1), 1e-12)
    h /= scale
    inv = np.linalg.pinv(a)
    residual = h - a @ (inv @ h)
    gram = residual.T @ residual + ridge*np.eye(h.shape[1])
    b = np.linalg.solve(gram, residual.T @ (y-a @ (inv @ y)))
    affine = inv @ (y-h @ b)

    def predict(x):
        a, h = features(x)
        return a @ affine + (h / scale) @ b
    return predict


def train(strip):
    cfg = strip.config
    q = np.array(list(itertools.product([-1., 0., 1.], repeat=3)))[:, ::-1]
    q *= cfg["calibration_halfwidth_N"]
    loads = np.column_stack((q, np.ones(len(q))))
    u, counts, _, _ = strip.solve(loads, "cold", None, None)
    error = np.max(abs(strip.residual(u, loads)))
    assert error <= cfg["solver_residual_tolerance_N"]
    scores = {}
    for ridge in cfg["ridge_candidates"]:
        pred = np.zeros_like(u)
        for i in range(len(q)):
            keep = np.arange(len(q)) != i
            model = hinge(q[keep], u[keep], ridge, cfg["hinge_quantiles"])
            pred[i] = model(q[i:i+1])[0]
        scores[ridge] = np.mean(((u-pred)/.01)**2)
    ridge = min(scores, key=scores.get)
    predictor = hinge(q, u[:, strip.c], ridge, cfg["hinge_quantiles"])
    return predictor, dict(ridge=ridge, max_calibration_residual_N=error,
                           calibration_states=len(q), calibration_factorizations=counts["factorizations"])


def measure(strip, histories, method, repeat):
    start = clock()
    setup, predictor = {}, None
    if method.startswith("learned_"):
        predictor, setup = train(strip)
    training = clock()-start if predictor else 0.
    cache = {} if method == "warm_cache" or method.startswith("learned_") else None
    rows = []
    for name, loads, ref, initial in histories:
        t = clock()
        u, counts, guess, deferred = strip.solve(loads, method, cache, predictor)
        elapsed = clock()-t
        t = clock()
        row, s, d, lo, hi = strip.certify(u, loads, deferred)
        cert = clock()-t
        trial_stats = dict(trial_global_width5=row["global_width5"], trial_global_loss5=row["global_loss5"],
                           trial_width5=row["width5"], trial_loss5=row["loss5"], trial_valid_local=row["valid_local"])
        counts["certificates"] = 1
        counts["deferred_accepted"] = 0
        trial_stats["trial_max_residual_N"] = row["max_residual_N"]
        if not row["accepted"] and deferred is not None:
            t = clock()
            i = deferred
            v = strip.equilibrium(loads[i], u[i, strip.c] < 0, cache, counts)
            u[i] = strip.lift(v[None, :], loads[i:i+1])[0]
            elapsed += clock()-t
            t = clock()
            row, s, d, lo, hi = strip.certify(u, loads)
            cert += clock()-t
            counts["certificates"] += 1
        elif deferred is not None:
            counts["deferred_accepted"] = 1
            counts["retained_states"] += 1
        if not row["accepted"]:
            raise ValueError("The fifth-power decision is unresolved")
        expected = np.asarray(ref["D"])
        relative = np.max(abs(d-expected), axis=0)/expected.max(axis=0)
        missed = int(((expected < lo) | (expected > hi)).sum())
        actual_loss = 1-expected[row["site5"]-1, 1]/expected[:, 1].max()
        row.update(realized_loss5=actual_loss, deferred_index=deferred+1 if deferred is not None else "")
        if missed or (np.max(relative) > 1e-7 and not counts["deferred_accepted"]) or actual_loss > row["loss5"]+1e-10:
            raise ValueError(f"Reference disagreement at {name}, {method}")
        row.update(max_abs_U_diff_mm=np.max(abs(u-np.asarray(ref["U"])[:-1])),
                   max_abs_stress_diff_MPa=np.max(abs(s-ref["S"])),
                   peak_normalized_m3_diff=relative[0], peak_normalized_m5_diff=relative[1],
                   reference_exclusions=missed, initial_stress_diff_MPa="")
        if guess is not None:
            ds = np.max(abs(guess @ strip.C.T - initial))
            if ds > 1e-6:
                raise ValueError(f"Learned contact prediction mismatch: {ds} MPa")
            row["initial_stress_diff_MPa"] = ds
        rows.append(dict(repeat=repeat, method=method, history=name, states=len(loads),
                         **counts, solve_s=elapsed, terminal_s=cert, **trial_stats, **row))
    aggregate = {key: sum(row[key] for row in rows) for key in (*counts, "solve_s", "terminal_s")}
    return rows, dict(repeat=repeat, method=method, **aggregate, calibration_s=training,
                      online_s=aggregate["solve_s"]+aggregate["terminal_s"],
                      total_s=aggregate["solve_s"]+aggregate["terminal_s"]+training), setup


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    here = Path(__file__).resolve().parent
    parser.add_argument("--root", type=Path, default=here.parent)
    parser.add_argument("--out", type=Path, default=here/"recomputed")
    parser.add_argument("--repeats", type=int, default=10)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("At least one repeat is required")
    base = args.root / "Code_and_Data"
    data = base / "reference_data/engineering/contact/results"
    config = read(base / "models/engineering/models/contact/engineering_protocol.json")
    operators = read(data / "finite_element_operators.json")
    histories = []
    for family in config["path_ids"]:
        for n in config["history_endpoints"]:
            name = f"{family}_{n}"
            reference = read(data / f"history_{name}.json")
            q = np.array(reference["Q"])
            assert np.array_equal(q[0], q[-1])
            initial = read(data / f"ablation_{name}_learned_contact.json")
            histories.append((name, np.column_stack((q[:-1], np.ones(n-1))),
                              reference, np.array(initial["initial_stress"])[:-1]))
    methods = ["cold", "warm", "warm_cache", "learned_screen", "learned_defer"]
    detailed, times, common = [], [], []
    for rep in range(args.repeats+1):
        t = clock()
        strip = Strip(operators, config)
        setup = clock()-t
        shift = (rep-1) % len(methods)
        for position, method in enumerate(methods[shift:]+methods[:shift], 1):
            rows, totals, training = measure(strip, histories, method, rep)
            if rep:
                totals.update(position=position, total_with_setup_s=totals["total_s"]+setup)
                detailed.extend(rows)
                times.append(totals)
                if training:
                    common.append(dict(repeat=rep, common_setup_s=setup, **training))
    summary = []
    for method in methods:
        samples = [row for row in times if row["method"] == method]
        row = dict(method=method, repeats=len(samples))
        for key in ("active_set_calls", "candidate_evaluations", "factorizations", "rhs_columns",
                    "map_hits", "screened_states", "retained_states", "certificates", "deferred_accepted"):
            values = {sample[key] for sample in samples}
            if len(values) != 1:
                raise RuntimeError(f"Operation counts changed for {method}: {key}")
            row[key] = values.pop()
        for key in ("solve_s", "terminal_s", "online_s", "calibration_s", "total_s", "total_with_setup_s"):
            values = [sample[key] for sample in samples]
            for label, fn in (("min", min), ("median", np.median), ("max", max)):
                row[f"{label}_{key}"] = fn(values)
        summary.append(row)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, table in (("By_history", detailed), ("Timings", times),
                        ("Setup", common), ("Summary", summary)):
        write(args.out / (name+".csv"), table)
    print("Python", platform.python_version(), "NumPy", np.__version__, platform.system())
    for row in summary:
        print(row["method"], row["active_set_calls"], row["factorizations"],
              row["median_total_s"], "s including calibration, excluding common setup")


if __name__ == "__main__":
    main()
