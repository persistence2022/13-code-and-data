import argparse
import collections
import csv
import io
import json
import zipfile

import numpy as np


def rainflow_demands(stress, scale):
    def column(x):
        points = [x[0]]
        for current in x[1:]:
            if current != points[-1]:
                points.append(current)
        if len(points) < 2:
            return [0.0, 0.0]
        turns = [points[0]]
        for a, b, c in zip(points, points[1:], points[2:]):
            if (a < b) != (b < c):
                turns.append(b)
        turns.append(points[-1])
        stack, cycles = [], []
        for x0 in turns:
            stack.append(x0)
            while len(stack) > 2:
                r = abs(stack[-2] - stack[-3])
                if r > abs(stack[-1] - stack[-2]):
                    break
                if len(stack) == 3:
                    cycles.append((0.5, r / scale))
                    del stack[0]
                else:
                    cycles.append((1.0, r / scale))
                    del stack[-3:-1]
        for a, b in zip(stack, stack[1:]):
            cycles.append((0.5, abs(b - a) / scale))
        return [sum(w * r**m for w, r in cycles) for m in (3, 5)]
    return np.array([column(x) for x in stress.T])


def solve_group(group):
    model = group["operator"]
    K, k, gap, preload, B = [np.array(model[key]) for key in ("K", "kc", "gap", "p", "B")]
    cache = {}
    measures = collections.Counter()
    solved = {}
    max_res = 0.0
    for path in group["paths"]:
        Q = np.array(path["Q"])
        assert np.array_equal(Q[0], Q[-1]) and len(Q) == 33
        states = []
        for q in Q[:-1]:
            z = np.r_[q, 1.0]
            measures["endpoints"] += 1
            for mask, matrix in cache.items():
                u = matrix @ z
                measures["candidate_tests"] += 1
                if tuple(u < gap) == mask:
                    break
            else:
                measures["cache_misses"] += 1
                mask = tuple(gap > 0)
                for _ in range(40):
                    measures["iterations_after_misses"] += 1
                    if mask not in cache:
                        active_k = k * np.array(mask)
                        A = K + np.diag(active_k)
                        rhs = np.column_stack((B, active_k * gap - preload))
                        cache[mask] = np.linalg.solve(A, rhs)
                    u = cache[mask] @ z
                    if tuple(u < gap) == mask:
                        break
                    mask = tuple(u < gap)
                else:
                    raise RuntimeError("No consistent mask for " + path["id"])
            residual = K @ u + k * np.minimum(u - gap, 0.0) - B @ q + preload
            max_res = max(max_res, float(np.linalg.norm(residual)))
            states.append(u)
        states.append(states[0])
        solved[path["id"]] = np.array(states)
    measures["affine_maps_built"] += len(cache)
    return solved, measures, max_res


def audit(z):
    def load_json(key):
        return json.loads(z.read(key).decode("utf-8-sig"))

    def records(key):
        return list(csv.DictReader(io.StringIO(z.read(key).decode("utf-8-sig"), newline=None)))

    root = "Code_and_Data/"
    suite = load_json(root + "model_data/decision/study_inputs.json")
    cfg = load_json(root + "model_data/decision/algorithm.json")
    scale = cfg["demand_reference_MPa"]
    solves, counts = {}, collections.Counter()
    max_res = 0.0
    for group in suite["groups"]:
        U, c, res = solve_group(group)
        solves.update(U)
        counts += c
        max_res = max(max_res, res)
    max_du = max_dd = max_dhat = 0.0
    strict_count, outside_ref, outside_new = 0, 0, 0
    compressed = set()
    n_compressed = 0
    totals = collections.defaultdict(collections.Counter)
    mode_counts = collections.Counter()
    for group in suite["groups"]:
        model = group["operator"]
        C, S0, gap = [np.array(model[key]) for key in ("C", "S0", "gap")]
        for path in group["paths"]:
            pid = path["id"]
            u = solves[pid]
            record = load_json(root + "reference_data/decision/histories/" + pid + ".json")
            ref = np.array(record["reference_D"])
            max_du = max(max_du, float(np.max(abs(u - record["reference_U"]))))
            demand = rainflow_demands(u @ C.T + S0, scale)
            max_dd = max(max_dd, float(np.max(abs(demand - ref) / np.maximum(1.0, abs(ref)))))
            act = u[:-1] < gap
            n_compressed += int(act.all(axis=1).sum())
            if act.all():
                compressed.add(pid)
                label = "always_compressed"
            else:
                assert len(np.unique(act, axis=0)) > 1
                label = "switching"
            mode_counts[label] += 1
            for item in record["policies"]:
                pred = rainflow_demands(np.array(item["U"]) @ C.T + S0, scale)
                max_dhat = max(max_dhat, float(np.max(abs(pred - item["Dhat"]) / np.maximum(1.0, abs(pred)))))
                lower, upper = np.asarray(item["lower"]), np.asarray(item["upper"])
                outside_ref += int(np.sum((ref < lower) | (ref > upper)))
                outside_new += int(np.sum((demand < lower) | (demand > upper)))
                strict_count += ref.size
                totals[label][item["policy"]] += len(item["selected_indices"])

    width_keys = {"hybrid": ("width", "loss"), "global": ("rootwidth", "rootloss"),
                  "competitor": ("width", "competing"), "width_only": ("width", None),
                  "loss_only": (None, "loss")}
    first = collections.defaultdict(dict)
    budget_rows = records("Extensions/Budgets/All_budgets.csv")
    assert len(budget_rows) == 72 * 33 * 3
    for row in budget_rows:
        for mode, (width, loss) in width_keys.items():
            if (width and float(row[width]) > .1) or (loss and float(row[loss]) > .05):
                continue
            key = (row["path_id"], row["policy"])
            first[mode][key] = min(first[mode].get(key, 33), int(row["queries"]))
    budget_totals = {}
    for mode, stops in first.items():
        assert len(stops) == 216
        by_mode = collections.defaultdict(collections.Counter)
        for (pid, policy), queries in stops.items():
            label = "always_compressed" if pid in compressed else "switching"
            by_mode[label][policy] += queries
        if mode == "hybrid":
            assert by_mode == totals
        by_mode["overall"] = by_mode["always_compressed"] + by_mode["switching"]
        budget_totals[mode] = by_mode

    exchange = records("Extensions/Exchange/Derived/Exchange_cases.csv")
    opposite = [r for r in exchange if r["transfer"] == "opposite"]
    pairs = [r for r in opposite if float(r["offset"]) <= .002]
    same = [r for r in exchange if r["transfer"] == "matched_same"]
    def keys(rows):
        return {(x["exponent"], x["offset"], x["side"]) for x in rows}
    assert len(pairs) == len(same) == len(keys(pairs)) and keys(pairs) == keys(same)
    passed = [r for r in opposite if float(r["width"]) <= .1]
    return {
        
        "numpy": np.__version__,
        "empty_cache_diagnostic": dict(counts),
        "max_equilibrium_residual_l2_N": max_res,
        "max_abs_displacement_diff_mm": max_du,
        "max_scaled_demand_diff_direct": max_dd,
        "max_scaled_demand_diff_predictions": max_dhat,
        "terminal_site_exponent_intervals": strict_count,
        "outside_intervals_archived_reference_no_tolerance": outside_ref,
        "outside_intervals_new_reference_no_tolerance": outside_new,
        "compressed_endpoints": n_compressed,
        "paths": mode_counts,
        "first_passage_totals": budget_totals,
        "matched_exchange": {
            "paired_targets": len(pairs),
            "opposite_site_changes": sum(r["target_site"] != r["selected_site"] for r in pairs),
            "same_side_site_changes": sum(r["target_site"] != r["selected_site"] for r in same),
            "max_loss_opposite": max(float(r["actual_loss"]) for r in pairs),
            "all_opposite_transfers": len(opposite),
            "all_opposite_passing_width": len(passed),
            "of_those_exceeding_diagnostic_loss": sum(float(r["actual_loss"]) > 1e-4 for r in passed)
        }
    }


if __name__=="__main__":
    from pathlib import Path
    root=Path(__file__).resolve().parents[2]
    class Input:
        def read(self,key):return (root/key).read_bytes()
        def namelist(self):return [q for q in root.rglob("*") if q.is_file()]
    print(json.dumps(audit(Input()),indent=2))
