import json
import os
import sys
from pathlib import Path

import numpy as np


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def matrix(value):
    a = np.zeros(value["shape"])
    a[np.asarray(value["row"], dtype=int) - 1, np.asarray(value["column"], dtype=int) - 1] = value["value"]
    return a


def rainflow(values):
    x = np.asarray(values)
    x = x[np.r_[True, np.diff(x) != 0]]
    if len(x) < 2:
        return np.zeros((0, 2))
    sign = np.sign(np.diff(x))
    turn = x[np.r_[0, np.where(sign[:-1] != sign[1:])[0] + 1, len(x) - 1]]
    stack = []
    result = []
    for value in turn:
        stack.append(float(value))
        while len(stack) > 2:
            a = abs(stack[-2] - stack[-3])
            b = abs(stack[-1] - stack[-2])
            if a > b:
                break
            if len(stack) == 3:
                result.append((0.5, a))
                stack.pop(0)
            else:
                result.append((1.0, a))
                del stack[-3:-1]
    result.extend((0.5, abs(b - a)) for a, b in zip(stack[:-1], stack[1:]))
    return np.asarray(result).reshape(-1, 2)


def demand(s):
    return np.array([[np.sum(c[:, 0] * (c[:, 1] / 100) ** m) for m in (3, 5)] for c in map(rainflow, s.T)])


def independent_assembly(config, data):
    xy = np.asarray(data["xy"])
    conn = np.asarray(data["conn"], dtype=int) - 1
    E = config["elasticity"]["E_MPa"]
    nu = config["elasticity"]["poisson"]
    d = E / (1 - nu * nu) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
    stiffness = np.zeros((2 * len(xy), 2 * len(xy)))
    for nodes in conn:
        local = xy[nodes]
        dofs = (2 * nodes[:, None] + np.array([0, 1])[None, :]).ravel()
        ke = np.zeros((8, 8))
        for xi in (-1 / np.sqrt(3), 1 / np.sqrt(3)):
            for eta in (-1 / np.sqrt(3), 1 / np.sqrt(3)):
                derivatives = np.array([[-(1 - eta), 1 - eta, 1 + eta, -(1 + eta)], [-(1 - xi), -(1 + xi), 1 + xi, 1 - xi]]) / 4
                jacobian = derivatives @ local
                spatial = np.linalg.solve(jacobian, derivatives)
                b = np.zeros((3, 8))
                b[0, 0::2] = spatial[0]
                b[1, 1::2] = spatial[1]
                b[2, 0::2] = spatial[1]
                b[2, 1::2] = spatial[0]
                ke += b.T @ d @ b * np.linalg.det(jacobian) * config["geometry_mm"]["width"]
        stiffness[np.ix_(dofs, dofs)] += ke
    for x in config["bolt_x_mm"]:
        node = np.argmin(np.sum((xy - [x, config["geometry_mm"]["height"]]) ** 2, axis=1))
        stiffness[2 * node + 1, 2 * node + 1] += config["bolt_stiffness_N_per_mm"]
    free = np.asarray(data["free"], dtype=int) - 1
    return stiffness[np.ix_(free, free)]


def verify(root, config_path=None):
    root = Path(root)
    result_path = root / "results" if (root / "results").is_dir() else root
    cfg = read(config_path or (root / "engineering_protocol.json"))
    data = read(result_path / "finite_element_operators.json")
    k, g, c = [matrix(data[name]) for name in ("K", "G", "C")]
    b, f, kc = [np.asarray(data[name]) for name in ("B", "fpre", "kc")]
    k_independent = independent_assembly(cfg, data)
    assembly_error = np.max(np.abs(k_independent - k)) / np.max(np.abs(k))
    assert assembly_error < 1e-14
    xy = np.asarray(data["xy"])
    free = np.asarray(data["free"], dtype=int) - 1
    observations = np.asarray(data["observations"])
    nodal_patch = np.column_stack([0.001 * xy[:, 0] * xy[:, 1], 0.002 * xy[:, 0] * xy[:, 1]]).ravel()
    expected_stress = cfg["elasticity"]["E_MPa"] / (1 - cfg["elasticity"]["poisson"] ** 2) * (0.001 * observations[:, 1] + cfg["elasticity"]["poisson"] * 0.002 * observations[:, 0])
    bolt = observations[:, 2] == 2
    expected_stress[bolt] = cfg["bolt_stiffness_N_per_mm"] / cfg["bolt_area_mm2"] * 0.002 * observations[bolt, 0] * observations[bolt, 1]
    stress_patch_error = float(np.max(np.abs(c @ nodal_patch[free] - expected_stress)))
    assert stress_patch_error < 1e-8
    contact_dofs = np.argmax(g, axis=1)
    assert np.all(np.sum(g != 0, axis=1) == 1)
    assert np.all(free[contact_dofs] % 2 == 1)
    assert np.all(xy[free[contact_dofs] // 2, 1] == 0)
    beta = np.sqrt(np.sum(c * np.linalg.solve(k, c.T).T, axis=1))
    independent_states = 0
    max_u_error = 0.0
    max_d_error = 0.0
    max_force = 0.0
    histories = {}
    for path in sorted(result_path.glob("history_*.json")):
        d = read(path)
        q, u, s, stored = [np.asarray(d[name]) for name in ("Q", "U", "S", "D")]
        assert np.max(np.abs(s - u @ c.T)) < 1e-8
        residual = u @ k + np.minimum(u @ g.T, 0) * kc @ g - q @ b.T - f
        max_force = max(max_force, float(np.max(np.abs(residual))))
        computed = demand(u @ c.T)
        max_d_error = max(max_d_error, float(np.max(np.abs(stored - computed))))
        for index in (0, len(q) // 3, 2 * len(q) // 3):
            rhs = b @ q[index] + f
            state = np.zeros(len(k))
            for iteration in range(60):
                active = g @ state < 0
                tangent = k + (g[active].T * kc[active]) @ g[active]
                updated = np.linalg.solve(tangent, rhs)
                if np.max(np.abs(updated - state)) < 1e-11:
                    state = updated
                    break
                state = updated
            residual_state = k @ state + g.T @ (kc * np.minimum(g @ state, 0)) - rhs
            assert np.max(np.abs(residual_state)) < 1e-7
            max_u_error = max(max_u_error, float(np.max(np.abs(state - u[index]))))
            independent_states += 1
        histories[path.stem.removeprefix("history_")] = (u, s, stored)
    inclusions = 0
    policy_states = 0
    maximum_stress_excess = -np.inf
    maximum_eta_difference = 0.0
    checkpoint_conditions = 0
    initial_prediction_inclusions = 0
    for path in sorted(result_path.glob("policy_*.json")) + sorted(result_path.glob("ablation_*.json")):
        d = read(path)
        stem = path.stem.removeprefix("policy_")
        key = d.get("study_history", stem.rsplit("_", 2)[0])
        uref, sref, dref = histories[key]
        u, s, dhat, lo, hi = [np.asarray(d[name]) for name in ("U", "S", "D", "lower", "upper")]
        assert np.max(np.abs(s - u @ c.T)) < 1e-8
        eta = np.asarray(d["eta"])
        computed = demand(u @ c.T)
        max_d_error = max(max_d_error, float(np.max(np.abs(computed - dhat))))
        assert np.all(dref >= lo - 1e-10) and np.all(dref <= hi + 1e-10)
        error = np.abs(s - sref)
        maximum_stress_excess = max(maximum_stress_excess, float(np.max(error - eta[:, None] * beta)))
        assert np.all(error <= eta[:, None] * beta + 2e-8)
        if "initial_stress" in d:
            initial_stress = np.asarray(d["initial_stress"])
            initial_eta = np.asarray(d["initial_eta"])
            assert np.all(np.abs(initial_stress - sref) <= initial_eta[:, None] * beta + 2e-8)
            initial_prediction_inclusions += initial_stress.size
        indices = np.atleast_1d(d["selected_indices"])
        assert len(indices) == len(set(indices)) == d["queries"]
        threshold_index = int(d["threshold_index"]) - 1 if "threshold_index" in d else int(stem.rsplit("_", 2)[1]) - 1
        width_threshold, loss_threshold = cfg["width_loss_thresholds"][threshold_index]
        gates = [step["width"][1] <= width_threshold and step.get("loss", step.get("regret"))[1] <= loss_threshold for step in d["history"]]
        assert gates[-1] and not any(gates[:-1])
        checkpoint_conditions += len(gates)
        inclusions += dref.size
        policy_states += len(u)
    assert max_u_error < 1e-10 and max_d_error < 1e-10 and max_force < 1e-7
    result = {"python": sys.version, "numpy": np.__version__, "independent_Q4_assembly_relative_maximum_difference": float(assembly_error), "independent_bilinear_stress_recovery_patch_maximum_error_MPa": stress_patch_error, "contact_extraction_geometry_checked": True, "independently_solved_states": independent_states, "maximum_displacement_difference_mm": max_u_error, "maximum_force_residual_N": max_force, "maximum_absolute_demand_difference": max_d_error, "material_exponent_inclusions": inclusions, "policy_states": policy_states, "checkpoint_stopping_conditions": checkpoint_conditions, "initial_prediction_stress_inclusions": initial_prediction_inclusions, "maximum_stress_minus_certificate_MPa": maximum_stress_excess, "passed": True}
    return result


if __name__ == "__main__":
    result = verify(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
    print(json.dumps(result, indent=2))
    if len(sys.argv) > 3:
        Path(sys.argv[3]).write_text(json.dumps(result, indent=2), encoding="utf-8")
