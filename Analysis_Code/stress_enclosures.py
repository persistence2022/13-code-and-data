from pathlib import Path
import argparse
import json
import numpy as np


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def dual_norms(stiffness, rows):
    dual = np.linalg.solve(stiffness, rows.T).T
    squares = np.einsum("ij,ij->i", dual, rows)
    if not np.isfinite(squares).all() or np.any(squares < 0):
        raise ArithmeticError("Invalid squared dual norm")
    return np.sqrt(squares)


def compare(K, C, histories, guard):
    beta = dual_norms(K, C)
    blocks = []
    for key, ref, preds, loads, force, offset in histories:
        residual = force(ref) - loads
        estimates = [force(pred) - loads for _, pred in preds]
        blocks.append((key, ref, preds, np.vstack([residual] + estimates), offset))
    eta = dual_norms(K, np.vstack([b[3] for b in blocks]))
    first = 0
    count = 0
    maximum = -1.0
    witness = None
    for key, ref, preds, residuals, offset in blocks:
        n = len(ref)
        radii = eta[first:first + len(residuals)].reshape(len(preds) + 1, n)
        first += len(residuals)
        stress = ref @ C.T + offset
        for i, (policy, pred) in enumerate(preds, 1):
            error = np.abs((pred @ C.T + offset) - stress)
            envelope = (radii[0] + radii[i])[:, None] * beta[None, :] + guard
            ratio = error / envelope
            if not np.isfinite(ratio).all() or np.any(ratio > 1):
                raise ArithmeticError((key, policy, np.nanmax(ratio)))
            count += error.size
            value = float(ratio.max())
            if value > maximum:
                maximum = value
                j, k = np.unravel_index(ratio.argmax(), ratio.shape)
                witness = dict(history=key, policy=policy, endpoint=int(j + 1),
                               material=int(k + 1), error_MPa=float(error[j, k]),
                               predicted_radius_MPa=float(radii[i, j] * beta[k]),
                               reference_radius_MPa=float(radii[0, j] * beta[k]),
                               guard_MPa=guard)
    return dict(comparisons=count, maximum_ratio=maximum, witness=witness)


def ring(root):
    folder = root / "model_data" / "decision"
    suite = read(folder / "study_inputs.json")
    guard = read(folder / "algorithm.json")["numeric_guard_MPa"]
    groups = []
    for group in suite["groups"]:
        model = group["operator"]
        K, B, C, p, kc, gap, offset = (np.asarray(model[k]) for k in
                                      ("K", "B", "C", "p", "kc", "gap", "S0"))
        def force(u):
            return u @ K.T + kc * np.minimum(u - gap, 0.0)
        histories = []
        for path in group["paths"]:
            key = path["id"]
            record = read(root / "reference_data" / "decision" / "histories" / (key + ".json"))
            ref = np.asarray(record["reference_U"])
            preds = [(x["policy"], np.asarray(x["U"])) for x in record["policies"]]
            loads = np.asarray(path["Q"]) @ B.T - p
            histories.append((key, ref, preds, loads, force, offset))
        groups.append(compare(K, C, histories, guard))
    outcome = max(groups, key=lambda r: r["maximum_ratio"]).copy()
    outcome["comparisons"] = sum(g["comparisons"] for g in groups)
    if outcome["comparisons"] != 72 * 3 * 33 * 384:
        raise ValueError("Incomplete ring population")
    return outcome


def unpack(value):
    if not isinstance(value, dict):
        return np.asarray(value)
    matrix = np.zeros(value["shape"])
    row = np.asarray(value["row"], dtype=int) - 1
    column = np.asarray(value["column"], dtype=int) - 1
    matrix[row, column] = value["value"]
    return matrix


def strip(root, name):
    folder = root / "reference_data" / "engineering" / name / "results"
    op = read(folder / "finite_element_operators.json")
    K, B, C, G, f, kc = (unpack(op[k]) for k in ("K", "B", "C", "G", "fpre", "kc"))
    def force(u):
        return u @ K.T + (np.minimum(u @ G.T, 0.0) * kc) @ G
    histories = []
    for path in sorted(folder.glob("history_*.json")):
        record = read(path)
        key = path.stem.removeprefix("history_")
        ref = np.asarray(record["U"])
        loads = np.asarray(record["Q"]) @ B.T + f
        preds = [(k.stem.removeprefix("policy_" + key + "_"), np.asarray(read(k)["U"]))
                 for k in sorted(folder.glob("policy_" + key + "_*.json"))]
        if len(preds) != 9:
            raise ValueError("Incomplete strip population for " + key)
        histories.append((key, ref, preds, loads, force, 0.0))
    outcome = compare(K, C, histories, 1e-8)
    if outcome["comparisons"] != 3 * (65 + 129) * 9 * 95:
        raise ValueError("Incomplete strip population")
    return outcome


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent / "Code_and_Data")
    base = parser.parse_args().root
    output = {"ring": ring(base), "strip_raw": strip(base, "raw"),
              "strip_contact": strip(base, "contact")}
    print(json.dumps(output, indent=2, allow_nan=False))

