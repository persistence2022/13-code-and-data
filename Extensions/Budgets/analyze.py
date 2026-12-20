from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
KEYS = ["path_id", "policy"]
STATES = KEYS + ["queries"]
LIMITS = [(0.10, 0.05), (0.025, 0.05), (0.10, 0.10), (0.03, 0.05),
          (0.20, 0.10), (0.05, 0.025)]
TESTS = [("hybrid", "width", "loss"), ("competitor", "width", "competing"),
         ("global_same_order", "rootwidth", "rootloss")]


def histories(out):
    x = pd.read_csv(out / "All_budgets.csv", float_precision="round_trip")
    terms = pd.read_csv(out / "Location_components.csv", float_precision="round_trip")
    x = x.merge(terms, on=STATES, validate="one_to_one")
    assert (x.location >= 0).all() and (x.loss - x.common - x.location).abs().max() < 1e-12
    raw = pd.read_csv(DATA / "Data/S5_All_Checkpoints.csv", float_precision="round_trip")
    assert len(x) == 7128 and x.groupby(KEYS).size().eq(33).all()
    assert np.isfinite(x.select_dtypes("number")).all().all()
    merged = raw.merge(x, on=STATES, validate="one_to_one", suffixes=("_ref", ""))
    assert len(merged) == len(raw)
    assert (merged.point == merged.m5_selected_material).all()
    assert (merged.chosen == merged.new_query_index).all()
    assert (merged.width - merged.m5_relative_width).abs().max() < 1e-9
    assert (merged.loss - merged.m5_selection_loss_bound).abs().max() < 1e-9
    folder = DATA / "Code_and_Data/reference_data/decision/histories"
    losses = {}
    for source in folder.glob("*.json"):
        item = json.loads(source.read_text("utf-8-sig"))
        ref = np.array(item["reference_D"])[:, 1]
        assert len(ref) == 384 and ref.max() > 0
        losses[item["path_id"]] = 1 - ref / ref.max()
    x["actual"] = [losses[t.path_id][t.point - 1] for t in x.itertuples()]
    assert (x.actual <= x.competing + 1e-10).all()
    assert (x.competing <= x.loss + 1e-10).all()
    return x, raw


def first(mask):
    hits = np.flatnonzero(mask)
    if not hits.size:
        raise ValueError("Budget exhausted before a qualifying state")
    return int(hits[0])


def stopping(x, out):
    results = []
    detailed = []
    groups = list(x.groupby(KEYS, sort=False))
    for test, width, loss in TESTS:
        for w, r in LIMITS:
            rows = []
            for (path, policy), t in groups:
                assert np.array_equal(t.queries.to_numpy(), np.arange(33))
                a = t[width].to_numpy() <= w
                b = t[loss].to_numpy() <= r
                q, qa, qb = first(a & b), first(a), first(b)
                end = t.iloc[q]
                rows.append(dict(test=test, w=w, r=r, path_id=path, policy=policy,
                    joint=q, width_only=qa, loss_only=qb,
                    width_delays=int(q > qb), loss_delays=int(q > qa),
                    actual=end.actual, point=end.point, width=end[width], loss=end[loss],
                    global_pass=int(end.rootwidth <= w and end.rootloss <= r)))
            detailed.extend(rows)
            for policy, f in pd.DataFrame(rows).groupby("policy"):
                results.append(dict(test=test, w=w, r=r, policy=policy,
                    n=f.joint.count(), total=f.joint.sum(), width_only=f.width_only.sum(),
                    loss_only=f.loss_only.sum(), width_delays=f.width_delays.sum(),
                    loss_delays=f.loss_delays.sum(), max_actual=f.actual.max(),
                    global_pass=f.global_pass.sum()))
    details = pd.DataFrame(detailed)
    pd.DataFrame(results).to_csv(out / "Budget_summary.csv", index=False)
    details.to_csv(out / "Budget_details.csv", index=False)
    return details[(details.w == 0.10) & (details.r == 0.05)]


def budgets(x, primary, out):
    x["global_pass"] = (x.rootwidth <= .10) & (x.rootloss <= .05)
    x["hybrid_pass"] = (x.width <= .10) & (x.loss <= .05)
    assert (~x.global_pass | x.hybrid_pass).all()
    y = x.groupby(["policy", "queries"])[["global_pass", "hybrid_pass"]].sum()
    y.to_csv(out / "Fixed_budgets.csv")
    t = primary.pivot(index=KEYS, columns="test", values="joint")
    t["gain"] = t.global_same_order - t.hybrid
    assert (t.gain >= 0).all()
    g = t.xs("goal", level="policy").copy()
    g["operator"] = [i.split("_")[0] for i in g.index]
    s = g.groupby("operator").sum()
    s["pct"] = 100 * s.gain / s.global_same_order
    s.to_csv(out / "By_operator.csv")


def selection(x, raw, primary, out):
    base = primary[primary.test == "hybrid"].set_index(KEYS)
    assert (base.joint.sort_index() == raw.groupby(KEYS).queries.max()).all()
    ids = base.joint.rename("queries").reset_index()
    s = ids.merge(x, on=STATES, validate="one_to_one")
    s["strictly_tighter"] = s.loss - s.competing > 1e-12
    s["certifies_zero"] = s.competing == 0
    fields = STATES + ["point", "m5_maximum_lower", "m5_maximum_upper", "lower",
        "competitor", "width", "loss", "common", "location", "competing", "actual",
        "strictly_tighter", "certifies_zero"]
    s[fields].to_csv(out / "Terminal_selection.csv", index=False)
    rows = []
    for (path, policy), t in x.groupby(KEYS, sort=False):
        first_width = first(t.width <= .10)
        first_equiv = first(t.width <= 2 * .05 / (2 - .05))
        first_loss = first(t.loss <= .05)
        joint = first(t.hybrid_pass)
        end = t.iloc[first_width]
        rows.append(dict(path_id=path, policy=policy, joint=joint, width_only=first_width,
            implied_width_only=first_equiv, loss_only=first_loss, extra=joint-first_width,
            width_at_first=end.width, loss_at_first=end.loss, actual_at_first=end.actual))
    pd.DataFrame(rows).to_csv(out / "Width_tradeoff.csv", index=False)


def main(out):
    states, raw = histories(out)
    primary = stopping(states, out)
    budgets(states, primary, out)
    selection(states, raw, primary, out)


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE)
