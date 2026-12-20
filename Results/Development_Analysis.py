import argparse
import csv
import hashlib
import json
import math
import statistics
from pathlib import Path


def quantile_linear(values, p):
    values = sorted(values)
    index = (len(values) - 1) * p
    lower = math.floor(index)
    fraction = index - lower
    return values[lower] if lower == len(values) - 1 else values[lower] + fraction * (values[lower + 1] - values[lower])


def calculate(csv_path):
    rows = list(csv.DictReader(csv_path.open(encoding='utf-8-sig', newline='')))
    if len(rows) != 96:
        raise ValueError('Expected 48 matched paths for each of two policies.')
    stats, identities = {}, {}
    for method in ('hinge_uniform', 'hinge_residual'):
        selected = [r for r in rows if r['method'] == method]
        keys = [(r['operator_id'], r['path_id']) for r in selected]
        if len(selected) != 48 or len(set(keys)) != 48:
            raise ValueError('Each policy must contain 48 unique operator/path pairs.')
        identities[method] = set(keys)
        if any(int(r['budget']) != 8 or int(r['m']) != 5 for r in selected):
            raise ValueError('This comparison fixes budget 8 and exponent 5.')
        errors = [float(r['absolute_log_Dmax_ratio']) for r in selected]
        for row, error in zip(selected, errors):
            reconstructed = abs(math.log(float(row['predicted_Dmax']) / float(row['reference_Dmax'])))
            if not math.isclose(error, reconstructed, rel_tol=1e-10, abs_tol=1e-12):
                raise ValueError('Stored error disagrees with the supplied demands.')
        regrets = [float(r['fixed_location_regret']) for r in selected]
        stats[method] = {
            'paths': len(selected),
            'median_absolute_log_error': statistics.median(errors),
            'q95_absolute_log_error_linear': quantile_linear(errors, 0.95),
            'mean_absolute_log_error': statistics.mean(errors),
            'maximum_absolute_log_error': max(errors),
            'median_location_regret': statistics.median(regrets),
        }
    if identities['hinge_uniform'] != identities['hinge_residual']:
        raise ValueError('Policies must use the same operator/path pairs.')
    uniform, residual = stats['hinge_uniform'], stats['hinge_residual']
    reduction = 100 * (1 - residual['median_absolute_log_error'] / uniform['median_absolute_log_error'])
    increase = 100 * (residual['q95_absolute_log_error_linear'] / uniform['q95_absolute_log_error_linear'] - 1)
    return {
        'statistics': stats,
        'median_error_reduction_percent': reduction,
        'q95_error_increase_percent': increase,
        'required_median_reduction_percent': 20,
        'median_error_target_met': reduction >= 20,
        'median_location_regret_did_not_increase': residual['median_location_regret'] <= uniform['median_location_regret'],
        'joint_accuracy_target_met': reduction >= 20 and residual['median_location_regret'] <= uniform['median_location_regret'],
        'comparison_csv_sha256': hashlib.sha256(csv_path.read_bytes()).hexdigest(),
    }


def equal(actual, expected, location=''):
    if isinstance(actual, dict):
        for key, value in actual.items():
            equal(value, expected[key], location + '/' + key)
    elif isinstance(actual, float):
        if not math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-14):
            raise ValueError('Numeric mismatch at ' + location)
    elif actual != expected:
        raise ValueError('Mismatch at ' + location)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent
    calculated = calculate(folder / 'Development_Comparison.csv')
    output = folder / 'Development_Outcome.json'
    record = json.loads(output.read_text(encoding='utf-8'))
    if args.write:
        record.update(calculated)
        output.write_text(json.dumps(record, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    else:
        equal(calculated, record)
    print(json.dumps({'result': 'MATCH', 'rows': 96, 'paths': 48,
        'median_error_reduction_percent': calculated['median_error_reduction_percent'],
        'q95_error_increase_percent': calculated['q95_error_increase_percent'],
        'joint_accuracy_target_met': calculated['joint_accuracy_target_met']}, indent=2))


if __name__ == '__main__':
    main()
