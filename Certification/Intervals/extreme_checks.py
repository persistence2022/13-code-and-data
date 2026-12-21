from argparse import ArgumentParser
from collections import defaultdict
from csv import DictReader, DictWriter
from itertools import groupby, product
from math import fsum, isclose
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
POWERS = (1, 1.25, 1.5, 2, 3, 5, 8, 10)
TOL = 5e-9


def write_table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def half_ranges(history):
    v = [value for value, _ in groupby(history)]
    if len(v) == 1:
        return ()
    turning = [v[0]]
    turning.extend(y for x, y, z in zip(v, v[1:], v[2:]) if (y > x) != (z > y))
    turning.append(v[-1])
    closed = []
    while len(turning) > 2:
        for j in range(len(turning) - 2):
            small = abs(turning[j + 1] - turning[j])
            if small <= abs(turning[j + 2] - turning[j + 1]):
                count = 1 if j == 0 else 2
                closed.extend([small] * count)
                del turning[j:j + count]
                break
        else:
            break
    closed.extend(abs(a - b) for a, b in zip(turning, turning[1:]))
    return tuple(sorted(closed, reverse=True))


def demand(ranges, m):
    return 0.5 * fsum(x ** m for x in ranges)


def minimum_signal(intervals):
    left, right = intervals[0]
    for a, b in intervals[1:]:
        if a > right:
            x = right
            break
        if b < left:
            x = left
            break
        left, right = max(left, a), min(right, b)
    else:
        x = left
    signal = []
    for a, b in intervals:
        x = min(max(x, a), b)
        signal.append(x)
    return signal


def vertex_envelope(intervals):
    corners = product(*(tuple(dict.fromkeys(ab)) for ab in intervals))
    sums = [0.0] * len(intervals)
    values = {m: [] for m in POWERS}
    count = 0
    for signal in corners:
        count += 1
        ranges = half_ranges(signal)
        total = 0.0
        for k in range(1, len(sums)):
            if k <= len(ranges):
                total += ranges[k - 1]
            sums[k] = max(sums[k], total)
        for m in POWERS:
            values[m].append(demand(ranges, m))
    slopes = []
    i = 0
    while i < len(sums) - 1:
        slope, j = max(((sums[k] - sums[i]) / (k - i), k)
                       for k in range(i + 1, len(sums)))
        slopes.extend([slope] * (j - i))
        i = j
    maxima = {m: max(v) for m, v in values.items()}
    means = {m: fsum(v) / count for m, v in values.items()}
    return count, slopes, maxima, means


def ratio_limit(n, m):
    if m == 1:
        return 1.0
    p = 1 - 1 / m
    length_bound = fsum((k ** p - (k - 1) ** p) ** m for k in range(1, n))
    return min(4.0, length_bound)


def sharpness():
    rows = []
    for m in POWERS:
        a = 2 ** (-1 / m)
        intervals = ((0.0, 0.0), (0.0, a), (0.0, 1.0))
        count, slopes, peaks, means = vertex_envelope(intervals)
        maximum, upper = peaks[m], demand(slopes, m)
        limit = ratio_limit(3, m)
        assert count == 4 and isclose(maximum, 0.5, rel_tol=1e-12)
        assert isclose(upper / maximum, limit, rel_tol=1e-12)
        assert upper / means[m] <= 4.0 + 1e-12
        rows.append(dict(m=m, middle_upper=a, maximum=maximum, temporal=upper,
                         ratio=upper / maximum, ratio_limit=limit))
    return rows


def load_boxes(folder):
    cases = defaultdict(list)
    with (folder / "sample_intervals.csv").open(encoding="utf-8-sig") as stream:
        for row in DictReader(stream):
            key = int(row["n"]), int(row["case"])
            assert len(cases[key]) + 1 == int(row["t"])
            a, b = float(row["lower"]), float(row["upper"])
            assert a <= b
            cases[key].append((a, b))
    return cases


def signal_comparison(n, case, intervals, maximum, upper):
    mean = fsum(0.5 * (a + b) for a, b in intervals) / n
    far = [b if abs(b - mean) > abs(a - mean) else a for a, b in intervals]
    lower_first = [ab[i % 2] for i, ab in enumerate(intervals)]
    upper_first = [ab[1 - i % 2] for i, ab in enumerate(intervals)]
    lower, higher, farthest = [demand(half_ranges(y), 5)
                               for y in (lower_first, upper_first, far)]
    two = max(lower, farthest)
    three = max(two, higher)
    assert three <= maximum + TOL
    return dict(n=n, case=case, lower_first=lower, upper_first=higher,
                farthest=farthest, best_two=two, best_three=three,
                maximum=maximum, temporal=upper, two_ratio=two / maximum,
                three_ratio=three / maximum, temporal_ratio=upper / maximum)


def summarise(n, cases):
    def below(name):
        return sum(r[name] < r["maximum"] - TOL for r in cases)

    return dict(n=n, boxes=len(cases), lower_first_below=below("lower_first"),
                upper_first_below=below("upper_first"), farthest_below=below("farthest"),
                best_two_below=below("best_two"), best_three_below=below("best_three"),
                min_two_ratio=min(r["two_ratio"] for r in cases),
                min_three_ratio=min(r["three_ratio"] for r in cases),
                temporal_above=sum(r["temporal"] > r["maximum"] + TOL for r in cases),
                max_temporal_ratio=max(r["temporal_ratio"] for r in cases))


def compare(folder, out):
    cases = load_boxes(folder)
    with (folder / "sample_demands.csv").open(encoding="utf-8-sig") as stream:
        stored = {(int(r["n"]), int(r["case"])): r for r in DictReader(stream)}
    assert set(stored) == set(cases)
    ratios = defaultdict(list)
    mean_ratios = defaultdict(list)
    signals = []
    vertices = defaultdict(int)
    for (n, case), box in sorted(cases.items()):
        assert len(box) == n
        count, slopes, peaks, means = vertex_envelope(box)
        vertices[n] += count
        for m, peak in peaks.items():
            assert peak > 0
            upper = demand(slopes, m)
            ratio = upper / peak
            mean_ratio = upper / means[m]
            assert mean_ratio <= 4.0 + 1e-12
            mean_ratios[n, m].append(mean_ratio)
            assert 1 - 1e-12 <= ratio <= ratio_limit(n, m) + 1e-12
            ratios[n, m].append(ratio)
        row = signal_comparison(n, case, box, peaks[5], demand(slopes, 5))
        ref = stored[n, case]
        for name in ("farthest", "maximum", "temporal"):
            assert abs(row[name] - float(ref[name])) <= TOL
        assert abs(row["lower_first"] - float(ref["alternating"])) <= TOL
        assert abs(demand(half_ranges(minimum_signal(box)), 5) - float(ref["minimum"])) <= TOL
        signals.append(row)
    summaries = [summarise(n, [r for r in signals if r["n"] == n])
                 for n in sorted(vertices)]
    summaries.append(summarise("all", signals))
    grid = [dict(n=n, m=m, boxes=len(values), vertices=vertices[n],
                 median_ratio=median(values), max_ratio=max(values),
                 ratio_limit=ratio_limit(n, m),
                 max_temporal_to_mean=max(mean_ratios[n, m]))
            for (n, m), values in sorted(ratios.items())]
    write_table(out / "endpoint_candidates.csv", signals)
    write_table(out / "endpoint_summary.csv", summaries)
    write_table(out / "ratio_by_power.csv", grid)
    write_table(out / "three_point_ratio.csv", sharpness())


def main():
    parser = ArgumentParser(description="Interval histories, candidate signals and temporal bounds")
    parser.add_argument("--source", type=Path, default=ROOT)
    parser.add_argument("--out", type=Path, default=ROOT / "recomputed")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    compare(args.source, args.out)


if __name__ == "__main__":
    main()
