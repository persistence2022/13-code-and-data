from itertools import product
import json


def spectrum(s, close_ties=True):
    turns = []
    for x in s:
        if turns and x == turns[-1]:
            continue
        if len(turns) >= 2 and (x-turns[-1]) * (turns[-1]-turns[-2]) > 0:
            turns.pop()
        turns.append(x)
    stack, ranges = [], []
    for x in turns:
        stack.append(x)
        while len(stack) >= 3:
            old = abs(stack[-2] - stack[-3])
            new = abs(stack[-1] - stack[-2])
            if new < old or (new == old and not close_ties):
                break
            if len(stack) == 3:
                ranges.append(old)
                del stack[0]
            else:
                ranges.extend((old, old))
                del stack[-3:-1]
    ranges.extend(abs(a-b) for a, b in zip(stack, stack[1:]))
    if len(ranges) > len(s)-1:
        raise AssertionError(("range count", s))
    return tuple(sorted(ranges, reverse=True)) + (0,)*(len(s)-1-len(ranges))


def truncated_variation(s, t):
    best = [0] * len(s)
    for j in range(1, len(s)):
        best[j] = max(best[i] + max(abs(s[j]-s[i])-t, 0) for i in range(j))
    return best[-1]


def run():
    blocks = identities = pairs = convexity = 0
    for n in range(1, 9):
        for s in product((0, 2, 4), repeat=n):
            r = spectrum(s)
            if spectrum(s, False) != r or spectrum(s[::-1]) != r:
                raise AssertionError(("tie or time reversal", s, r))
            blocks += 1
            for t in range(6):
                if sum(max(x-t, 0) for x in r) != truncated_variation(s, t):
                    raise AssertionError(("truncated variation", s, t))
                identities += 1
    for n in range(1, 7):
        spectra = {s: spectrum(s) for s in product((-1, 0, 1), repeat=n)}
        for x, rx in spectra.items():
            for y, ry in spectra.items():
                delta = max(abs(a-b) for a, b in zip(x, y))
                if any(abs(a-b) > 2*delta for a, b in zip(rx, ry)):
                    raise AssertionError(("sorted ranges", x, y))
                pairs += 1
                rsum = spectrum(tuple(a+b for a, b in zip(x, y)))
                for m in (1, 3, 5):
                    if sum(v**m for v in rsum) > 2**(m-1)*sum(v**m for v in rx+ry):
                        raise AssertionError(("convexity", x, y, m))
                    convexity += 1
    return dict(status="pass", blocks=blocks, truncated_variation_checks=identities,
                ordered_pairs=pairs, midpoint_checks=convexity)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
