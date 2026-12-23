"""Exact phase averages and two-draw laws for the binary mass tree."""

from collections import Counter
from itertools import combinations, product

from flint import ctx, fmpq

from prime_norm_window_sampler_panels import progression, scores
from prime_norm_window_turns import proof, trial


def phases(bits, quadratic=True):
    """Map every coefficient vector mod four to phases, low bit first."""
    masks = [1 << j for j in range(bits)]
    if quadratic:
        masks.extend(a | b for a, b in combinations(masks, 2))
    active = [[j for j, mask in enumerate(masks) if i & mask == mask]
              for i in range(2**bits)]
    return [tuple(sum(coeff[j] for j in indices) % 4 for indices in active)
            for coeff in product(range(4), repeat=len(masks))]


def path_law(values, phase, stats):
    """Build the Gaussian integer sums, then descend using the very same signs."""
    width = len(values)
    sums = [(0, 0)]*(2*width)
    for i, (a, r) in enumerate(zip(values, phase)):
        sums[width+i] = ((a, 0), (0, a), (-a, 0), (0, -a))[r]
    for node in range(width-1, 0, -1):
        x, y = sums[2*node]
        u, v = sums[2*node+1]
        sums[node] = (x+u, y+v)
    mass = [x*x+y*y for x, y in sums]
    probs = [fmpq(0)]*(2*width)
    probs[1] = fmpq(1)
    for node in range(1, width):
        if not probs[node]:
            continue
        left, right = mass[2*node:2*node+2]
        if not left+right:
            assert not mass[node] and node == 1
            stats['zero child sum'] += 1
            continue
        stats['positive ties'] += int(left == right)
        probs[2*node] = probs[node]*fmpq(left, left+right)
        probs[2*node+1] = probs[node]*fmpq(right, left+right)
    law = probs[width:]
    assert sum(law) == int(mass[2]+mass[3] > 0)
    assert all(not p or a for p, a in zip(law, values))
    return mass[1], law


def pair_law(counts, weighted, width):
    """Group all ordered pairs by root mass. A pair of zero roots loses."""
    result = [fmpq(0)]*width
    draws = sum(counts.values())
    for b, row in weighted.items():
        if not b:
            continue
        factor = 2*sum(fmpq(n, b+c) for c, n in counts.items())/draws**2
        for i, h in enumerate(row):
            result[i] += factor*h
    assert sum(result) == 1-fmpq(counts[0], draws)**2
    return result


def direct_pairs(paths, width):
    """Independent ungrouped two-root calculation on the four-site controls."""
    result = [fmpq(0)]*width
    for b, left in paths:
        for c, right in paths:
            if b+c:
                for i in range(width):
                    result[i] += (b*left[i]+c*right[i])/(b+c)
    return [v/len(paths)**2 for v in result]


def check(values, signs, stats, quadratic=True):
    width = len(values)
    squares = [a*a for a in values]
    total = sum(squares)
    draws = len(signs)
    counts = Counter()
    weighted = {}
    paths = []
    for phase in signs:
        b, law = path_law(values, phase, stats)
        if width == 4:
            paths.append((b, law))
        if b not in weighted:
            weighted[b] = [fmpq(0)]*width
        counts[b] += 1
        for i, h in enumerate(law):
            weighted[b][i] += b*h
    stats['arrays'] += 1
    stats['signs'] += draws
    stats['zero roots'] += counts[0]
    stats['ordered pairs'] += draws**2
    assert sum(b*n for b, n in counts.items()) == draws*total
    combined = pair_law(counts, weighted, width)
    if paths:
        assert direct_pairs(paths, width) == combined
        stats['ungrouped pairs'] += draws**2
    if quadratic:
        # Independent fourth moment from matching unordered pairs of signs.
        fourth = 2*total**2-sum(w*w for w in squares)
        assert sum(b*b*n for b, n in counts.items()) == draws*fourth
    lower = []
    for i, w in enumerate(squares):
        first = sum(row[i] for row in weighted.values())/draws
        second = sum(b*row[i] for b, row in weighted.items())/draws
        assert first == w
        bound = w*(3*total-2*w)
        lower.append(fmpq(w, 2*total-w) if w else fmpq(0))
        if quadratic:
            assert second <= bound and combined[i] >= lower[i]
            stats['leaf checks'] += 1
            stats['strict second'] += int(second < bound)
            stats['strict pair'] += int(combined[i] > lower[i])
        else:
            # With only linear phases the all-ones root is a product of p factors.
            bits = width.bit_length()-1
            assert w == 1 and second == 3**bits > bound
            assert combined[i] == (1-(1-fmpq(3, 4)**bits)**2)/width
    return combined, lower


def miniature(signs, stats):
    step, labels = progression(5, 1, 128)
    labels = labels[:8]
    _, peak, values = scores(step, labels, 13)
    prime = [trial(n) for n in labels]
    for n, a, positive in zip(labels, values, prime):
        assert proof(n, 5) == positive and (not positive or a == peak)
    assert min(values) < 0 < max(values) and any(prime)
    actual, lower = check(values, signs, stats)
    squared = fmpq(sum(prime)*peak**2, sum(a*a for a in values))
    threshold = fmpq(sum(prime), sum(a >= peak for a in values))
    success = sum(p for p, positive in zip(actual, prime) if positive)
    floor = sum(p for p, positive in zip(lower, prime) if positive)
    print('miniature origin, scores, peak, primes', labels[0], values, peak, sum(prime))
    print('squared, threshold, two-root actual, lower',
          *map(float, (squared, threshold, success, floor)))


def run():
    stats = Counter()
    small, large = phases(2), phases(3)
    assert len(set(small)) == 64 and len(set(large)) == 4096
    for values in product((-1, 0, 1), repeat=4):
        check(values, small, stats)
    for values in ((0,)*8, (1,)*8, (1, -1)*4, (5,)+(0,)*7,
                   (0, -1, 3, 2, 0, 4, -2, 1), (2, -1, 1, -2, 2, 1, -3, 0)):
        actual, lower = check(values, large, stats)
        if values == (1,)*8:
            print('all ones p=3 quadratic pair, lower', sum(actual), sum(lower))
    miniature(large, stats)
    print('quadratic', dict(stats))
    controls = Counter()
    for bits in (3, 5):
        width = 2**bits
        actual, lower = check((1,)*width, phases(bits, False), controls, False)
        assert (sum(actual) < sum(lower)) == (bits == 5)
        print('linear only', bits, 'second vs cap', 3**bits, 3*width-2,
              'pair vs floor', sum(actual), sum(lower))
    print('linear', dict(controls))


if __name__ == '__main__':
    with ctx.workprec(150):
        run()
