"""Read sparse circle coefficients on one progression and check two compression limits."""
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz


def square_classes(modulus, residue):
    """Admissible x classes and the corresponding positive even y classes."""
    right = {}
    for y in range(2, modulus, 4):
        if y % 3:
            right.setdefault(y*y % modulus, []).append(y)
    left = {}
    for x in range(1, modulus, 2):
        if x % 3 and (residue-x*x) % modulus in right:
            left.setdefault(x*x % modulus, []).append(x)
    return left, {(residue-r) % modulus: right[(residue-r) % modulus] for r in left}


def read(labels, modulus, left, right):
    """Store only feasible square exponents, then query the indicated sums."""
    residue = labels[0] % modulus
    limit = isqrt(max(labels))
    outputs = {n: [] for n in labels}
    targets = [(n//modulus, outputs[n]) for n in labels]
    visited = 0
    for r, xs in left.items():
        ys = right[(residue-r) % modulus]
        lookup = {y*y//modulus: y for y0 in ys for y in range(y0, limit+1, modulus)}
        for x0 in xs:
            for x in range(x0, limit+1, modulus):
                visited += 1
                index = x*x//modulus + (r > residue)
                for target, rows in targets:
                    y = lookup.get(target-index)
                    if y is not None:
                        rows.append((x, y))
    return outputs, visited


def check_minor(labels, modulus, left, right):
    """Construct the full permutation minor inside the actual output interval."""
    start = isqrt(min(labels)//2)+2
    assert 2*start*start-modulus >= min(labels)
    assert 2*(start+modulus-1)**2+modulus <= max(labels)
    assert start > modulus
    residue = labels[0] % modulus
    rows = [start+(xs[0]-start) % modulus for xs in left.values()]
    cols = [start+(ys[0]-start) % modulus for ys in right.values()]
    assert len({(x*x-residue+modulus-1)//modulus for x in rows}) == len(rows)
    assert len({y*y//modulus for y in cols}) == len(cols)
    for i, x in enumerate(rows):
        matches = [j for j, y in enumerate(cols) if (x*x+y*y) % modulus == residue]
        assert matches == [i]


def check_folds(labels, outputs, modulus):
    """Two different binary inputs give the same four cyclic folds."""
    first = min(n for n, pairs in outputs.items() if pairs)
    z, w = sorted(outputs[first][0], reverse=True)
    periods = (2, 3, 5, 7)
    polynomial = 1
    for period in periods:
        polynomial ^= polynomial << period
    for step, scale in ((12, 24), (modulus, modulus)):
        folded = [0]*len(periods)
        hits = []
        for i in range(polynomial.bit_length()):
            if not (polynomial >> i) & 1:
                continue
            u = z-step*i
            assert u > 0
            n = u*u+w*w
            assert n % scale == first % scale
            if n in outputs:
                hits.append(n)
            for j, period in enumerate(periods):
                folded[j] ^= 1 << ((n//scale) % period)
        assert hits == [first]
        assert not any(folded)

    # Repeat the support check with coordinates clipped to the physical band.
    low, high = min(labels), max(labels)
    left = isqrt(low-w*w-1)+1
    left += (z-left) % 12
    right = isqrt(high-w*w)
    positions = (right-left)//12+1
    hits = []
    for n in sorted(labels):
        u = isqrt(n-w*w)
        if u*u+w*w == n and (u-left) % 12 == 0:
            hits.append((u-left)//12)
    assert (z-left)//12 in hits
    longest = max(b-a-1 for a, b in zip([-1]+hits, hits+[positions]))
    assert (longest+1)*(len(labels)+1) >= positions+1
    return longest


def control(e, b, h, primes, length):
    total = 2*3**e
    factor = prod(primes)
    assert all(p % 4 == 3 and fmpz(p).is_prime() for p in primes)
    start = next(t for t in range(isqrt(total)//6, isqrt(total)//4)
                 if t % 6 == 1 and (total-1-t*t) % factor == 0)
    assert gcd(start, factor) == 1
    step = 2**b * 3**h * factor
    labels = [total-(start+step*j)**2 for j in range(length)]
    assert min(labels)*4 > 3*total
    assert 4*(max(labels)-min(labels)) >= step**2*((length-1)**2-1)
    beta = max(3, b+1)
    modulus = 2**beta * 3**h * factor
    assert gcd(*(n-labels[0] for n in labels)) == modulus
    left, right = square_classes(modulus, labels[0] % modulus)
    expected = 2**max(0, beta-5) * 3**(h-1) * prod((p+5)//4 for p in primes)
    assert len(left) == len(right) == expected
    admissible = modulus//3 // 2**(min(beta, 5)-3) // factor
    assert sum(map(len, left.values())) == admissible * prod((p+3)//2 for p in primes)
    check_minor(labels, modulus, left, right)
    outputs, visited = read(labels, modulus, left, right)
    for n, pairs in outputs.items():
        assert all(x*x+y*y == n and x % 2 and y % 2 == 0 for x, y in pairs)
        assert len(pairs) == len(set(pairs))
        factors = fmpz(n).factor()
        count = prod(a+1 for p, a in factors if p % 4 == 1)//2
        if any(p % 4 == 3 and a % 2 for p, a in factors):
            count = 0
        assert count == len(pairs)
    longest = check_folds(labels, outputs, modulus)
    marks = sum(len(pairs) % 2 for pairs in outputs.values())
    print("e, b, h, F, Q, labels, rank, x visited, pairs, marks, longest gap",
          e, b, h, factor, modulus, length, expected, visited,
          sum(map(len, outputs.values())), marks, longest)


def large_bounds():
    log_total = 1+209_592_651*arb(3).log()/arb(2).log()
    assert 332_196_493 < log_total < 332_196_494
    factors = 216_697
    assert 509*factors == 110_298_773
    max_bits = 2+1_000_000+512*factors
    assert max_bits == 111_948_866
    log_large = (log_total+(arb(3)/8).log()/arb(2).log())/2
    assert log_large-arb(12).log()/arb(2).log() > 166_098_242
    assert log_large-max_bits > 54_149_379
    assert log_total/2-1-factors-arb(12).log()/arb(2).log() > 165_881_540
    intervals = 2**27-1
    log_step = 511*factors+arb(6).log()/arb(2).log()
    gap_factor = arb(intervals**2-1)/(96*(intervals+2))
    assert 2*log_step+gap_factor.log()/arb(2).log()-log_total/2 > 55_366_112.5
    assert log_step-arb(3*intervals).log()/arb(2).log() > 110_732_141
    assert 29*2**22 < intervals


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    ctx.threads = 1
    begin = process_time()
    large_bounds()
    control(21, 1, 1, (7,), 64)
    control(21, 2, 2, (7,), 64)
    control(21, 5, 1, (7,), 64)
    control(21, 1, 1, (7, 11), 64)
    control(23, 6, 2, (7,), 32)
    print("Single-thread CPU seconds", round(process_time()-begin, 3))
