"""Adaptive CRT leaf measures and the matched guarded trial sieve."""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import ceil, comb, gcd, isqrt, lcm, prod


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def tree(seed, residue=0, modulus=1, naive=1, depth=0):
    """Return every feasible congruence leaf, including empty finite cells."""
    if depth == 3 or (depth and (residue + seed + depth) % 4 == 0):
        yield residue, modulus, naive
        return
    choices = (3, 4, 5, 6, 7, 9, 10, 11, 14)
    word = choices[(seed + 3*residue + depth) % len(choices)]
    new_modulus = lcm(word, modulus)
    for child in range(residue, new_modulus, modulus):
        yield from tree(seed, child, new_modulus, naive*word, depth+1)


def replay_branch(z, seed):
    """Recover the leaf using only actual sequential answers."""
    residue, modulus = 0, 1
    for depth in range(3):
        if depth and (residue + seed + depth) % 4 == 0:
            break
        word = (3, 4, 5, 6, 7, 9, 10, 11, 14)[(seed + 3*residue + depth) % 9]
        reply = z % word
        residue = next(x for x in range(residue, modulus*word, modulus)
                       if x % word == reply)
        modulus = lcm(word, modulus)
    return residue, modulus


def carry_trees():
    cases = intervals = leaves = empty = cutoffs = wrong = naive_failure = 0
    for size in (8, 16, 32):
        for shift in range(size):
            offsets = (0, shift, (2*shift+1) % size)
            labels = [[prime(start+30*x) for x in range(size)]
                      for start in (31, 37, 41)]
            endpoints = sorted({0, size, *(size-d for d in offsets)})
            for left, right in zip(endpoints, endpoints[1:]):
                seed = shift + left
                classes = list(tree(seed))
                assert sum(F(1, q) for _, q, _ in classes) == 1
                naive_failure += sum(F(1, n) for _, _, n in classes) < 1
                assert len({(a, q) for a, q, _ in classes}) == len(classes)
                # The tested moduli introduce only 7 and 11 beyond 2, 3, 5.
                main = F(right-left, 3)*F(7, 6)*F(11, 10)
                squared = F(0)
                counts = [0]*3
                chosen = {}
                for a, q, _ in classes:
                    cells = [z for z in range(left, right) if z % q == a]
                    empty += not cells
                    row = []
                    for d, hits in zip(offsets, labels):
                        off = d-size*(left+d >= size)
                        xs = range(left+off, right+off)
                        shifted = [x for x in xs if x % q == (a+off) % q]
                        assert shifted == [(z+d) % size for z in cells]
                        wrong += shifted != [x for x in xs if x % q == (a+d) % q]
                        score = sum(hits[x] for x in shifted)
                        row.append(score)
                        squared += max(0, score-main/q)**2
                    chosen[a, q] = sorted(range(3), key=lambda i: -row[i])
                    for k in (1, 2, 3):
                        counts[k-1] += sum(row[i] for i in chosen[a, q][:k])
                for k in (1, 2, 3):
                    actual = sum(labels[i][(z+offsets[i]) % size]
                                 for z in range(left, right)
                                 for i in chosen[replay_branch(z, seed)][:k])
                    assert actual == counts[k-1]
                    assert max(0, actual-k*main)**2 <= k*len(classes)*squared
                    cutoffs += 1
                intervals += 1
                leaves += len(classes)
            cases += 1
    assert wrong and naive_failure and empty
    print("trees", cases, "intervals", intervals, "leaves", leaves,
          "empty", empty, "cutoffs", cutoffs, "wrong carry", wrong,
          "wrong product", naive_failure)


def fallback():
    triples = wins = 0
    for size, q in product((8, 16, 32), (7, 11, 13, 77, 91)):
        labels = [31+30*x for x in range(size)]
        hits = [prime(n) for n in labels]
        survive = [gcd(n, q) == 1 for n in labels]
        assert all(ok or not hit for ok, hit in zip(survive, hits))
        fails = size - sum(survive)
        expected = sum(hits)*(size**2+fails*size+fails**2)
        actual = 0
        for a, b, c in product(range(size), repeat=3):
            pick = next((x for x in (a, b) if survive[x]), c)
            ordinary = next((x for x in (a, b, c) if gcd(labels[x], q) == 1), c)
            assert pick == ordinary
            actual += hits[pick]
        assert actual == expected
        triples += size**3
        wins += actual
    print("matched triples", triples, "prime selections", wins)


def extra_primes():
    """Segment odd numbers above the wheel in quarter-MiB blocks."""
    base = [p for p in range(3, 2**13, 2) if prime(p)]
    for first in range(2**25+1, 2**26, 2**19):
        flags = bytearray(b"\x01") * 2**18
        for p in base:
            start = (-first * ((p+1)//2)) % p
            flags[start::p] = bytes((len(flags)-1-start)//p + 1)
        for index, flag in enumerate(flags):
            if flag:
                yield first + 2*index


def partitions(n, largest):
    if not n:
        yield ()
    for first in range(1, min(largest, n)+1):
        for rest in partitions(n-first, first):
            yield (first,) + rest


@cache
def distinct_payoff(primes, a):
    return sum((-1)**(j+1)*comb(a, j)*prod(F(p-j, p-1) for p in primes)
               for j in range(1, a+1))


def restricted_checks():
    rows = strict = 0

    @cache
    def optimum(menu, depth, active):
        nonlocal rows, strict
        if active == 0 or depth == 0:
            return F(active > 0)
        best = F(1)
        for p in menu:
            rest = tuple(q for q in menu if q != p)
            same = optimum(rest, depth-1, active)
            for sizes in partitions(active, active):
                payoff = ((p-len(sizes))*same +
                          sum(optimum(rest, depth-1, active-s) for s in sizes))/(p-1)
                best = max(best, payoff)
                rows += 1
                strict += payoff < distinct_payoff((p,)+rest[:depth-1], active)
        return best

    menu = (11, 13, 17, 19)
    checks = points = 0
    for depth in (1, 2, 3):
        tested = menu[:depth]
        period = prod(tested)
        denom = prod(p-1 for p in tested)
        values = [optimum(menu, depth, a) for a in range(9)]
        slopes = [right-left for left, right in zip(values, values[1:])]
        assert min(slopes) >= 0 and slopes == sorted(slopes, reverse=True)
        for a in range(1, 9):
            hits = sum(any(gcd(z+r, period) == 1 for r in range(a)) for z in range(period))
            assert values[a] == distinct_payoff(tested, a) == F(hits, denom)
            checks += 1
            points += period
    assert strict and optimum(menu, 1, 2) > 1
    print("partition choices", rows, "strict losses", strict,
          "optimal values", checks, "CRT sites", points)


def payoff_bounds(rounded, count, scale, a):
    center = sum((-1)**(j+1)*comb(a, j)*rounded[j-1] for j in range(1, a+1))
    radius = (2**a-1)*count
    return F(center-radius, scale), F(center+radius, scale)


def restricted_bounds(t, estimates, main, error, logx, lo_rate, hi_rate):
    epsilon = F(1, 2**100)
    early = (1-epsilon)/(1+F(144, 2**22)/logx)
    for a, (lo, hi) in estimates.items():
        lower = (a*early - (1+F(1, 2**70))*(a-lo))/(1+epsilon)-epsilon
        upper = hi*main + error
        assert upper-lower < F(1, 10**11)
        cert_lo = lo_rate*lower-a*F(1, 2**86)
        left = ceil(F(693147180559945, 10**15)*(1-hi_rate*upper)/(hi_rate*upper))
        right = ceil(F(693147180559946, 10**15)/cert_lo)
        print("restricted", t, a, "x1e15", lower*10**15//1, ceil(upper*10**15),
              "draws", left, right)
        if t == 480000 and a == 8:
            setup = 2*t*((110730963+48518972+7+31)//32)
            work = 2*t*((332192809+31)//32)
            seconds = (lower-1)*F(244412594, 100)
            print("step updates", setup, "per draw", work, "rank adds", 2*t*(a-1),
                  "break-even seconds", float(seconds), "rate", ceil(work/seconds))


def product_bounds(depths):
    wanted = {2*t for t in depths}
    scale = 10**29
    lo = hi = scale
    rounded = [scale]*8
    short = [p for p in range(2**25+1, 2**25+2000, 2) if prime(p)]
    for i, p in enumerate(extra_primes(), start=1):
        if i <= len(short):
            assert p == short[i-1]
        lo += lo//(p-1)
        hi += (hi+p-2)//(p-1)
        denominator = p-1
        rounded = [x-j*x//denominator for j, x in enumerate(rounded)]
        if i in wanted:
            estimates = {a: payoff_bounds(rounded, i, scale, a) for a in (1, 2, 4, 8)}
            yield i//2, p, F(lo, scale), F(hi, scale), estimates
            if i == max(wanted):
                return
    raise AssertionError("auxiliary prime interval exhausted")


def sqrt_upper(x):
    scale = 10**45
    return F(isqrt(x.numerator*scale**2 // x.denominator)+1, scale)


def physical():
    slots = 56*2**17
    log2_lo = F(693147180559945, 10**15)
    log2_hi = F(693147180559946, 10**15)
    logx = 332192808*log2_lo
    wheel_lo = F(3240017066179, 10**14)
    wheel_hi = F(3240017180909, 10**14)
    epsilon = F(1, 2**100)
    baseline_lo = (1-epsilon)/(wheel_hi*(332192808*log2_hi+F(1, 2**10)))
    baseline_hi = (1+epsilon)/(wheel_lo*logx)
    main = (1+F(56, 2**70))*(1+F(1, 2**10)/logx)/(1-epsilon)
    assert 97+61979456//2 < 2**25
    assert 110730963+48518972+7+61979456+64*480000 < 332192808
    year = 31557600
    primary = F(244412594, 100)
    replay = F(255501636, 100)
    prep = 224*4700+F(10003, 10**7)*slots+1
    limbs = (332192809+31)//32
    for t, last, lo, hi, estimates in product_bounds((1, 2, 23, 480000)):
        budget = 61979456-128*t
        variance = F(budget+2, 2**(61979658-budget-128*t))
        error = 56*sqrt_upper(slots*variance)/baseline_lo
        rho = 1-1/lo
        lower = lo*(1-rho**8)-28*epsilon
        upper = hi*main+error
        assert upper-lower < F(1, 10**11) and upper < F(103, 100)
        assert 64*t+100 < 172942849 and last < 2**26
        print("queries", t, "edge", budget, "last", last,
              "lift low/high x1e15", lower*10**15//1, ceil(upper*10**15),
              "ceiling excess x1e18", ceil((upper-lo)*10**18))
        restricted_bounds(t, estimates, main, error, logx, baseline_lo, baseline_hi)
        cert_lo = baseline_lo*lower-8*F(1, 2**86)
        cert_hi = baseline_hi*upper
        left = ceil(log2_lo*(1-cert_hi)/cert_hi)
        right = ceil(log2_hi/cert_lo)
        max_updates = 8*limbs*2*t
        exp_updates = ceil(limbs*2*t*(hi+28*epsilon))
        print("draws", left, right, "T4 years", float((right*primary+replay)/year),
              "serial years", float((right*(primary+prep)+replay+75*86400)/year),
              "updates mean upper/max", exp_updates, max_updates,
              "one-draw free seconds", float(year-primary-replay-75*86400-prep))


if __name__ == "__main__":
    carry_trees()
    fallback()
    restricted_checks()
    physical()
