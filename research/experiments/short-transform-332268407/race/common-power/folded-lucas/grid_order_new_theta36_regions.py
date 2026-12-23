"""How often a geometric selection can cover the prime's unique representation."""
from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_order_new_theta36_circle import LENGTH
from grid_order_new_theta36_knownpair import BITS, LEAVES, N, W, chi, conic, finite_products
from grid_strip_holdout import small_primes


def prize_bounds():
    two = arb(2)
    screen = 1 << 24
    period = fmpz.primorial_ui(screen)//W
    assert period.bit_length() == 24_197_120
    assert W == prod(small_primes(19)) and N == 332_192_810 and 2*LENGTH == 45_000_000
    mesh_bits = BITS*LEAVES + (4*W).bit_length() + period.bit_length()
    span = N//2 - mesh_bits
    assert span == 30_950_395 and N-mesh_bits > 190_000_000
    assert 3*LENGTH+3 < 2**27
    level, complexity = 30_400_000, 540_000
    log_z = level*two.log()
    ratio = two**(level-span)
    error = 16*two**complexity*(1+2*log_z)**8*(ratio**2 + 10*two**14*ratio)
    direct_error = 16*two**(complexity-span)*(5*two**14+two**-span)
    assert error < two**-10_000 and direct_error < two**-30_410_000
    print("Mesh bits, span bits, log2 errors", mesh_bits, span,
          (error.log()/two.log()).str(12), (direct_error.log()/two.log()).str(12))

    cut, (survival, adjust, _) = list(finite_products())[-1]
    assert cut == screen
    density = arb(W)/prod(p-1 for p in small_primes(19))
    assert LEAVES*two**(1-BITS) < two**-493
    correction = 1+two**-492
    probability = 2*LENGTH*density*correction*(1+two**-1000)/(log_z-2)
    points = 2*LENGTH*survival*arb.pi()/arb(12).sqrt()*adjust*correction*(1+two**-1000)
    assert points < 8_880_320 and probability < arb("12.487")
    assert points*error < two**-9900 and points*direct_error < two**-30_400_000
    assert arb("12.487")*arb("0.04004") + two**-9900 < arb("0.5")
    assert (BITS-2)*LEAVES == 110_515_470
    assert correction*two**-5 < arb("0.04004")
    assert points*correction*two**(80-110_515_470) + two**-30_400_000 < two**-30_000_000
    print("Prime and point multipliers", probability.str(14), points.str(14))
    minimum = (arb("0.5")-two**-9900)/probability
    print("Required fraction, ceiling at 1/110000 and 1/165479", minimum.str(12),
          (probability/110000+two**-9900).str(12), (probability/165479+two**-9900).str(12))


def sieve_control():
    """Check the weighted square on an irregular part of a single 24-coset."""
    level = 43
    primes = [p for p in small_primes(level) if p > 3]
    density = {p: Fraction(2*p-1 if chi(p) == 1 else 1, p*p) for p in primes}
    divisors = {1: ()}
    for p in primes:
        divisors.update({d*p: factors+(p,) for d, factors in divisors.items() if d*p <= level})
    odds = {d: prod(density[p]/(1-density[p]) for p in factors)
            for d, factors in divisors.items()}
    total = sum(odds.values())
    weights = {}
    for d, factors in divisors.items():
        partial = sum(v for j, v in odds.items() if j*d <= level and gcd(j, d) == 1)
        weights[d] = (-1)**len(factors)*partial/total/prod(1-density[p] for p in factors)
    assert weights[1] == 1 and all(abs(v) <= 1 for v in weights.values())
    coefficients = Counter()
    for d, left in weights.items():
        for e, right in weights.items():
            coefficients[lcm(d, e)] += left*right
    main = sum(v*prod(density[p] for p in primes if d % p == 0)
               for d, v in coefficients.items())
    assert main*total == 1
    harmonic = Fraction()
    for n in range(1, level+1):
        count = sum(chi(i) for i in range(1, n+1) if n % i == 0 and i % 3)
        harmonic += Fraction(count, n)
    assert harmonic <= total*2  # Euler factors at 2 and 3 multiply to two.

    bound = 1 << 22
    points = []
    for x in range(1, isqrt(4*bound)+1, 24):
        for y in range(1, isqrt(4*bound//12)+1, 24):
            n = x*x+12*y*y
            if bound <= n < 4*bound and (x <= y or (x > 5*y and n >= 2*bound)):
                points.append(n)
    wheel = prod(primes)
    prime_count = sum(bool(fmpz(n).is_prime()) for n in points)
    survivors = sum(gcd(n, wheel) == 1 for n in points)
    direct = sum(sum(v for d, v in weights.items() if n % d == 0)**2 for n in points)
    expanded = sum(v*sum(n % d == 0 for n in points) for d, v in coefficients.items())
    assert 0 < prime_count <= survivors <= direct == expanded
    print("LCMs, points, primes, survivors, square", len(coefficients), len(points),
          prime_count, survivors, float(direct))


def directions(p, other, bits, positions):
    """Learn high-count directions on one position, test on disjoint positions."""
    q = p*other
    step = 24*q
    k = ((1 << bits)+step-1)//step
    assert all(fmpz(t).is_prime() for t in (p, other))
    assert 1+12*q+2*positions*step*k < q**3
    inverse = [0] + [pow(a, -1, p) for a in range(1, p)]

    def slope(x, y):
        return y*inverse[x % p] % p if x % p else p

    local = Counter(slope(x, y) for x, y in conic(p))
    assert len(local) == (p-chi(p))//2 and set(local.values()) == {2}
    capacity = len(local)//24
    assert 24*capacity == len(local) and capacity in (1, 2)
    wheel = prod(small_primes(251))
    learned = {}
    for position in range(positions):
        first = 1+12*q+step*(k+position*2*k)
        stop = first + step*k
        live = bytearray(gcd(n, wheel) == 1 for n in range(first, stop, step))
        primes = bytearray(bool(ok and fmpz(first+step*i).is_prime())
                           for i, ok in enumerate(live))
        by_square = defaultdict(list)
        for x in range(1, isqrt(stop-1)+1, 2):
            if x % 3:
                by_square[x*x % step].append(x)
        counts = defaultdict(Counter)
        seen = bytearray(k)
        parity = [0]*k
        for y in range(1, isqrt((stop-1)//12)+1, 2):
            part = 12*y*y
            for x in by_square.get((first-part) % step, ()):
                n = x*x+part
                if not first <= n < stop:
                    continue
                i, rem = divmod(n-first, step)
                assert rem == 0
                if not live[i]:
                    continue
                key = (n % 23, 4*i//k)
                direction = slope(x, y)
                assert direction in local
                if primes[i]:
                    seen[i] += 1
                    counts[key][direction] += 1
                parity[i] ^= 1 << direction
        assert seen == primes and len(counts) == 22*4
        if not position:
            for key, freq in counts.items():
                learned[key] = sorted(local, key=lambda d: (-freq[d], d))[:capacity]
        hits = sum(freq[d] for key, freq in counts.items() for d in learned[key])
        print("q, position, labels, survivors, primes, hits, uniform mean",
              q, position, k, sum(live), sum(primes), hits, sum(primes)/24)
        if position:
            masks = {key: sum(1 << d for d in group) for key, group in learned.items()}
            flags = bytearray(k)
            for i, word in enumerate(parity):
                if word:
                    key = ((first+step*i) % 23, 4*i//k)
                    flags[i] = (word & masks[key]).bit_count() % 2
            assert sum(a*b for a, b in zip(primes, flags, strict=True)) == hits
            # With one or two directions, an odd flag means exactly one odd direction.
            histogram = Counter(word.bit_count() for word in parity)
            favorable = sum(count*d*comb(len(local)-d, capacity-1)
                            for d, count in histogram.items())
            print("Odd flags, uniform expectation, composite flags",
                  sum(flags), favorable/comb(len(local), capacity), sum(flags)-hits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    prize_bounds()
    sieve_control()
    directions(47, 113, 35, 2)
    directions(97, 59, 35, 2)
    directions(47, 211, 37, 3)
    directions(97, 107, 37, 3)
    print("CPU seconds", round(process_time()-start, 3))
