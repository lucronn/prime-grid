"""Count only the first H norm layers without factoring the candidates."""

from collections import Counter
from fractions import Fraction
from math import isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareyhash import interval
from proth_diffusion_fareyphase import row, valuation
from proth_diffusion_fareypool import U, SIZE, FIRST, LIMIT, forms, initial, labels
from proth_diffusion_fareyraw import ELIGIBLE, SQUARES, locate, next_root, tail
from proth_diffusion_fareywhole import lift, points
from proth_diffusion_walk import divisors


def coefficient(u, s, depth):
    """Extract the product of the two sparse theta series by checking square offsets."""
    assert 1 <= depth <= u-1
    index = (s << (u-1))**2
    bound = isqrt(232*index+1)
    total = 0
    for a in range(-((bound+1)//58), (bound-1)//58+1):
        offset = index-a*(29*a+1)//2
        j = isqrt(offset)
        if j % (1 << depth) and j*j == offset:
            total += 1
    return total


def grouped(u, first, size, depth):
    """A shared row per progression. Return layer counts and raw parity intervals."""
    cap = isqrt(58*((first+6*(size-1)) << u)**2)
    counts = [[0]*depth for _ in range(size)]
    sequence = [(0, 1, size)]
    for d, k, c in forms(cap):
        t = valuation(c)
        if t >= depth:
            continue
        low = initial(d, u, first)
        for root in labels(d, k, c, u, first):
            start = low+(root-low) % d
            if start >= size:
                continue
            sequence.append((start, d, 1+(size-1-start)//d))
            for i in range(start, size, d):
                counts[i][t] += 1
    return counts, sequence


def reference(u, s):
    """Factored control for every layer, direct counts and the predicted first count."""
    S = s << u
    n = 1+58*S*S
    factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
    if len(factors) == 1:
        assert factors[0] == (n, 1) and fmpz(n).is_prime()
        return Counter(), factors
    actual = Counter()
    for d in divisors(factors):
        if d <= 1 or d*d >= n:
            continue
        _, y = lift(S, d)
        actual[valuation(y)-1] += 1
    phases = [valuation(row(S, p)[2]) for p, _ in factors]
    first = min(phases)
    signed = prod(int(e % 2 == 0) if t == first else e+1
                  for t, (_, e) in zip(phases, factors))
    tau = prod(e+1 for _, e in factors)
    assert min(actual) == first
    assert 4*actual[first] == tau-signed
    assert 2*(1+sum(actual.values())) == tau
    if sum(e//2 for _, e in factors) <= 1:
        assert actual[first] % 5
    return actual, factors


def small():
    rng = Random(20261217)
    controls = queries = searches = hits = composite_hits = 0
    for u, size in ((8, 8), (9, 16), (10, 32)):
        depth = u-1
        counts, seq = grouped(u, 1, size, depth)
        bits = []
        for i, profile in enumerate(counts):
            s = 1+6*i
            S = s << u
            expected = Counter(valuation(y)-1 for x, y in points(S) if x != 1)
            assert expected == reference(u, s)[0]
            assert profile == [expected[t] for t in range(depth)]
            assert max(expected, default=-1) < depth
            for h in range(1, depth+1):
                assert coefficient(u, s, h) == sum(profile[:h])
                controls += 1
            bits.append((1+sum(profile)) % 2)

        def query(a, b, left, right):
            nonlocal queries
            result = interval(seq, size, a, b, left, right)
            expected = sum(bits[i] for i in range(size) if left <= (a*i+b) % size < right)
            assert result == expected % 2
            queries += 1
            return result

        for _ in range(32):
            maps = [(rng.randrange(1, size, 2), rng.randrange(size)) for _ in range(5)]
            out, calls = locate(query, size, maps)
            searches += 1
            assert calls <= size.bit_length()+2
            if out is not None:
                assert bits[out]
                n = 1+58*((1+6*out) << u)**2
                is_prime = fmpz(n).is_prime()
                assert (pow(3, (n-1)//2, n) == n-1) == is_prime
                hits += 1
                composite_hits += not is_prime
    print("Coefficients, raw queries, searches, returns, composite returns",
          controls, queries, searches, hits, composite_hits)


def empirical():
    """Small factored sample with the pool's exact multiplier rule."""
    stats = Counter()
    lost = Counter()
    odd = Counter()
    hidden = Counter()
    five = Counter()
    for u in range(18, 22):
        for i in range(1024):
            s = FIRST+6*i
            assert 29*s*s < 2 << (2*u)
            profile, factors = reference(u, s)
            stats["labels"] += 1
            if not profile:
                stats["prime"] += 1
                continue
            stats["composite"] += 1
            stats["extras"] += sum(profile.values())
            stats["repeats"] += any(e > 1 for _, e in factors)
            stats["first_even"] += profile[min(profile)] % 2 == 0
            stats["first_zero_mod5"] += profile[min(profile)] % 5 == 0
            for h in range(1, 9):
                omitted = sum(num for t, num in profile.items() if t >= h)
                lost[h] += omitted
                odd[h] += omitted % 2
                hidden[h] += min(profile) >= h
                five[h] += all(num % 5 == 0 for t, num in profile.items() if t < h)
    print("Small sample", dict(stats))
    for h in range(1, 9):
        print("H, omitted, parity flips, no retained point, all zero mod 5",
              h, lost[h], odd[h], hidden[h], five[h])


def fourth_power():
    """Search one lifted 31^4 progression for a counterexample to unconditional mod 5."""
    u, d = 34, 31**4
    r = int(fmpz(-pow(58*pow(4, u, 31), -1, 31)).sqrtmod(31))
    t = (r-FIRST)*pow(6, -1, 31) % 31
    for j in range(1, 4):
        t = next_root(t, 31**j, 31, u, FIRST)
    for index in range(t, SIZE, d):
        s = FIRST+6*index
        counts, factors = reference(u, s)
        if (31, 4) in factors and counts[0] and counts[0] % 5 == 0:
            print("First mod-5 miss, u, index, s, factors and counts",
                  u, index, s, factors, dict(counts))
            return
    raise AssertionError("Expected a first-layer miss")


def unit_bound():
    """Bound d/phi(d) for any admissible form row through the target square root."""
    bound = 1 << 25
    sieve = bytearray([1])*(bound//2)
    sieve[0] = 0
    for p in range(3, isqrt(bound)+1, 2):
        if sieve[p//2]:
            start = p*p//2
            sieve[start::p] = bytes((len(sieve)-1-start)//p+1)
    scale = 1 << 42
    count = cost = 0
    for r in range(1, 232, 2):
        if fmpz(-232).jacobi(r) != 1:
            continue
        flags = sieve[r//2::116]
        index = flags.find(b"\x01")
        while index >= 0:
            p = 232*index+r
            cost += (scale-1)//(p-1)+1
            count += 1
            index = flags.find(b"\x01", index+1)
    assert sieve.count(1) == 2_063_688 and count == 1_031_763
    log_bound = arb(cost)/scale+arb(U+32)/(bound*25)
    assert log_bound.exp() < arb("2.734")
    print("Split primes, upper numerator, ratio bound", count, cost, log_bound.exp())


def presence_floor():
    """Quadratic lower minorants of the indicator of a nonempty integer count."""
    for h in range(7):
        assert h*(5-h) <= 6*(h > 0)
        assert h*(7-h) <= 12*(h > 0)
    estimates = []
    for slope, denom, left, right in (
        (4, 6, Fraction(3, 2), Fraction(20, 11)),
        (6, 12, Fraction(20, 11), Fraction(11, 5)),
    ):
        for mean in (left, right):
            estimates.append((slope*mean-Fraction(11, 10)*mean**2)/denom)
    assert min(estimates) == Fraction(47, 80)
    return min(estimates)


def budgets():
    # Outward bounds on pi, ln(2) and sqrt(58) keep the model arithmetic rational.
    assert U+32 == 166_096_435
    harmonic = 1+83_048_218*Fraction(694, 1000)
    binary_errors = 4*2*Fraction(22, 7)*SIZE*harmonic/(Fraction(761, 100)*(1 << 60))
    r = 1-Fraction(1, 2)*Fraction(5, 8)**4
    local = tail(17)
    v = Fraction(1125, 10**10)
    raw_error = SQUARES*v+(ELIGIBLE+SQUARES)*(local**2/2+local/LIMIT**2+v*local+tail(64))
    binary_floor = r*Fraction(869, 1500)-raw_error-binary_errors
    assert binary_floor > Fraction(1, 2)
    print("60-layer binary loss, floor", float(binary_errors), float(binary_floor))
    # Central binomial lower bound on the number of primes in (2^62, 2^63).
    m = 1 << 62
    lower = Fraction(2*m, 3*63)-Fraction(64, 63)-isqrt(2*m)-1
    assert lower > 48*10**15
    collision = Fraction(ELIGIBLE*(U+32), 62*48*10**15)
    thin = Fraction(8*ELIGIBLE*2*164, 2**39-1)
    rare = ELIGIBLE*(local**2/2+local/LIMIT**2)
    presence = presence_floor()
    print("Word collision, thin-prime hits, square exceptions",
          float(collision), float(thin), float(rare))
    for name, error in (("all", collision), ("39 word", thin+collision), ("39 mod 5", thin+rare)):
        floor = presence-error/2
        assert floor > Fraction(1, 2)
        print("Screen, one-finalist lower bound", name, float(floor))
    seconds = 365*86400-2*2_300_000-1000
    print("Seconds per binary query, surviving label, label-layer",
          seconds/29, seconds/ELIGIBLE, seconds/ELIGIBLE/39)


def late_semiprimes():
    """Wider multipliers deliberately constructed to defeat each proposed truncation."""
    for h, c, u, i in ((39, 7, 106, 181), (60, 83, 155, 20)):
        p = 1+58*(c << h)**2
        assert fmpz(p).is_prime()
        s = c*pow(2, h-u, p) % p
        s += p*((1-s)*pow(p, -1, 6) % 6)+6*i*p
        assert s % 6 == 1 and 29*s*s < 2 << (2*u)
        S = s << u
        n = 1+58*S*S
        q, rem = divmod(n, p)
        assert not rem and p != q and fmpz(q).is_prime()
        x, y = lift(S, p)
        assert x != 1 and x*x+58*y*y == n and valuation(y) == h+1
        assert row(S, p) == (1, 1, c << h, -1)
        assert pow(3, (n-1)//2, n) != n-1
        print("Only occupied layer, u, s, bit length", h, u, s, n.bit_length())


def timings():
    for u in (13, 16, 19, 22):
        start = process_time()
        count = coefficient(u, 1, u-1)
        cost = process_time()-start
        assert count == sum(reference(u, 1)[0].values())
        print("u, extra points, coefficient CPU", u, count, round(cost, 6))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    unit_bound()
    budgets()
    small()
    empirical()
    fourth_power()
    late_semiprimes()
    timings()
    print("CPU seconds", round(process_time()-start, 4))
