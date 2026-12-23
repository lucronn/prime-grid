"""Upper bounds for prime selection from a random translated square-complement band."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_level7_predict import pixels
from grid_sphere_bandtransfer import DEPTH, TOP, split_counts
from grid_translate_family import R

LOW = 1 << 25
QUERIES = 1 << 17
SHIFT_BITS = 6_450_000
SIEVE_BITS = 2_000_000


def split_sums():
    """Upper sums for 1/p on the report range and 1/(p-1) through the cutoff."""
    table = split_counts(TOP)
    table[DEPTH] = split_counts(DEPTH)[DEPTH]
    assert LOW in table and table[DEPTH][0] == 19_576_780
    knots = sorted(x for x in table if x <= DEPTH)
    scale = 1 << 64
    report = full = 0
    for lo, hi in zip(knots, knots[1:]):
        count = table[hi][0]-table[lo][0]
        full += (scale*count+lo-1)//lo
        if lo >= LOW:
            report += (scale*count+lo)//(lo+1)
    assert 1000*report < 91*scale and 1_000_000*full < 1_150_391*scale
    print("Upper sums over split primes", report/scale, full/scale)


def bounds():
    split_sums()
    chi = (0, 1, 0, -1, 0, -1, 0, 1)
    low = sum(Fraction(chi[d % 8], d) for d in range(1, 65))
    constant = sum(arb(d).log()*chi[d % 8]/d for d in range(1, 65))
    assert low-Fraction(1, 64) > Fraction(3, 5) and constant < -arb(39)/100
    assert arb.pi()**2/8 < arb(5)/4
    # The odd prime factors of any permitted displacement stride above DEPTH.
    assert DEPTH > 2**29
    mass = arb(1_150_391)/1_000_000 + arb(R)/(29*DEPTH)
    euler = arb(5)/2*(2*mass).exp()
    assert euler < arb(51)/2

    log_two = arb(2).log()
    assert QUERIES*91 < 12_000*1000 and LOW == 256*QUERIES
    assert (arb(12)/13)**1000 < arb(2)**-115
    assert 12_000*256/(255*log_two) < 17_400
    degree = 45_000
    assert (arb(1).exp()*12_000/degree)**degree < arb(2)**-20_880
    remaining = SHIFT_BITS-30*14_000
    assert remaining == 6_030_000
    crt_error_bits = remaining-42*degree-1
    assert crt_error_bits == 4_139_999
    assert (1+2*SIEVE_BITS*log_two)**6 < arb(2)**132
    assert (1+SIEVE_BITS*log_two)**2 < arb(2)**42
    assert min(20_880-132, crt_error_bits-2*SIEVE_BITS-42)-17_400 > 3300
    error = arb(2)**-3300
    prime = (arb(51)/2/(arb(3)/5*SIEVE_BITS*log_two)+error)/(1-error)
    assert prime < arb(3066)/100_000_000
    total = 13*prime+arb(2)**-114
    assert total < arb(4)/10_000
    print("Euler factor, per proposal and 13-proposal upper bounds", euler, prime, total)


def selberg_check(values):
    """Check the weights against both an exact period and a restricted viewer sample."""
    primes = (41, 47, 71, 73)
    indices = [prod(p for p, bit in zip(primes, bits) if bit)
               for bits in product((0, 1), repeat=len(primes))]
    indices = [d for d in indices if d <= 3500]
    h = {d: prod(Fraction(2, p-2) for p in primes if d % p == 0) for d in indices}
    normalizer = sum(h.values())
    weights = {}

    def density(d):
        return Fraction(2**sum(d % p == 0 for p in primes), d)

    for d in indices:
        partial = sum(h[e] for e in indices if d*e <= 3500 and gcd(d, e) == 1)
        weights[d] = int(fmpz(d).moebius_mu())*h[d]*partial/(density(d)*normalizer)
        assert abs(weights[d]) <= 1
    assert weights[1] == 1
    assert sum(weights[d]*weights[e]*density(lcm(d, e))
               for d in indices for e in indices) == 1/normalizer
    period = Fraction()
    for bits in product((0, 1), repeat=len(primes)):
        weight = prod(Fraction(2 if bit else p-2, p) for p, bit in zip(primes, bits))
        active = prod(p for p, bit in zip(primes, bits) if bit)
        period += weight*sum(weights[d] for d in indices if active % d == 0)**2
    assert period == 1/normalizer
    for n, prime in values.items():
        assert n > max(primes)
        assert sum(weights[d] for d in indices if n % d == 0)**2 >= prime
    print("Selberg indices, period mean", len(indices), float(period))


def viewer_control():
    """Run a small adaptive procedure against every residue and both mirrored pixels."""
    labels = (7, 13, 15, 19, 21)
    primes = (17, 23, 31)

    def value(j, u):
        return (1 << 29)-(1+(j << 10)-84*u)**2

    roots = {(j, p): {u for u in range(p) if value(j, u) % p == 0}
             for j in labels for p in primes}
    assert all(len(v) == 2 for v in roots.values())

    def inspect(u):
        remaining = list(labels)
        index = remaining.index(19)
        observations = []
        for _ in range(3):
            j = remaining.pop(index)
            hits = tuple((p, u % p) for p in primes if value(j, u) % p == 0)
            observations.append((j, hits))
            index = (j+sum(r for _, r in hits)) % len(remaining)
        return tuple(observations)

    period = prod(primes)
    patterns = Counter(inspect(u) for u in range(period))
    for observations, count in patterns.items():
        compatible = 1
        for p in primes:
            allowed = set(range(p))
            for j, hits in observations:
                if p in dict(hits):
                    allowed &= {dict(hits)[p]}
                else:
                    allowed -= roots[j, p]
            compatible *= len(allowed)
        assert compatible == count

    values = {value(j, u): int(fmpz(value(j, u)).is_prime())
              for j in labels for u in range(64)}
    assert len(values) == 320 and pixels(values) == values
    assert all(gcd(n, 2*3*5*7) == 1 for n in values)
    good = sum(all(n % p for p in primes) for n in values)
    picked = []
    for u in range(64):
        available = [j for j, hits in inspect(u) if not hits]
        if available:
            picked.append(value(available[0], u))
    print("CRT period and distinct transcripts", period, len(patterns))
    print("Grid labels, pass 31, primes, adaptive picks, prime picks",
          len(values), good, sum(values.values()), len(picked), sum(values[n] for n in picked))
    selberg_check(values)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    viewer_control()
    bounds()
    print("CPU seconds", process_time()-started)
