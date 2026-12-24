"""Exact support of shifted output flags and a conditional screen-survival bound."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path
from struct import pack

from flint import fmpz, nmod
from gmpy2 import mpz, powmod, powmod_base_list

from prime_thirteen_directions import STEP
from structure import primes_through, progression_primes


N = 1 << 21
STRIDE = 8*N
LIMIT = 1 << 44
WHEEL = 3*5*7*11
QUOTAS = (F(1_548_532, 4_093_353), F(1, 20))


def footprints():
    # P is 5 mod 6. Exclude the center and sites eliminated by 2 or 3.
    def window(rows, cols):
        return {STEP*i+j for i in range(-rows, rows+1) for j in range(-cols, cols+1)
                if (i or j) and gcd(5+j, 6) == 1}

    assert STEP == 30_030
    regions = {"line": window(6, 0), "moving-line": window(12, 0),
               "square": window(6, 6), "moving-row": window(12, 6),
               "any-position": window(12, 12)}
    assert list(map(len, regions.values())) == [12, 24, 64, 124, 224]
    square = {i*STEP+j for i in range(13) for j in range(13)}
    union = {x-y for x in square for y in square if x != y and (5+x-y) % 6 in (1, 5)}
    assert regions["any-position"] == union and not union.intersection((-2, -1, 0))
    assert max(union)-min(union) < STRIDE
    return regions


def census(primes, offsets):
    # A shift is attainable on units if (1+h)^t is either sign.
    # Only +1 is attainable in the center's sign class.
    lifts = {}
    for h in sorted(offsets):
        lifts.setdefault(abs(h+1), []).append(h)
    bases = list(map(mpz, lifts))
    print("Distinct absolute bases", len(bases))
    hits = {}
    for q in primes:
        t = (q-1)//STRIDE
        values = powmod_base_list(bases, t, q)
        for base, value in zip(lifts, values, strict=True):
            if value == 1 or value == q-1:
                for h in lifts[base]:
                    sign = -1 if h < -1 and t % 2 else 1
                    hits[q, h] = sign*value % q == 1
    return hits


def independent(offsets):
    """Prove progression primality with FLINT and test the original z^b equation."""
    primes = [q for q in range(1+STRIDE, LIMIT, STRIDE) if fmpz(q).is_prime()]
    hits = {}
    for q in primes:
        t = (q-1)//STRIDE
        multiplier = nmod(-1, q) / (nmod(4, q)**N)
        center = multiplier**t
        assert int(center) in (1, q-1)
        for h in offsets:
            sign = (multiplier*(1+h))**t
            if int(sign) in (1, q-1):
                hits[q, h] = sign == center
    return primes, hits


def small(n, q, d):
    """Count every z in a small field and classify all shifts at once."""
    b = 4*n
    t = (q-1)//(2*b)
    assert q == 2*b*t+1
    active = pow(-pow(pow(4, n, q), -1, q), t, q)
    by_output = Counter((pow(4*z**4, n, q)+1) % q for z in range(1, q)
                        if d == 2 or pow(z, (q-1)//2, q) == active)
    assert by_output.total() == d*t*b and by_output[0] == b
    for h in range(q):
        predicted = b if pow(1+h, d*t, q) == 1 else 0
        assert by_output[-h % q] == predicted

    # Observe divisibility of P-2 and P-17. Zero marks a blank.
    table = Counter()
    for value, count in by_output.items():
        key = value if value in (2, 17) else 0
        table[key, value != 0] += count
    return [(table[k, True]+table[k, False], table[k, True])
            for k in sorted({key for key, _ in table})]


def variance(size, occupied):
    assert 0 <= occupied < size-1
    return F(occupied, (size-1)**2*(size-occupied))


def exhaust(d):
    tables = [small(2, q, d) for q in (97, 193)]
    cells = [(prod(row[0] for row in pair), prod(row[1] for row in pair))
             for pair in product(*tables)]
    total, passed = map(sum, zip(*cells))
    observed = sum(F(count, total)*(F(hits*total, count*passed)-1)**2
                   for count, hits in cells)
    predicted = prod(1+variance(d*t, len(table)-1)
                     for t, table in zip((6, 12), tables, strict=True))-1
    assert predicted == observed
    for mask in range(1, 1 << len(cells)):
        count, hits = map(sum, zip(*(row for i, row in enumerate(cells) if mask >> i & 1)))
        assert (F(hits*total, count*passed)-1)**2 <= predicted*F(total-count, count)
    print("d, small variance, nonempty policies", d, observed, (1 << len(cells))-1)


def tail(first, d, sites):
    # Convex midpoint bound on blocks of WHEEL progression indices.
    allowed = sum(gcd(STRIDE*t+1, WHEEL) == 1 for t in range(first, first+WHEEL))
    assert allowed == 480
    start = F(first)-F(sites, d)-F(WHEEL, 2)
    assert start > 0
    return F(allowed*sites, 2*WHEEL*d**3)/start**2


def ppm_upper(v, f):
    """Ceiling of 10^6 sqrt((1/f-1) v/(1-v)) to 15 places after the decimal."""
    assert 0 < v < 1
    square = 10**42*(1/f-1)*v/(1-v)
    top = isqrt((square.numerator-1)//square.denominator)+1
    assert (top-1)**2 < square <= top**2
    return f"{top//10**15}.{top%10**15:015d}"


def report(regions, primes, hits):
    for low, high in ((24, 32), (32, 40), (40, 44)):
        band = [q for q in primes if 1 << low <= q < 1 << high]
        print("Band, q count and SHA-256", low, high, len(band),
              sha256(b"".join(pack("<Q", q) for q in band)).hexdigest())
        for name, shifts in regions.items():
            rows = [(q, h) for q, h in hits if 1 << low <= q < 1 << high and h in shifts]
            print(name, "unit and center-sign pairs", len(rows), sum(hits[row] for row in rows))
    for (q, h), active in sorted(hits.items()):
        print("Possible q, shift, same sign", q, h, active)
    for name, shifts in regions.items():
        for d in (2, 1):
            occupied = Counter((q-1)//STRIDE for (q, h), active in hits.items()
                               if q > 1 << 40 and h in shifts and (d == 2 or active))
            head = sum(variance(d*t, count) for t, count in occupied.items())
            v = head+tail(LIMIT//STRIDE, d, len(shifts))
            deep = tail(1 << 60, d, len(shifts))
            print(name, "d, head, 40-bit ppm by quota, deep ppm by quota", d, head,
                  *(ppm_upper(x, f) for x in (v, deep) for f in QUOTAS))


def inventory(path, hits):
    """Look only for the single feasible shifted value on the public rows."""
    from gfn_family_four_even_census import REFERENCE
    from gfn_family_four_even_order import load

    (q, h), = hits
    assert (q, h) == (9_856_144_637_953, -60_048) and not hits[q, h]
    live = load(path, "<u8", REFERENCE[40][2])
    assert len(live) == 4_093_353 and (live % 3 != 0).all()
    desired = -1-h
    first = [z for z in memoryview(live) if powmod(2*z*z, 2*N, q) == desired]
    target = nmod(desired, q)/(nmod(4, q)**N)
    other = [z for z in memoryview(live) if nmod(z, q)**(4*N) == target]
    assert first == other
    print("Neighbor flags among physical rows", len(first), first)
    primes = primes_through(1_000_000)
    passed = Counter()
    for z in first:
        assert (pow(4*z**4, N, q)+1+h) % q == 0
        divisor = next((p for p in primes if (pow(4*z**4, N, p)+1+h) % p == 0), None)
        print("Neighbor of z, first obstruction through one million", z, divisor)
        for cut in (3, 719, 1_000_000):
            if divisor is None or divisor > cut:
                passed[cut] += 1
    for cut in (3, 719, 1_000_000):
        k = passed[cut]
        bounds = [k*max(f, 1-f) for f in QUOTAS]
        print("Neighbor cut, flags and extra expected hits at most", cut, k, *bounds)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", nargs="?", type=Path, help="Optional public 40-bit inventory")
    args = parser.parse_args()
    for d in (2, 1):
        exhaust(d)
    regions = footprints()
    offsets = regions["any-position"]
    primes = progression_primes(STRIDE, LIMIT-1)
    hits = census(primes, offsets)
    print("Progression primes and possible pairs", len(primes), len(hits))
    assert (primes, hits) == independent(offsets)
    report(regions, primes, hits)
    if args.live:
        inventory(args.live, hits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all field and likelihood checks")
    main()
