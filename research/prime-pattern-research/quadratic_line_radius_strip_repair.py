"""Pairwise uniform thinning by correcting the struck CRT coordinates."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import comb, gcd, isqrt, prod
from operator import xor
from time import process_time

from flint import arb, ctx, fmpz

from quadratic_line_radius_bilateral import positive_parity
from quadratic_line_radius_moments import response_prices
from quadratic_line_radius_strip import DEBIT, EPS, P as FLOOR, UPPER, W, WideCircle
from quadratic_line_radius_strip_cells import SCALE, bit_count, shift_product, split_blocks
from quadratic_line_radius_strip_direct import interval, rounded_down


N = 2**20
CAP = 2**21
LO, HI = F(".76788"), F(".77061")
CUTOFF = 2**26


def sieve_size():
    started = process_time()
    bound = (1, 1, 0)
    lower = upper = SCALE
    count = 0
    for block in split_blocks(N, CUTOFF):
        denominator = prod(block)
        numerator = prod(q-2 for q in block)
        lower = lower*numerator//denominator
        upper = (upper*numerator+denominator-1)//denominator
        bound = shift_product(bound, denominator)
        count += len(block)
    assert count == 494573+494894+494342+494856-41003
    assert LO < F(lower, SCALE) <= F(upper, SCALE) < HI
    assert bit_count(bound) < 47_708_000
    lam = -(arb(lower)/SCALE).log()
    assert lam < arb(".265")
    assert F(count, 2**22)+F(".265")/2 < 1
    assert bit_count(bound)+2**21+22 < 82_292_758-150
    print("Primes, P bits, s lower/upper at 10^24, CPU",
          count, bit_count(bound), lower, upper, process_time()-started)
    return F(lower, SCALE), F(upper, SCALE)


def budget():
    assert F(10, 2**128)+F(CAP, 2**152) < EPS
    mean = 5*N*F(".265")
    failure = mean/(CAP-mean)**2
    assert failure < F(".000003")
    print("Expected digits upper, cap risk, maximum random bytes",
          float(mean), float(failure), 10*82_292_888//8+CAP*32)
    level = 16_895_000
    assert 82_292_758-47_708_000-2*level-50 > 600
    prime_cap = F("7.696031554")/(LO*F(".31161166")*(level-20)*F(".693147"))
    assert prime_cap+F(1, 2**600) < F("2.75e-6")
    return failure+EPS


def schedule(calls, low, high, sampler_loss):
    left, right = FLOOR/high, UPPER/low
    lengths = (N,)*calls
    debit = calls*N*DEBIT/low+sampler_loss
    simple = interval(lengths, left, left)-debit
    # Short intervals near the lower endpoint prevent unnecessary slack.
    grid = [left+(right-left)*j/512 for j in range(513)]
    bound = min(interval(lengths, a, b) for a, b in zip(grid, grid[1:]))-debit
    relaxed = bound-calls*N*DEBIT
    print("Calls, lower endpoint, interval, relaxed, price",
          calls, rounded_down(simple), rounded_down(bound), rounded_down(relaxed),
          response_prices(N*calls, calls))
    if calls == 5:
        assert relaxed > F(1, 2)
    else:
        assert simple < F(1, 2)


def shifted(j, p, replacement, modulus):
    unit = modulus//p
    delta = (replacement-j)*pow(unit, -1, p) % p
    return (j+unit*delta) % modulus


def options(j, modulus, forbidden):
    """Scaled probabilities with common denominator product(p-2)."""
    mass = {j: 1}
    for p, roots in forbidden.items():
        if j % p in roots:
            mass = {shifted(z, p, r, modulus): value
                    for z, value in mass.items() for r in range(p) if r not in roots}
        else:
            mass = {z: (p-2)*value for z, value in mass.items()}
    return mass


def pair_law(modulus, forbidden):
    base = prod(p-2 for p in forbidden)
    allowed = {j for j in range(modulus) if all(j % p not in roots
                                                for p, roots in forbidden.items())}
    images = [options(j, modulus, forbidden) for j in range(modulus)]
    assert all(sum(row.values()) == base and row.keys() <= allowed for row in images)
    # Independent corrections act by a product kernel on each original pair.
    target = (base*modulus//len(allowed))**2
    total = Counter()
    for first, second in product(images, repeat=2):
        for u, weight in first.items():
            for v, other in second.items():
                total[u, v] += weight*other
    assert len(total) == len(allowed)**2 and set(total.values()) == {target}
    for i, j in combinations(range(4), 2):
        seen = bytearray(modulus**2)
        for b in range(modulus):
            for a in range(modulus):
                index = (a+i*b) % modulus * modulus + (a+j*b) % modulus
                assert not seen[index]
                seen[index] = 1
        assert all(seen)
    # Sharing one allowed digit on two strikes increases equality probability.
    for p in forbidden:
        shared = F(1, p-2)+F(4, p*p)*(1-F(1, p-2))
        equal = sum(1 if x in forbidden[p] and y in forbidden[p] else
                    F(1, p-2) if x in forbidden[p] or y in forbidden[p] else int(x == y)
                    for x, y in product(range(p), repeat=2))/p**2
        assert shared == equal > F(1, p-2)
    assert gcd(7, modulus) > 1
    print("Q, sampled pairs, repaired pairs, reduced integer mass",
          modulus, 6*modulus**2, len(total), target)


def word(tags, flags):
    return reduce(xor, (t for t, f in zip(tags, flags) if f), 0)


def toy_labels():
    field = WideCircle()
    alpha = field.norm_one(2)
    tags = [field.power(alpha, k) for k in range(8)]
    stats = Counter()
    for a in (7, 9, 11, 13):
        x = 1 << a
        m = x-1
        factors = [p for p in (7, 17) if m % p]
        period = prod(factors)
        cofactor = isqrt(x-2)//period+1
        while gcd(cofactor, 210*period) != 1:
            cofactor += 1
        q = cofactor*period

        def label(j):
            y = 2*j+1
            if y >= q:
                y -= 2*q
            return m*m-x*y*y

        values = [label(j) for j in range(q)]
        flags = [positive_parity(v) if v > 0 else 0 for v in values]
        assert flags == flags[::-1]
        for v, bit in zip(values, flags):
            if v > 0:
                prime = pow(2, (v-1)//4, v) == v-1
                assert prime == bool(fmpz(v).is_prime())
                assert not prime or bit
                stats["positive residues"] += 1
        roots = {p: {j for j in range(p) if label(j) % p == 0} for p in factors}
        assert all(len(r) == 2 for r in roots.values())
        for start, step in product(range(q), (0, 1, 3, 7, 17, q//2, q-1)):
            indices, repaired = [], []
            for i in range(8):
                j = (start+step*i) % q
                z, count = j, 0
                for p in factors:
                    if j % p in roots[p]:
                        allowed = [r for r in range(p) if r not in roots[p]]
                        z = shifted(z, p, allowed[(i+start+step) % len(allowed)], q)
                        count += 1
                assert all(z % p not in roots[p] for p in factors)
                assert all(z % p == j % p for p in factors if j % p not in roots[p])
                assert (z-j) % cofactor == 0 and (z != j) == bool(count)
                stats["multiple strikes"] += count > 1
                indices.append(j)
                repaired.append(z)
            plain = word(tags, [flags[j] for j in indices])
            filtered = word(tags, [flags[j] and j == z for j, z in zip(indices, repaired)])
            delta = word(tags, [flags[z] and j != z for j, z in zip(indices, repaired)])
            answer = word(tags, [flags[z] for z in repaired])
            assert answer == filtered ^ delta
            assert plain ^ answer == word(tags, [flags[j] ^ flags[z]
                                                  for j, z in zip(indices, repaired)])
            stats["words"] += 1
            stats["changed from filtered"] += filtered != answer
            stats["plain differs from filtered"] += plain != filtered
            actual = [i for i, z in enumerate(repaired) if flags[z]]
            if len(actual) in (1, 2):
                decoded = field.decode_tags(answer)
                assert [i for i, tag in enumerate(tags) if tag in decoded] == actual
                stats["decoded"] += 1
    print("Small signed controls", dict(stats))
    assert stats["multiple strikes"] and stats["changed from filtered"] and stats["decoded"]


if __name__ == "__main__":
    ctx.prec = 144
    ctx.threads = 1
    lo, hi = sieve_size()
    cost = budget()
    schedule(5, LO, HI, cost)
    for count in (4, 5):
        schedule(count, lo, hi, cost)
    for modulus in (35, 77, 385):
        forbidden = {7: {1, 6}}
        if modulus == 385:
            forbidden[11] = {2, 9}
        pair_law(modulus, forbidden)
    toy_labels()
