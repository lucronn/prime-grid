"""Compare the affine word test with an exponent-only return check."""
from collections import Counter
from hashlib import sha256
from math import lcm, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz
from gmpy2 import gcd, powmod
import numpy as np

from grid_census import CURRENT, extended_labels, range_data
from grid_census_wordtest import coefficients, cunningham, individual, prize_pairs


def bad_seeds(p):
    """Test every word by propagation of the original two affine equations."""
    e, s = coefficients(p)
    t = s * pow(e, -1, p) % p
    m = 2**p-1
    color = bytearray([255])*m
    conflicts = set()
    for seed in range(1, m):
        if color[seed] != 255:
            continue
        color[seed] = 0
        orbit = [seed]
        failed = False
        for x in orbit:
            for y, delta in ((2*x % m, 1), (3*x % m, t)):
                wanted = (color[x]+delta) % p
                if color[y] == 255:
                    color[y] = wanted
                    orbit.append(y)
                elif color[y] != wanted:
                    failed = True
        if failed:
            conflicts.update(orbit)
    return conflicts


def p_free(n, p):
    while n % p == 0:
        n //= p
    return n


def power_blocks(p, factors):
    """Exact sizes of the bad subgroups from a completely listed control."""
    m = 2**p-1
    assert prod(factors) == m
    e, s = coefficients(p)
    t = s * pow(e, -1, p) % p
    powers = Counter(factors)
    # Use the table only to propose a period. Reaching 1 below certifies
    # the period modulo the full input even for unproved large cofactors.
    period = lcm(*(q**(a-1)*(q-1) for q, a in powers.items()))
    free = p_free(period, p)
    y = powmod(3, free, m) * (1 << (-t*free % p)) % m
    blocks = []
    while y != 1:
        assert period % p == 0
        period //= p
        for j in range(1, p):
            size = int(gcd(m, y-(1 << j)))
            if size > 1:
                assert size < m and gcd(size, m//size) == 1
                blocks.append(size)
        y = powmod(y, p, m)
    assert m % prod(blocks) == 0
    return sorted(blocks)


def exact_checks():
    observed = {11: 110, 23: 178526, 29: 3422}
    checked = Counter()
    for p, factors, partial in cunningham():
        if p < 5 or partial or coefficients(p)[0] == 0:
            continue
        m = 2**p-1
        blocks = power_blocks(p, factors)
        count = sum(size-1 for size in blocks)
        if p <= 19:
            actual = bad_seeds(p)
            expected = {j for size in blocks for j in range(m//size, m, m//size)}
            assert actual == expected
            print("Propagated p, conflicting seeds, all seeds", p, count, m-1)
        if p in observed:
            assert count == observed[p]
            print("p, block sizes, conflicts", p, blocks, count)
        if not blocks:
            assert individual([p]) == [p]
            checked["prime"] += 1
            continue
        assert individual([p]) == []
        least = min(factors)
        assert count <= least + m//least - 2
        checked["composite"] += 1
        checked["joint blocks"] += sum(d not in factors for d in blocks)
        checked["all active"] += prod(blocks) == m
        # For small fields explicitly find singleton rows at a qualifying cut.
        if p <= 127:
            width = min(least.bit_length()-1, (p-1)//4, 10)
            columns = 1 << width
            row_limit = (1 << (p-width))-1
            for column in range(columns):
                stride = m // max(blocks)
                j = pow(stride, -1, columns)*column % columns or columns
                while j < max(blocks):
                    row = j*stride // columns
                    if 0 < row < row_limit:
                        before = row*columns-1
                        after = before+columns
                        hits = sum(after//(m//d) - before//(m//d) for d in blocks)
                        if hits == 1:
                            break
                    j += columns
                assert j < max(blocks)
                checked["singleton columns"] += 1
    print("Complete controls", dict(checked))
    assert checked == {"prime": 13, "composite": 202, "joint blocks": 4,
                       "all active": 200, "singleton columns": 13_220}


def reject(p, length):
    """Use only p and a fixed test length. A False result is inconclusive."""
    m = 2**p-1
    y = powmod(3, p_free(length, p), m)
    common = gcd(m, powmod(y, p, m)-1)
    if common == m:
        return "mixed" if y.bit_count() != 1 else None
    return "proper" if common > 1 else None


def direct():
    labels = [p for p in range(5, 1500) if fmpz(p).is_prime()]
    primes = individual(labels)
    assert len(labels) == 237 and len(primes) == 13
    for bound in (1, 32, 128, 512, 1024, 1500, 2048, 4096):
        length = lcm(*range(1, bound+1))
        result = {p:reject(p, length) for p in labels}
        assert all(result[p] is None for p in primes)
        mixed = [p for p in labels if result[p] == "mixed"]
        ordinary = sum(result[p] == "proper" for p in labels)
        print("Bound, proper, mixed", bound, ordinary, mixed)
        if bound == 1500:
            assert ordinary == 144 and mixed == [11, 23, 29, 37, 47, 53]
    length = lcm(*range(1, 1501))
    timings = []
    for _ in range(3):
        start = process_time()
        survivors = [p for p in labels if reject(p, length) is None]
        cut = process_time()
        assert individual(survivors) == primes
        checked = process_time()
        assert individual(labels) == primes
        end = process_time()
        timings.append((cut-start, checked-start, end-checked))
    print("Median CPU ms for screen, screen with LL, standalone LL",
          *(round(1000*median(column), 3) for column in zip(*timings)))


def projection():
    pairs = prize_pairs()
    assert len(pairs) == 3895 and len({p for p, _ in pairs}) == 3212
    assert all(fmpz(q).is_prime() and pow(2, p, q) == 1 for p, q in pairs)
    deep = [(p, q) for p, q in pairs if q > 2**76]
    assert len(deep) == 170 and len({p for p, q in deep}) == 169
    for bound in (1, 32, 128, 512, 1024, 1500, 2048, 2286, 2287, 4096):
        length = lcm(*range(1, bound+1))
        hits = [(p, q) for p, q in pairs if powmod(3, p*length, q) == 1]
        high = [(p, q) for p, q in hits if q > 2**76]
        if bound == 1500:
            assert len(hits) == 2150 and len({p for p, q in hits}) == 1922
        if bound <= 2286:
            assert not high
        if bound == 2287:
            assert high == [(335068417, 234200069014715403992137)]
            assert length.bit_length() == 3299
        print("Bound, bits, pairs, parents, high pairs", bound, length.bit_length(),
              len(hits), len({p for p, q in hits}), len(high))


def census():
    ns, levels, legacy, _ = range_data()
    ps, bits = extended_labels(ns, levels, legacy)
    assert sha256(ps.astype("<u4")).hexdigest() == (
        "2790562c747e6e7b0054112f1de70ab4cefaf7f29b69e273be6886fa96684f11")
    assert np.all(ps > 4*bits) and min(bits) == 76
    assert bits[ps.searchsorted(CURRENT)] == 82 and CURRENT in ps
    scale = 1 << int(max(bits))
    units = sum(int(n)*(scale >> int(b)) for b, n in zip(*np.unique(bits, return_counts=True)))
    print("Archive, minimum bits, current bits", len(ps), min(bits), bits[ps.searchsorted(CURRENT)])
    print("Sum of 2^(-depth)", units/scale)
    print("Union bound for a year of 10^12 uniform seed checks/s at minimum depth",
          365*86400*10**12/2**76)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    direct()
    projection()
    exact_checks()
    census()
    print("CPU seconds", process_time()-start)
