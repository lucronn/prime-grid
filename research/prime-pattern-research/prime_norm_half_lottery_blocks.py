"""High-index summation, low carry, and concentration on extended rows."""

from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cache, reduce
from itertools import product
from math import gcd, isqrt, prod
from operator import xor

from prime_norm_half_lottery_cut import coefficient
from prime_norm_half_lottery_relabel import unaries
from prime_norm_prefix import H
from structure import primes_through
from theta_decode import Field


def selected(total, target):
    return int(total & target == target)


def reduced(x, y, block, size, target):
    left, u = divmod(x, block)
    right, v = divmod(y, block)
    count = size//block
    low = selected(u+v, target)
    upper = selected(u+v, target+block)
    middle = left+right == count-1
    adjacent = left+right == count-2
    corner = left+right == 2*count-2
    return (middle*low, middle*upper, adjacent*upper, corner*upper)


def monomials():
    stats = Counter()
    for size, blocks, base, rows in product((32, 64, 128, 256), (4, 8), (1, 2), (2, 4, 8)):
        block = size//blocks
        if base*rows > block:
            continue
        target = block-1-base*(rows-1)
        full = size-block+target
        wanted = {size-1-base*t for t in range(rows)}
        for x, y in product(range(size), repeat=2):
            assert selected(x+y, full) == ((x+y) % size in wanted)
            parts = reduced(x, y, block, size, target)
            assert reduce(xor, parts) == selected(x+y, full)
            stats["missing cancellation"] += parts[1]
            stats["missing carry"] += parts[2]
            stats["missing corner"] += parts[3]
            # Move each band to the bottom, with the opposite shift on x.
            length = block-base*(rows-1)
            transfer = -(y % block//length)*length
            shifted = reduced((x-transfer) % size, (y+transfer) % size, block, size, target)
            assert not any(shifted[1:])
            assert shifted[0] == selected(x+y, full)
            stats["terms"] += 1
    assert all(stats[k] for k in ("missing cancellation", "missing carry", "missing corner"))
    print("monomials", dict(stats))


def low_product(field, left, right, block, target):
    return coefficient(field, left, right, 2*block, target)


def contractions():
    field = Field(4)
    tag = field.generator()
    stats = Counter()
    for size in (32, 64, 128, 256):
        left, right = unaries(3*size)
        for blocks, base, rows in product((4, 8), (1, 2), (2, 4, 8)):
            block = size//blocks
            if base*rows > block:
                continue
            top = block-1-base*(rows-1)
            target = size-block+top
            for odd, shift in product((1, 3, 5, 7), (0, size-3)):
                lhs = [((odd*f+shift) % size, field.power(tag, f)) for f, _, _ in left]
                rhs = [((odd*g+size-1-shift) % size, field.power(tag, g)) for g, _ in right]
                raw = coefficient(field, lhs, rhs, size, target)
                lcols, rcols = defaultdict(list), defaultdict(list)
                for tape, columns in ((lhs, lcols), (rhs, rcols)):
                    for x, weight in tape:
                        columns[x//block].append((x % block, weight))
                result = 0
                for j, items in lcols.items():
                    for k in {(blocks-1-j) % blocks, (blocks-2-j) % blocks}:
                        if k not in rcols:
                            continue
                        weight = low_product(field, items, rcols[k], block, block+top)
                        if j+k == blocks-1:
                            weight ^= low_product(field, items, rcols[k], block, top)
                        hits = []
                        for (x, u), (y, v) in product(items, rcols[k]):
                            if selected((j+k)*block+x+y, target):
                                hits.append(field.mul(u, v))
                        assert weight == reduce(xor, hits, 0)
                        assert 0 <= len(hits)-int(bool(weight)) <= len(hits)*(len(hits)-1)
                        stats["pairs"] += 1
                        stats["many cancel"] += int(bool(hits) and not weight)
                        stats["hits"] += len(hits)
                        stats["productive"] += bool(weight)
                        result ^= weight
                assert result == raw
                stats["weighted"] += 1
    assert stats["many cancel"]
    print("contraction", dict(stats))


@cache
def divisors(n):
    return [j for j in range(1, n+1) if n % j == 0]


@cache
def mobius(n):
    primes = [p for p in primes_through(n) if n % p == 0]
    return (-1)**len(primes) if prod(primes) == n else 0


@cache
def ramanujan(n, x):
    return sum(j*mobius(n//j) for j in divisors(gcd(n, x)))


def phi(n):
    return sum(gcd(n, j) == 1 for j in range(n))


def chi(n):
    return (0, 1, -1)[n % 3]


def correlations():
    stats = Counter()
    for modulus in (5, 7, 11, 35, 55, 77, 385):
        units = [gcd(i, modulus) == 1 for i in range(modulus)]
        scale = Fr(modulus, sum(units))**2
        joint = [sum(units[x] and units[(x+h) % modulus] for x in range(modulus)) *
                 scale/modulus for h in range(modulus)]
        for h, actual in enumerate(joint):
            via_sum = sum(Fr(ramanujan(d, h), phi(d)**2) for d in divisors(modulus))
            assert actual == via_sum
        peak = prod(1+Fr(p, (p-1)**2) for p in primes_through(modulus) if modulus % p == 0)
        for width, shift in product(range(1, 21), range(14)):
            avg = sum((width-abs(h))*joint[(shift+h) % modulus]
                      for h in range(1-width, width))/width**2
            assert avg <= 1+(peak-1)/width
            stats["prime averages"] += 1
    for p, power in product((5, 7, 11), range(1, 5)):
        modulus = p**power
        ratio = Fr(chi(p), p)
        for order in range(power+1):
            x = p**order
            # Finite divisibility terms followed by an exact geometric tail.
            value = sum(chi(p)**j for j in range(order+1))
            if order == power:
                value += chi(p)**order*ratio/(1-ratio)
            via_sum = sum(Fr(chi(d)*ramanujan(d, x), d) for d in divisors(modulus))
            assert value*(1-ratio) == via_sum
            stats["prime powers"] += 1
    for modulus in (5, 7, 25, 35, 49, 55, 125):
        weights = [sum(Fr(chi(d)*ramanujan(d, x), d) for d in divisors(modulus))
                   for x in range(modulus)]
        assert sum(weights) == modulus and min(weights) >= 0
        for h in range(modulus):
            direct = sum(w*weights[(i+h) % modulus] for i, w in enumerate(weights))/modulus
            formula = sum(Fr(ramanujan(d, h), d*d) for d in divisors(modulus))
            assert formula == direct
            radical = sum(Fr(ramanujan(d, h), d*d) for d in divisors(modulus) if mobius(d))
            stats["radical errors"] += formula != radical
            stats["weighted shifts"] += 1
    assert stats["radical errors"]
    # The gap can add more powers of a prime already fixed to a unit.
    # Count only local conditions on the first and second labels.
    for fixed, fresh, gap, column in product((5, 7), (11, 13), (1, 2), (0, 3)):
        step = 96*fixed**2
        second_step = step*fixed**gap*fresh**2
        displacement = step*gap+96*64*column
        first_class = next(x for x in range(1, fixed) if (x+displacement) % fixed)
        values = [first_class+step*j for j in range(fresh**2)]
        assert all(gcd(x*(x+displacement), fixed) == 1 for x in values)
        assert all((x+displacement+second_step) % (fixed*fresh) ==
                   (x+displacement) % (fixed*fresh) for x in values)
        viable = sum((x*(x+displacement)) % fresh != 0 for x in values)
        ratio = Fr(viable, (fresh-1)**2)
        assert ratio == 1+Fr(ramanujan(fresh, displacement), (fresh-1)**2)
        stats["shared step"] += 1
    for n in range(1, 4097):
        rest, witness, singles = n, 1, []
        for p in primes_through(isqrt(n)):
            order = 0
            while rest % p == 0:
                rest //= p
                order += 1
            if order == 1:
                singles.append(p)
            else:
                witness *= p**(order//2)
        if rest > 1:
            singles.append(rest)
        witness *= prod(singles[:len(singles)//2])
        assert witness*witness <= n
        assert len(divisors(n)) <= 2*len(divisors(witness))**2
    print("correlations", dict(stats))


def physical():
    k = H//2
    d, guard = 110_731_001, 835_582
    width, virtual_bits = 11_000_000, 80_000
    assert Fr(6*guard*(guard-1), 2**26) > 90_000*Fr(".69315")
    assert d-4+virtual_bits < k
    length, slopes = 178_011_516, 178_011_480
    second = k+30+virtual_bits+2+width-slopes
    first = k+30+virtual_bits+25+width-length
    assert max(first, second) < -834_000
    assert k-17-(guard+2)-2*(virtual_bits+25)-4 > 165_000_000
    wheel = Fr(31, 3)/(1-Fr(3201, 2**25-1))
    assert wheel < Fr("10.34") and wheel*Fr("1.12") < 12
    n = 32767
    primes = Fr(H, H-34)**2*(1+Fr(11, n))-1+Fr(1, 2**67)
    actual = (wheel-1)/n+Fr(1, 2**76)
    assert primes < Fr(".00036") and actual < Fr(".00030")
    assert 2**27*Fr(1, 2**96-1) < Fr(1, 2**68)
    assert Fr(2**433, 2**512-1)/Fr(".9")**2 < Fr(1, 2**77)
    assert (1+k*Fr(".694"))**16*(1+Fr(1, 2**100)) < 2**433
    assert n*Fr("1.30288e-8") > Fr(1, 2**12)
    assert 2*275 > 22+23+84+420
    labels = 2*(virtual_bits+15)
    distinct = 275+27+7+labels+k+width-length
    repeated = 17_200_003+k-(d-4)+labels+width-length
    carries = k+2*virtual_bits+15+width-length
    assert max(distinct, repeated, carries) < -754_000
    assert 2**67 > 8*320*10**9*365.25*86400
    print("endpoint errors", first, second, "variance", float(primes), float(actual))
    print("repeat and carry exponents", distinct, repeated, carries)
    for bits in (96, 512, 40000):
        assert (2**bits-1)*n*Fr("1.30288e-8")/2 > 2**(bits-13)
        print("free bits, lower log2 prime witnesses", bits, bits-13)
        if bits >= 512:
            assert (2**bits-1)*n*Fr(".9")/2 > 2**(bits+13)
            print("lower log2 representation witnesses", bits+13)
    for base, omitted in product((1, 2, 4), (1, 2, 3, 5)):
        block = base*2**(omitted+4)
        mask = block-1-(2**omitted-1)*base*8
        for t in range(1, 2**omitted):
            near = block-1-t*base*8
            assert near & mask == mask and near < block-1-7*base
            assert not selected(near, block-1-7*base)


if __name__ == "__main__":
    monomials()
    contractions()
    correlations()
    physical()
