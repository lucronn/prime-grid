"""Exact field-address moments and the two-sided polynomial-seed rank check."""

from collections import Counter
from functools import reduce
from itertools import product
from math import prod
from operator import or_, xor
from random import Random
from time import process_time

from quadratic_line_bch import poly
from quadratic_line_cartier import ideal_points
from quadratic_line_cubes import INDEX_BITS
from quadratic_line_fourth import even_lines
from quadratic_line_start import K_BITS
from quadratic_line_start_sections import combine, label, root
from quadratic_theta_block import theta
from theta_decode import Field, poly_mod, powers


FIELD = Field(4)
MUL = [[FIELD.mul(a, b) for b in range(16)] for a in range(16)]
POWERS = [powers(FIELD, v, 16) for v in range(16)]


def root_product(addresses):
    """Ascending coefficients of the monic vanishing polynomial."""
    values = [1]
    for v in addresses:
        scaled = MUL[v]
        values = [scaled[a] ^ b for a, b in zip(values+[0], [0]+values)]
    return values


def address_sets():
    stats, firsts = Counter(), Counter()
    packed = [sum(x << (4*j) for j, x in enumerate(row)) for row in POWERS]
    for mask in range(1, 1 << 16):
        points = [v for v in range(16) if mask >> v & 1]
        n = len(points)
        coeffs = root_product(points)
        bits = reduce(xor, (packed[v] for v in points))
        sums = [(bits >> (4*j)) & 15 for j in range(16)]
        t = next(j for j, s in enumerate(sums) if s)
        assert t < n
        if n <= 8:
            firsts[t] += 1
        # Reversed polynomial times the power-sum series, through order 15.
        for j in range(16):
            value = sums[j]
            for i in range(1, min(n, j)+1):
                value ^= MUL[coeffs[n-i]][sums[j-i]]
            assert value == (coeffs[n-j] if j <= n and (n-j) % 2 else 0)
        flat = n & (n-1) == 0 and all(mask >> (x ^ y ^ points[0]) & 1
                                       for x in points for y in points)
        sparse = all(not c or not j & (j-1) for j, c in enumerate(coeffs))
        assert flat == sparse
        if flat:
            assert t == n-1 and sums[t] == coeffs[1]
            stats["flats"] += 1
            stats["top term needed"] += n > 1
        else:
            stats["nonflat derivative failures"] += t != n-1 or sums[t] != coeffs[1]
        stats["sets"] += 1
    assert stats["nonflat derivative failures"]
    print("Address sets", dict(stats), "first powers through eight", dict(firsts))
    return firsts


def multiply(left, right):
    result = [0]*(len(left)+len(right)-1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i+j] ^= MUL[a][b]
    return result


def field_sum(h, addresses):
    modulus = root_product(addresses)
    derivative = [c if j % 2 else 0 for j, c in enumerate(modulus) if j]
    rem = poly_mod(FIELD, multiply(h, derivative), modulus)
    return rem[-1] if len(rem) == len(addresses) else 0


def interpolate(values):
    """Use the indicator 1+(X+a)^15 on GF(16)."""
    result = [0]*16
    for a, value in enumerate(values):
        if value:
            result[0] ^= 1
            for j in range(16):
                result[j] ^= POWERS[a][15-j]
    return result


def coefficients():
    rng = Random(20261218)
    stats = Counter()
    for a, z, first, period in even_lines():
        labels = []
        for i in range(period):
            n = a*a-2*(z*(first+18*i))**2
            assert n > 0
            marked = {(x, y) for x, y in ideal_points(n) if y % 2}
            assert marked == {(x, y) for x, y in theta(n) if y % 2}
            labels.append(len(marked) % 2)
        sets = [rng.sample(range(16), n) for n in range(1, 9) for _ in range(2)]
        for n in (1, 2, 4, 8):
            sets.extend([[j ^ (j >> 1) for j in range(start, start+n)]
                         for start in range(0, 16, n)])
        for addresses in sets:
            seeds = [[rng.randrange(16) for _ in range(6)]
                     for _ in range(((period-1).bit_length()+3)//4)]
            indices = [sum(poly(FIELD, row, v) << (4*j) for j, row in enumerate(seeds))
                       % period for v in range(16)]
            values = [labels[i] for i in indices]
            h = interpolate(values)
            answer = field_sum(h, addresses)
            assert answer == sum(values[v] for v in addresses) % 2
            stats["slots"] += len(addresses)
            stats["repeated draws"] += len({indices[v] for v in addresses}) < len(addresses)
            stats["odd"] += answer
            stats["queries"] += 1
        stats["labels"] += period
        stats["lines"] += 1
    assert stats["odd"] and stats["repeated draws"]
    print("Theta replay", dict(stats))


def assignments(exponent):
    """List exponents of the six seed variables and the address monomial."""
    bits = [1 << j for j in range(4) if exponent >> j & 1]
    for choices in product(range(6), repeat=len(bits)):
        terms = [0]*6
        for r, bit in zip(choices, bits):
            terms[r] |= bit
        yield tuple(terms), sum(j*b for j, b in enumerate(terms))


def prefix(digits):
    total = 0
    for j, count in enumerate(digits):
        if total < (1 << j)-1:
            return j, total
        total += 5*count*(1 << j)
    return len(digits), total


def block_checks():
    stats = Counter()
    for digits in product(range(4), repeat=6):
        lengths = []
        for b in range(6):
            rotated = digits[b:]+digits[:b]
            length, total = prefix(rotated)
            values = 1
            for j, count in enumerate(rotated):
                values = reduce(or_, (values << (v << j) for v in range(5*count+1)))
            assert (values+1) & -(values+1) == 1 << (total+1)
            lengths.append(length)
            stats["prefixes"] += 1
        if any(prefix(digits[b:]+digits[:b])[1] >= 16 for b in range(6)):
            continue
        b = lengths.index(max(lengths))
        cut = (b+lengths[b]) % 6
        rotated = digits[cut:]+digits[:cut]
        start = 0
        while start < 6:
            h = lengths[(cut+start) % 6]
            assert h <= 5 and start+h <= 6
            weight = sum(n << j for j, n in enumerate(rotated[start:start+h]))
            assert 5*weight <= min(2**h-2, 15)
            start += h
        stats["partitions"] += 1
    print("Cyclic digit controls", dict(stats))


def moment_split(t, b, c, degree, limit):
    """Return low and high digits with their common Frobenius rotation."""
    delta = (c-b) % degree
    if delta > degree//2:
        hi, lo, base = moment_split(t, c, b, degree, limit)
        return lo, hi, base
    if not delta:
        return min(t, limit), max(0, t-limit), b
    return t % (1 << delta), t >> delta, b


def exponent_checks(firsts):
    rng = Random(20261218)
    stats = Counter()
    residues, bases, seen = {}, {}, set()
    for e in range(16):
        terms = list(assignments(e))
        assert all(sum(key) == e for key, _ in terms)
        assert not seen.intersection(key for key, _ in terms)
        seen.update(key for key, _ in terms)
        residues[e] = {0 if not p else (p-1) % 15+1 for _, p in terms}
        if e:
            bases[e] = (e & -e).bit_length()-1
        seed = [rng.randrange(16) for _ in range(6)]
        expanded = [0]*16
        for key, p in terms:
            value = 1
            for x, n in zip(seed, key):
                value = MUL[value][POWERS[x][n]]
            expanded[0 if not p else (p-1) % 15+1] ^= value
        for v in range(16):
            assert poly(FIELD, expanded, v) == POWERS[poly(FIELD, seed, v)][e]
            stats["seed evaluations"] += 1
    assert len(seen) == 7**4 and 7 not in residues[1]
    for e, f in product(range(16), repeat=2):
        for t, count in firsts.items():
            if not e or not f:
                stats["one-sided omissions"] += count * (t not in residues[e | f])
                continue
            b, c = bases[e], bases[f]
            low, high, base = moment_split(t, b, c, 4, 4)
            u, v = low << b, high << c
            assert (0 if not u else (u-1) % 15+1) in residues[e]
            assert (0 if not v else (v-1) % 15+1) in residues[f]
            assert (u+v-(t << base)) % 15 == 0
            assert bool(u+v) == bool(t)
            stats["two-sided checks"] += count
    assert stats["one-sided omissions"]
    print("Digit assignments", len(seen), dict(stats))


def color_checks():
    primes = (23, 31)
    modulus = prod(primes)
    a = 2**19-1
    roots = [root(a, p) % p for p in primes]
    stats = Counter()
    for side in (2**11, 2**15):
        families = {}
        for bits in product((0, 1), repeat=2):
            r = combine(bits, primes)
            c = combine([(b-(1-bit))*pow(side, -1, p) % p
                         for p, b, bit in zip(primes, roots, bits)], primes)
            families[bits] = (range(r, side, modulus), range(c, side, modulus))
        for u, v in product(families, repeat=2):
            changed = [p for i, p in enumerate(primes) if u[i] != v[i]]
            d = prod(changed)
            rows, cols = families[u][0], families[v][1]
            for c in cols:
                failures = 0
                for r in rows:
                    n = label(a, r+side*c)
                    assert n % d == 0
                    failures += n % (d*d) == 0
                    stats["crossings"] += 1
                assert failures <= 1+side//(modulus*d)
                if d > 1:
                    stats["lift exceptions"] += failures
    assert stats["lift exceptions"]
    print("First-power colors", dict(stats))


def target():
    full, tail = divmod(INDEX_BITS, 22)
    side = (full+1)//2
    s = 1_340_000
    assert (full, tail) == (3_790_391, 6)
    assert 12_610_153-(2*K_BITS+1)//26 > s
    assert 22*(full//2) > 31*s and 2*s < 2**26
    # Exact upper bounds for block counts via (3(s+t)/t)^t.
    bounds = [0]
    for h in range(1, 22):
        t = min(2**h-2, 2**20-1)//5
        if t:
            exponent = ((3*(side+t)-1)//t).bit_length()
            assert 3*(side+t) <= t*2**exponent
            bounds.append(t*exponent)
        else:
            bounds.append(0)
    best = [0]
    for length in range(1, 23):
        best.append(max(best[length-j]+bounds[j] for j in range(1, min(21, length)+1)))
    omitted = best[-1]+22
    assert omitted < 1_300_000
    for b, c in product(range(22), repeat=2):
        for t in (0, 1, 2**20-1, 2**20, 2**21-1):
            lo, hi, base = moment_split(t, b, c, 22, 2**20)
            assert max(lo, hi) <= 2**20
            assert ((lo << b)+(hi << c)-(t << base)) % (2**22-1) == 0
            assert bool(lo+hi) == bool(t)
    print("Raw rank exponent, omitted dimension upper exponent, final rank exponent",
          s-28, omitted, s-28-1-9)


if __name__ == "__main__":
    start = process_time()
    exponent_checks(address_sets())
    block_checks()
    coefficients()
    color_checks()
    target()
    print("Process seconds", process_time()-start)
