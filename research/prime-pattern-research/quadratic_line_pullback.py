"""Boolean coefficient extraction on positive lines and finite seed costs."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx

from quadratic_line_bch import poly
from quadratic_line_cartier import ideal_points
from quadratic_line_cubes import B, INDEX_BITS, U, W
from quadratic_line_fourth import even_lines
from quadratic_line_start import K_BITS
from quadratic_line_start_sections import Z, exact_one, label, rank, root
from quadratic_theta_block import theta
from structure import primes_through
from theta_decode import Field


def gray(v, low):
    return v ^ ((v % (1 << low)) >> 1)


class BooleanWords:
    """Coefficient bit S represents the squarefree monomial on the subset S."""

    def __init__(self, variables, width):
        self.size = 1 << variables
        self.width = width
        self.products = 0
        self.layers = []
        for j in range(variables):
            step = 1 << j
            low = sum(1 << s for s in range(self.size) if not s & step)
            self.layers.append((low, step))

    def transform(self, value):
        for low, step in self.layers:
            value ^= (value & low) << step
        return value

    def times(self, a, b):
        if not a or not b:
            return 0
        if a == 1 or a == b:
            return b
        if b == 1:
            return a
        self.products += 1
        return self.transform(self.transform(a) & self.transform(b))

    def constant(self, value):
        return [(value >> j) & 1 for j in range(self.width)]

    def add(self, left, right):
        out = []
        carry = 0
        for x, y in zip(left, right):
            out.append(x ^ y ^ carry)
            carry = self.times(x, y) ^ self.times(x ^ y, carry)
        return out

    def multiply(self, left, right):
        result = self.constant(0)
        for j, bit in enumerate(right):
            if bit:
                row = [0]*j + [self.times(x, bit) for x in left[:self.width-j]]
                result = self.add(result, row)
        return result

    def projected(self, a, z, first, index):
        t = self.add(self.constant(first), self.multiply(index, self.constant(18)))
        d = self.multiply(t, self.constant(z))
        square = self.multiply(d, d)
        numerator = self.add(self.constant(a*a-209), self.multiply(square, self.constant(-2)))
        assert not any(numerator[:3])
        quotient = self.multiply(numerator[3:]+[0]*3, self.constant(pow(9, -1, 1 << self.width)))
        return t, square, quotient

    def values(self, word):
        values = [0]*self.size
        for j, p in enumerate(word):
            layer = self.transform(p)
            for i in range(self.size):
                values[i] |= (layer >> i & 1) << j
        return values

    def fibers(self, word):
        """Refine nonzero indicator polynomials, keeping even-support parents."""
        cells = {0: 1}
        for j, bit in enumerate(word):
            update = {}
            for r, cell in cells.items():
                high = self.times(cell, bit)
                if high:
                    update[r+(1 << j)] = high
                if cell ^ high:
                    update[r] = cell ^ high
            cells = update
            yield {r for r, cell in cells.items() if cell >> (self.size-1)}


def triangle(target, stats):
    if target < 0:
        return 0
    edge = isqrt(target//36)+1
    result = 0
    for b in range(-edge, edge+1):
        stats["b probes"] += 1
        value = target-36*b*b+20*b
        if value >= 0:
            test = 8*value+1
            result ^= isqrt(test)**2 == test
    return result


def query(line, variables, addresses, index, ring, expected, stats, quadratic):
    a, z, first, _ = line
    assert addresses == ring.values(index)
    t, square, target = ring.projected(a, z, first, index)
    tv = [first+18*i for i in addresses]
    assert ring.values(t) == tv
    assert ring.values(square) == [(z*x)**2 for x in tv]
    values = [(a*a-2*(z*x)**2-209)//72 for x in tv]
    assert ring.values(target) == values
    oracle = sum(expected[i] for i in addresses) % 2
    common = 2*(z & -z).bit_length()-1
    prior_empty = False
    for j, cells in enumerate(ring.fibers(target), 1):
        residues = Counter(v % (1 << j) for v in values)
        assert cells == {v for v, count in residues.items() if count % 2}
        if quadratic and 2*max(0, j-common) < variables:
            assert not cells
            stats["guaranteed empty"] += 1
        if prior_empty and cells:
            stats["returns"] += 1
        prior_empty = not cells
        stats["layers"] += 1
    assert sum(triangle(v, stats) for v in cells) % 2 == oracle
    stats["nontrivial products"] += ring.products
    stats["literal y probes"] += sum(isqrt((72*v+208)//8) for v in values)
    stats["literal b probes"] += sum(2*isqrt(v//36)+3 for v in values)
    counts = Counter(addresses)
    assert len(cells) == sum(v % 2 for v in counts.values())
    stats["terminal odd cells"] += len(cells)
    stats["queries"] += 1
    stats["addresses"] += len(addresses)
    stats["odd"] += oracle
    stats["early stop errors"] += variables > 0 and oracle
    wrong = [0, 0]
    for i, x in zip(addresses, tv):
        carryless = sum((x >> j & 1) << (2*j) for j in range(x.bit_length()))
        for j, s in enumerate(((first ^ (i << 1) ^ (i << 4))**2, carryless)):
            value, r = divmod(a*a-209-2*z*z*s, 72)
            if not r:
                wrong[j] ^= triangle(value, Counter())
    stats["linear carry errors"] += wrong[0] != oracle
    stats["square carry errors"] += wrong[1] != oracle


def extraction():
    rng = Random(20261218)
    field = Field(8)
    wrapped, sampled = Counter(), Counter()
    for line in even_lines():
        a, z, first, period = line
        bits = period.bit_length()-1
        width = (a*a).bit_length()+1
        expected = []
        for i in range(period):
            n = a*a-2*(z*(first+18*i))**2
            assert (n-209) % 72 == 0
            expected.append(sum(y & 1 for _, y in theta(n)) % 2)
            wrapped["direct y probes"] += isqrt((n-1)//8)
        for offset, step in ((0, 1), (period-1, 3), (period//2, 5)):
            for m in sorted({0, max(0, bits-1), bits}):
                ring = BooleanWords(m, width)
                raw = [1 << (1 << j) for j in range(m)]+[0]*(width-m)
                index = ring.add(ring.constant(offset), ring.multiply(raw, ring.constant(step)))
                index[bits:] = [0]*(width-bits)
                addresses = [(offset+step*i) % period for i in range(1 << m)]
                query(line, m, addresses, index, ring, expected, wrapped, False)
        for _ in range(4):
            coeffs = [rng.randrange(256) for _ in range(6)]
            for m in range(bits+1):
                ring = BooleanWords(m, width)
                # Compute the constant, singleton and pair coefficients directly.
                index = ring.constant(0)
                for s in range(1 << m):
                    if s.bit_count() > 2:
                        continue
                    v = s
                    term = 0
                    while True:
                        term ^= poly(field, coeffs, gray(v, 3))
                        if not v:
                            break
                        v = (v-1) & s
                    for j in range(bits):
                        index[j] |= (term >> j & 1) << s
                addresses = [poly(field, coeffs, gray(i, 3)) % period for i in range(1 << m)]
                query(line, m, addresses, index, ring, expected, sampled, True)
    for stats in (wrapped, sampled):
        assert stats["early stop errors"] and stats["linear carry errors"] and stats["square carry errors"]
    print("Wrapped coefficient checks", dict(wrapped))
    print("Quadratic coefficient checks", dict(sampled))


def projections():
    flags = cells = 0
    for j in range(1, 9):
        size = 1 << j
        triangles = [a*(a+1)//2 % size for a in range(size)]
        assert len(set(triangles)) == size
        ring = BooleanWords(j+1, 1)
        for first in range(1, 18, 2):
            fibers = [0]*size
            for i in range(2*size):
                value = i*(first+9*i)//2 % size
                fibers[value] |= 1 << i
            for value in fibers:
                assert value.bit_count() == 2 and ring.transform(value) >> (2*size-1) == 0
                flags += 1
        for b in range(size):
            shifted = {(v+36*b*b-20*b) % size for v in triangles}
            assert len(shifted) == size
            cells += size
    print("Two-preimage flags and triangle cells", flags, cells)


def gray_restriction():
    def odd_images(field, ranks, delta, low):
        counts = Counter()
        for rank in ranks:
            v = gray(rank, low)
            counts[field.mul(v, v ^ delta)] += 1
        return {x for x, c in counts.items() if c % 2}

    field = Field(8)
    failures = 0
    for n in range(1, 256):
        size = n & -n
        delta = gray(size, 3)
        images = odd_images(field, range(n), delta, 3)
        assert len(images) == size
        assert images == odd_images(field, range(n-size, n), delta, 3)
        failures += images != odd_images(field, range(n), size, 3)
    field = Field(22)
    for n in (1_873_837, 1_873_836, 1_951_424):
        size = n & -n
        delta = gray(size, 8)
        start = n//256*256-256
        images = odd_images(field, range(start, n), delta, 8)
        assert len(images) == size
        assert images == odd_images(field, range(n-size, n), delta, 8)
        print("Prefix, surviving offsets, Gray displacement", n, size, delta)
    assert failures
    print("Miniature prefixes with different images without Gray encoding", failures)


def seed_controls():
    field = Field(4)
    ring = BooleanWords(4, 4)
    marks = [sum(y % 2 for _, y in ideal_points(label(2**25-1, i))) % 2 for i in range(256)]
    assert sum(marks) == 39
    checks = terms = max_rank = 0
    for n in range(1, 16):
        size = n & -n
        delta = gray(size, 2)
        for a in range(16):
            images = [poly(field, [a, delta, 1, 0, 0, 0], gray(v, 2)) for v in range(n)]
            all_values = [sum(marks[16*h+c] for c in images) % 2 for h in range(16)]
            reduced = [sum(marks[16*h+c] for c in images[-size:]) % 2 for h in range(16)]
            assert all_values == reduced
            matrix_rank = rank(all_values, 4)
            monomials = ring.transform(sum(bit << h for h, bit in enumerate(all_values)))
            assert monomials.bit_count() >= matrix_rank
            max_rank = max(max_rank, matrix_rank)
            terms += monomials.bit_count()
            checks += 1
    print("Restricted tables, monomials, maximum rank", checks, terms, max_rank)


def sieve_controls():
    a = 2**19-1
    singles = exceptions = crossed = 0
    split = [q for q in primes_through(130) if q > 7 and q % 8 in (1, 7) and a % q]
    for q, h in product(split, range(-16, 17)):
        count = sum(label(a, i)*label(a, i+h) % q == 0 for i in range(q))
        collision = h*(2*a*a-(18*Z*h)**2) % q == 0
        assert (count < 4) == collision
        singles += count == 4
        exceptions += collision
    for primes in combinations(split[:6], 3):
        weights = {q: Q(2, q-2) for q in primes}
        ds = [(prod(s), prod(weights[q] for q in s)) for j in range(4) for s in combinations(primes, j)]
        for limit in (1, 18, 80, 200):
            short = [(d, g) for d, g in ds if d <= limit]
            pairs = sum(g*h for d, g in short for e, h in short if gcd(d, e) == 1)
            total = sum(prod(Q(4, q-4) for q in primes if d % q == 0)
                        for d, _ in ds if d <= limit**2)
            assert total >= pairs >= (1-sum(x*x for x in weights.values()))*sum(x for _, x in short)**2
    wrong = 0
    for p, q in combinations((23, 31, 47), 2):
        modulus = (p*q)**2
        for c, d in combinations((0, 2, 7, 11), 2):
            left = (root(a, p)-c)*pow(16, -1, p*p) % (p*p)
            right = (root(a, q)-d)*pow(16, -1, q*q) % (q*q)
            b = left+p*p*((right-left)*pow(p*p, -1, q*q) % (q*q))
            for r, h in product(range(8), repeat=2):
                r2 = (b-256*h) % modulus
                h2 = (b-r)*pow(256, -1, modulus) % modulus
                for index in (r2+256*h, r+256*h2):
                    assert exact_one(a, 16*index+c, p) and exact_one(a, 16*index+d, q)
                    wrong += not exact_one(a, 16*index+d, p)
                    crossed += 1
    assert wrong
    print("Four-root, exceptional, crossed-lift checks, wrong offsets", singles, exceptions, crossed, wrong)


def prices():
    r = 2*K_BITS-8
    j = r-(2*U+1)
    assert j+1 < INDEX_BITS
    assert 72*40 < 2**(4*K_BITS+1-2*r)-209
    assert 8*320*10**9*365*86400 < 2**67
    print("Live section exponent, collision log2 upper, stream-years exponent", r, 45-j, r-67)
    high = INDEX_BITS-22
    assert high % 2 == 0
    exc_bits = 2*K_BITS+1+INDEX_BITS+4*K_BITS+3
    assert Q(exc_bits, 25*(B-1)) < Q(".694")
    # exp(1.388) via ten terms and a geometric remainder starting at degree ten.
    x = Q("1.388")
    total = term = Q(1)
    for a in range(1, 11):
        term *= x/a
        total += term
    assert (total+term*x/(11-x))*Q("9.636613") < 40
    assert Q("7775734.60785")*Q(18_000_000-20, 36_000_000-20) > 3_887_000
    assert Q(3_887_000, 40) > 97_000
    assert 4*B < 5*(B-2)
    assert 72_000_000+6*25+256 < high
    pair = 1/((1-Q(5, B))*97_000**2)+Q(1, 2**256)
    assert pair < Q("1.1e-10")
    for size in (1, 4, 64):
        density = size*(Q(1, 2**24)-(size-1)*pair-Q(".000387")/W)
        assert density > Q(1, 2**25)
        coords = (high//2-1)//(60*size)
        assert coords*size < 12_610_153-(2*K_BITS+1)//26
        print("Offsets, density floor, log2 seed rank floor", size, float(density), coords-27)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    extraction()
    projections()
    gray_restriction()
    seed_controls()
    sieve_controls()
    prices()
    print("CPU excluding imports", process_time()-start)
