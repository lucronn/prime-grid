"""Small-prime census, triple certificate and translated-grid bounds."""

from collections import Counter
from math import comb, gcd, isqrt, lcm, prod
from subprocess import check_output
from sys import argv

from class_slopes import LIMIT, precision
from dyadic import N_BITS
from eta import SUPPLY
from overlap_check import factor
from structure import primes_through


E = (N_BITS-3)//2
WIDTH = 127


def prime_scan(executable):
    triple, eligible = {}, {}
    for line in check_output([executable, "--scaled"], text=True).splitlines():
        category, *fields = line.split()
        if category in ("triple", "eligible"):
            p, i = map(int, fields)
            assert (-pow(2, E, p)) % p == i
            target = triple if category == "triple" else eligible
            assert p not in target
            target[p] = i
        else:
            print(line)
    prefix = {p: (-pow(2, E, p)) % p for p in primes_through(1 << 20)[1:]}
    assert {p: i for p, i in prefix.items() if i <= 3} == {
        p: i for p, i in triple.items() if p <= 1 << 20}
    assert {p: i for p, i in prefix.items() if i <= WIDTH and p > WIDTH} == {
        p: i for p, i in eligible.items() if p <= 1 << 20}
    assert {p: i for p, i in eligible.items() if i <= 3} == {
        p: i for p, i in triple.items() if p > WIDTH}
    print("triple residues", triple)
    print("large eligible count, sum", len(eligible), sum(eligible))
    return triple, eligible


def triple_test(primes):
    # k = d*v^2, where d must be 19 mod 24 (local square at two and k=1 mod 3).
    kernels = [1]
    for p in primes:
        if p != 3:
            kernels += [p*d for d in kernels if d*p <= LIMIT]
    admissible = [d for d in kernels if d % 24 == 19]
    values = [d*v*v for d in admissible for v in range(1, isqrt(LIMIT//d)+1) if v % 3]
    print("squarefree products, admissible, possible k", len(kernels), len(admissible),
          len(values))
    used = []
    for p in primes_through(257)[2:]:
        if not values:
            break
        t = pow(2, E, p)
        squares = {a*a % p for a in range(p)}
        def passes(k):
            f = prod((1+2*k*i*i)*t+i for i in (1, 2, 3))
            return (2*k*t*f) % p in squares
        values = [k for k in values if passes(k)]
        used.append((p, len(values)))
    print("auxiliary prime, survivors", used)
    assert not values


def nonunit_check():
    """Exact order conditions for i=1,2. A progression may include composites."""
    primes = primes_through(isqrt(E+1))
    assert factor(E+1, primes) == [(11, 1), (15099673, 1)]
    assert factor(E, primes) == [(2, 1), (47, 1), (277, 1), (6379, 1)]
    small = Counter()
    for i in (1, 2):
        exponent = E+2-i
        odd = exponent if i == 1 else exponent//2
        orders = [1]
        for p, power in factor(odd, primes):
            assert power == 1
            orders += [v*p for v in orders]
        for part in orders:
            h = i*part
            if h < 28:
                continue
            stride = lcm(2*h, 6 if i == 1 else 24)
            ceiling = 2*LIMIT if i == 1 else 8*LIMIT//7
            candidates = range((LIMIT//stride+1)*stride+1, ceiling+1, stride)
            small[i] += len(candidates)
            if h <= 554:
                # A prime here divides 2^h+1. Any such prime above LIMIT
                # would also divide the following gcd of the full list.
                modulus = (1 << h)+1
                remainder = 1
                for j in range(0, len(candidates), 128):
                    remainder = remainder*prod(candidates[j:j+128]) % modulus
                divisor = gcd(remainder, modulus)
                assert divisor < LIMIT
                print("order half, candidates, gcd", h, len(candidates), divisor)
            else:
                assert all(pow(2, exponent, p) != p-1 for p in candidates)
    print("order progressions checked", dict(small))


def divisors(value):
    for d in range(1, isqrt(value)+1):
        if value % d == 0:
            yield d
            if d*d != value:
                yield value//d


def reducible(width):
    """All k with any rational root, by (vi−w)(vi+w)=2b(b+1)/d."""
    primes = primes_through(2*width+2)
    hits = set()
    for b in range(1, width+1):
        constant = 2*b*(b+1)
        for d in divisors(constant):
            if any(e > 1 for _, e in factor(d, primes)):
                continue
            quotient = constant//d
            for a in divisors(quotient):
                other = quotient//a
                if a > other or (a+other) % 2:
                    continue
                vi = (a+other)//2
                for i in divisors(vi):
                    k = d*(vi//i)**2
                    if i <= width and k <= LIMIT:
                        hits.add((k, i, b))
    return hits


def exceptions():
    hits = reducible(WIDTH)
    for k, i, b in hits:
        root = isqrt(k*k*i*i-2*k*b*(b+1))
        assert root*root == k*k*i*i-2*k*b*(b+1)
    direct = set()
    for k in range(1, 513):
        for i in range(1, 16):
            for b in range(1, 16):
                delta = k*k*i*i-2*k*b*(b+1)
                if delta >= 0 and isqrt(delta)**2 == delta:
                    direct.add((k, i, b))
    assert direct == {(k, i, b) for k, i, b in hits if k <= 512 and max(i, b) <= 15}
    # Independent divisor identity: r=(ki−sqrt(delta))^2/(4k) divides C^2.
    other = set()
    for b in range(1, WIDTH+1):
        c = b*(b+1)//2
        for r in divisors(c*c):
            if r > c:
                continue
            for i in divisors(r+c):
                if i <= WIDTH:
                    q = (r+c)//i
                    k, rest = divmod(q*q, r)
                    if rest == 0 and k <= LIMIT:
                        other.add((k, i, b))
    assert other == hits
    admitted = {k for k, _, _ in hits if k % 3 == 1 and k & (k-1)}
    assert all(k not in admitted for k, _, b in hits if b <= 2)
    print("reducible triples, direct cases, distinct k, ordinary upper",
          len(hits), len(direct), len({k for k, _, _ in hits}), len(admitted))
    return len(admitted)


def subset_bound(count, size):
    """Largest m with C(m,size) <= count."""
    low, high = size, 2*size
    while comb(high, size) <= count:
        high *= 2
    while high > low+1:
        mid = (high+low)//2
        if comb(mid, size) > count:
            high = mid
        else:
            low = mid
    assert comb(low, size) <= count < comb(low+1, size)
    return low


def signature_bound(primes, size):
    # Each product of size multipliers has at most 28*size log2 bits.
    # Floor 8 log2(p) by exact arithmetic and count the possible supports.
    capacity = 8*28*size
    counts = [1]+[0]*capacity
    for p in primes:
        weight = (p**8).bit_length()-1
        for j in range(capacity, weight-1, -1):
            counts[j] += counts[j-weight]
    return sum(counts)


def grid_bounds(large, exceptional):
    small = len(primes_through(WIDTH))-3
    dimension = small+len(large)
    common = lcm(*range(1, WIDTH+2))
    simple = precision((dimension+1)*WIDTH, common, 36)
    assert simple < E
    print("linear-only dimension, bits, max lift", dimension, simple,
          SUPPLY/(SUPPLY-dimension))
    # Also give a bound using one large-pair reduction, independent of the
    # observed sparsity of primes below 2^14.
    grouped = len(primes_through(2**14))-3
    grouped_bits = precision(2*(grouped+1)*WIDTH, common, 36)
    assert grouped_bits < E
    print("grouped bound, bits", grouped+sum(p > 2**14 for p in large), grouped_bits)
    degree = 2*WIDTH*(WIDTH+1)+WIDTH
    size = 10
    bits = precision(2*size*degree, common, 40)
    assert bits < E
    assert 131**4 > LIMIT
    sparse = sum(comb(len(large), j) for j in range(3*size+1))
    signatures = signature_bound(large, size)
    assert signatures <= sparse
    mixed = subset_bound(signatures << small, size)
    pivot_count = subset_bound(1 << small, size)
    bound = mixed+pivot_count*WIDTH+exceptional
    print("twenty grids bits, sparse cap, signatures", bits,
          subset_bound(sparse << small, size), signatures)
    print("mixed, pivots, pure quadratic cap, total, max lift", mixed, pivot_count,
          pivot_count*WIDTH, bound, SUPPLY/(SUPPLY-bound))
    assert bound*10 < SUPPLY


if __name__ == "__main__":
    triple_primes, large_primes = prime_scan(argv[1])
    triple_test(triple_primes)
    nonunit_check()
    grid_bounds(large_primes, exceptions())
