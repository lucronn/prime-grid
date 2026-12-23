"""Check simultaneous small real cyclotomic restrictions on the Pell grid."""
from collections import Counter
from hashlib import sha256
from itertools import product
from math import gcd, lcm, prod
from secrets import randbits
from time import process_time

from flint import ctx, fmpz, fmpz_poly, nmod_poly

from grid_pell_six import FIRST, S, WIDTH, primes_through, value
from grid_reciprocal_conic_bounds import prime_count

CAP = 1 << 32
SMALL = 1 << 16
DRAWS = 1 << 15
TARGET = 1 << 25


def lucas(t, exponent, modulus):
    """Trace of a power of a determinant-one matrix of trace t."""
    a, b = 2, t
    for bit in bin(exponent)[2:]:
        middle = (a*b-t) % modulus
        if bit == "1":
            a, b = middle, (b*b-2) % modulus
        else:
            a, b = (a*a-2) % modulus, middle
    return a


def norm(t, q, modulus):
    a, b = 2, t
    total = 1
    for _ in range(q//2):
        total += b
        a, b = b, (t*b-a) % modulus
    return total % modulus


def strip(n, q):
    while not n % q:
        n //= q
    return n


def reduced():
    labels = [value(u) for u in range(1, 141, 10)]
    modulus = prod(labels)
    bound = lcm(*(n*n-1 for n in labels))
    orders = [q for q in primes_through(320) if q >= 17 and bound % q == 0]
    common = bound
    for q in orders:
        common = strip(common, q)
    starts = [lucas(t, common, modulus) for t in (3, 4)]
    matches = {}
    for q in orders:
        tail = strip(bound, q)//common
        traces = [lucas(t, tail, modulus) for t in starts]
        matches[q] = gcd(modulus, prod(norm(v, q, modulus) for v in traces))
    hits = []
    for i, n in enumerate(labels):
        group = [q for q in orders if matches[q] % n == 0 and n % q]
        if not group:
            continue
        combined = prod(group)
        terms = [(combined//q)*pow(combined//q, -1, q) for q in group]
        residues = [sum(t*s for s, t in zip(signs, terms)) % combined
                    for signs in product((-1, 1), repeat=len(group))]
        smallest = min(r for r in residues if r > 1)
        if smallest*smallest > n:
            hits.append(n)
            print("Reduced certificate, u, orders, signs, smallest divisor",
                  n, 1+10*i, group, [n % q for q in group], smallest)
    assert hits == [n for n in labels if fmpz(n).is_prime()]
    print("Reduced batch, orders, modulus bits, shared exponent bits",
          len(labels), len(orders), modulus.bit_length(), common.bit_length())


def pair_bound():
    assert (FIRST+10*(WIDTH-1))**2 < 2**61
    assert 11*2**(2*61)*3_628_800*2**(10+25*61) < 2**1683
    x = fmpz_poly([0, 1])

    def d(a):
        y = x*a
        return (y*y-1)*(y**3-y+1)

    for u, v in ((1, 11), (21, 51), (FIRST, FIRST+10*(WIDTH-1))):
        a, b = u*u, v*v
        resultant = int(d(a).resultant(d(b)))
        assert resultant
        for s in range(0, 121, 4):
            shared = gcd(value(u << s)**2-1, value(v << s)**2-1)
            assert 11*a*b*resultant % strip(shared, 2) == 0


def roots(q):
    scale = 22*pow(2, 2*S, q) % q
    x = nmod_poly([0, 1], q)
    y = scale*x*x
    label = 1+2*y*(y*y-1)
    poly = label*label-1
    found = {int(r) for r, _ in poly.roots()}
    assert len(found) == poly.gcd(x.pow_mod(q, poly)-x).degree()
    inv = pow(10, -1, q)
    for r in found:
        assert value(r*pow(2, S, q) % q)**2 % q == 1
        first = (r-FIRST)*inv % q
        yield from range(first, WIDTH, q)


def confidence():
    low = prime_count(SMALL)
    population = prime_count(CAP)-low
    required = TARGET//32-low
    # A grid-wide union bound, using log(2) < 0.694.
    exponent = 31*DRAWS*required*1000//(32*population*694)
    print("Small primes, sample space, required hits in population, error bits",
          low, population, required, exponent-5*5-25)
    assert exponent-5*5-25 >= 180
    for threshold in (TARGET, 88_132_874, 110_730_871):
        k = 1
        while k*threshold-k*(k-1)//2*1683 <= 32*(population+low):
            k += 1
        print("Bit threshold, deterministic maximum exceptions", threshold, k-1)


def sample():
    counts = Counter()
    digest = sha256()
    for _ in range(DRAWS):
        while True:
            q = 2*randbits(31)+1
            if q > SMALL and fmpz(q).is_prime():
                break
        digest.update(q.to_bytes(4, "little"))
        counts.update(roots(q))
    print("Draws, total marks, count histogram, draw SHA-256",
          DRAWS, sum(counts.values()), sorted(Counter(counts.values()).items()),
          digest.hexdigest())
    assert max(counts.values(), default=0) <= 5


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    reduced()
    pair_bound()
    confidence()
    sample()
    print("CPU seconds", process_time()-start)
