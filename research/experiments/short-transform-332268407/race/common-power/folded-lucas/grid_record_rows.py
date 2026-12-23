"""Check inverse-paired rows on full progressions and on the finite linear grid."""
from collections import Counter
from hashlib import sha256
from math import gcd, prod

from flint import ctx, fmpz
import numpy as np

from grid_record_character import chi3, chi12, divisors
from grid_record_linear import CUTOFFS, MASK_SHA, RECORD, S, SIZE, small_primes

LIMIT = (1 << 21) - 1
NEW_SHA = "d9ec16c104235a5bca63a67171cdb5c84b02c5df99e620f5bca23461a4758de6"


def prime_in_class(a, modulus):
    assert gcd(a, modulus) == 1
    while not fmpz(a).is_prime():
        a += modulus
    return a


def progression_witnesses(p):
    """Construct one semiprime for each pair other than the fixed points."""
    step = 24*p*p
    start = 1 + 16*p*p
    count = 0
    for r in range(2, p-1):
        inverse = pow(r, -1, p)
        if r > inverse:
            continue
        u0 = 1 + 24*((r-1)*pow(24, -1, p) % p)
        u = prime_in_class(u0, 24*p)
        v = prime_in_class(start*pow(u, -1, step) % step, step)
        n = u*v
        assert u != v and n >= start and n % step == start
        ds = divisors([(int(q), e) for q, e in fmpz(n).factor()])
        for m, chi in ((1, chi12), (2, chi3)):
            rows = [0]*p
            for d in ds:
                rows[d % p] += chi(d)
            assert rows[r] == 1 and rows[inverse] == -1
            assert sum(map(abs, rows)) == 2
            total = sum(chi(d)*d**m for d in ds) % p
            assert total == (r**m-inverse**m) % p != 0
        count += 1
    assert count == (p-3)//2
    print("Modulus, witnessed inverse pairs", p, count)


def shift_witness():
    """Force both neighboring rows to vanish, isolating one middle pair."""
    p = 7
    step = 24*p*p
    start = 1 + 16*p*p
    target, modulus = start, step
    neighbors = ((-1, 337), (1, 673))
    for offset, prime in neighbors:
        assert fmpz(prime).is_prime() and prime % (24*p) == 1
        power = prime**p
        value = prime**(p-1) - offset*step
        target += modulus*((value-target)*pow(modulus, -1, power) % power)
        modulus *= power
    assert gcd(target, modulus) == 1
    u = prime_in_class(1 + 24*pow(24, -1, p), 24*p)
    v = prime_in_class(target*pow(u, -1, modulus) % modulus, modulus)
    n = u*v
    assert n % modulus == target and n % step == start
    assert u % p == 2 and v % p == 4 and v % 24 == 17
    for offset, prime in neighbors:
        adjacent = n + offset*step
        assert adjacent % prime**p == prime**(p-1)
        for chi in (chi3, chi12):
            local = [0]*p
            for i in range(p):
                local[pow(prime, i, p)] += chi(prime**i)
            assert local == [0, p, 0, 0, 0, 0, 0]
    print("Middle semiprime, neighboring zero offsets", n, neighbors)


def rational_checks():
    """Compare all small signed fractions to literal divisor rows at 80 labels."""
    p = (1 << 31) - 1
    size = 32
    count = 80
    assert 8*size**3*8*(3*count-1) < p
    fractions = [(x, y, x*pow(y, -1, p) % p)
                 for x in range(1, size+1) for y in range(1, size+1)
                 if gcd(x, y) == 1]
    for j in range(count):
        n = 1 + 8*(3*j+2)*p*p
        all_factors = [(int(q), e) for q, e in fmpz(n).factor()]
        ds = divisors(all_factors)
        by_residue = {}
        for d in ds:
            by_residue.setdefault(d % p, set()).add(d)
        for x, y, r in fractions:
            expected = set()
            if y == 1 and n % x == 0:
                expected.add(x)
            if x == 1 and n % y == 0:
                expected.add(n//y)
            assert by_residue.get(r, set()) == expected
            assert p-r not in by_residue
        factors = [(q, e) for q, e in all_factors if 5 <= q <= 31]
        y = prod(q**e for q, e in factors)
        small = divisors(factors)
        for m, chi in ((1, chi12), (2, chi3)):
            paired = sum(chi(d)*(d**m-pow(d, -m, p)) for d in small)
            signed = sum(chi(d)*d**m for d in small)
            assert (paired - (1-chi(y)*pow(y, -m, p))*signed) % p == 0
    print("Labels, signed fractional rows per label", count, 2*len(fractions))


def strip(modulus):
    """First index where the linear label is zero modulo a prime or its square."""
    stride = pow(2, S, modulus)*(pow(2, RECORD, modulus)-1)**2 % modulus
    first = (-2 - pow(stride, -1, modulus))*pow(3, -1, modulus) % modulus
    expanded = (pow(2, S + 2*RECORD, modulus)
                - pow(2, S + RECORD + 1, modulus) + pow(2, S, modulus))
    assert (1 + (3*first + 2)*expanded) % modulus == 0
    return first


def mask_hash(mask):
    blocks = sha256()
    chunk = 1 << 22
    array = np.frombuffer(mask, dtype=np.uint8)
    for first in range(0, SIZE, chunk):
        blocks.update(np.packbits(array[first:first+chunk] == 1, bitorder="little"))
    return blocks.hexdigest()


def finite_rows():
    """Keep each singleton type once, and store full factor sets only for collisions."""
    assert SIZE == 1 << 26 and 3*SIZE-1 < 1 << 28
    assert 3 + 3*25_548_893 + S + 28 < RECORD
    cutoff = CUTOFFS[-1]
    mask = bytearray([1])*SIZE
    for q in small_primes(cutoff):
        if q > 3:
            first = strip(q)
            mask[first::q] = bytes(1 + (SIZE-1-first)//q)
    assert mask.count(1) == 8_154_009
    assert mask_hash(mask) == MASK_SHA

    # 0 was already removed. 1 survives. 2 has one new hit. 3 has at least two.
    update = bytes([0, 2] + [3]*254)
    rows = []
    tested = 0
    for q in small_primes(LIMIT):
        if q <= cutoff:
            continue
        tested += 1
        first = strip(q)
        hits = mask[first::q]
        if hits.count(0) < len(hits):
            rows.append((q, first))
            mask[first::q] = hits.translate(update)
    assert tested == 73_586 and len(rows) == 73_322
    assert mask.count(1) == 7_766_054 and mask_hash(mask) == NEW_SHA

    singletons = set()
    collisions = {}
    for q, first in rows:
        hits = mask[first::q]
        if 2 in hits:
            singletons.add(q)
        if 3 in hits:
            for i, state in enumerate(hits):
                if state == 3:
                    collisions.setdefault(first+i*q, []).append(q)
        square_hit = strip(q*q)
        assert q*q > SIZE and (square_hit >= SIZE or not mask[square_hit])

    counts = Counter(map(len, collisions.values()))
    counts[1] = mask.count(2)
    assert counts == {1: 378586, 2: 9210, 3: 158, 4: 1}
    assert len(collisions) == mask.count(3)
    types = singletons.union(prod(qs) for qs in collisions.values())
    assert len(singletons) == 73_226 and len(types) == 82_595
    assert max(types) < 1 << 84
    assert collisions[62_932_364] == [1065131, 1301323, 1511743, 1746007]
    print("Primes tested, nonempty rows", tested, len(rows))
    print("Hit multiplicities, removals, survivors", sorted(counts.items()),
          sum(counts.values()), mask.count(1))
    print("Singleton types, all nonempty types", len(singletons), len(types))
    print("Survivor mask SHA-256", NEW_SHA)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    for prime in (7, 31, 127):
        progression_witnesses(prime)
    shift_witness()
    rational_checks()
    finite_rows()
