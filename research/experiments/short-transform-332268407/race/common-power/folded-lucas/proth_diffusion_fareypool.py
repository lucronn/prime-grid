"""Batch the complete determinant-58 tests over a fresh multiplier interval."""

from collections import Counter
from hashlib import sha256
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareywhole import pairs, points
from proth_diffusion_squarerange import prime_table


U = 166_096_403
SIZE = 1 << 26
FIRST = 6*512+1
LIMIT = 1 << 17


def forms(limit):
    """One row for each pair of opposite roots of 58*S² + 1 modulo d."""
    for g in (1, 29):
        w = 58//g
        for b in range(1, isqrt(limit//g)+1, 2):
            base = g*b*b
            for c in range(1, isqrt((limit-base)//w)+1):
                d = base+w*c*c
                if d % 29 and gcd(b, c) == 1:
                    yield d, g*b, c


def labels(d, k, c, u, first):
    """The two label residues modulo d, obtained without factoring d."""
    s = c*pow(k*pow(2, u, d), -1, d) % d
    inv = pow(6, -1, d)
    return (s-first)*inv % d, (-s-first)*inv % d


def initial(d, u, first):
    """First nonnegative label with d below the square root."""
    bound = isqrt((d*d)//58)
    if bound.bit_length() <= u:
        return 0
    return max(0, ((bound >> u)-first)//6+1)


def short_pairs(u, first, size):
    """Small complete control, one row for every nontrivial divisor pair."""
    top = (first+6*(size-1)) << u
    cap = isqrt(58*top*top)
    found = [[] for _ in range(size)]
    for d, k, c in forms(cap):
        lo = initial(d, u, first)
        for residue in labels(d, k, c, u, first):
            for i in range(lo+(residue-lo) % d, size, d):
                found[i].append(d)
    return found


def controls():
    total = extra = raw_false = primitive_hits = 0
    for u in range(3, 9):
        first, count = 1, 64
        values = short_pairs(u, first, count)
        for i, ds in enumerate(values):
            s = first+6*i
            S = s << u
            n = 1+58*S*S
            expected = [d for d in pairs(S) if 1 < d and d*d < n]
            assert sorted(ds) == expected
            primitive = 1+sum(gcd(d, n//d) == 1 for d in ds)
            raw = 1+len(ds)
            prime = bool(fmpz(n).is_prime())
            if 29*s*s < 2 << (2*u):
                assert (primitive % 2 == 1) == prime
                assert (pow(3, (n-1)//2, n) == n-1) == prime
                primitive_hits += prime
            else:
                assert (primitive % 2 == 1) == (len(fmpz(n).factor()) == 1)
            if u <= 5:
                points_found = list(points(S))
                assert len(points_found) == raw
                assert sum(gcd(*pt) == 1 for pt in points_found) == primitive
            total += 1
            extra += len(ds)
            raw_false += raw % 2 and not prime
    print("Labels, nontrivial divisor pairs, raw false hits, verified Proth primes",
          total, extra, raw_false, primitive_hits)


def expected_roots(d, table):
    """Local root counts by prime splitting, with unique odd prime-power lifts."""
    count = 1
    while d > 1:
        p = table[d]
        if pow(-58, (p-1)//2, p) != 1:
            return 0
        count *= 2
        while d % p == 0:
            d //= p
    return count


def target():
    table = prime_table(LIMIT)
    live = bytearray([1])*SIZE
    distinct = set()
    counts = Counter()
    hits = prime_hits = 0
    odd_cells = 0
    for d, k, c in forms(LIMIT):
        assert initial(d, U, FIRST) == 0
        r, t = labels(d, k, c, U, FIRST)
        subtotal = 0
        for i in (r, t):
            assert (d, i) not in distinct
            distinct.add((d, i))
            counts[d] += 1
            s = FIRST+6*i
            assert (1+29*pow(2, 2*U+1, d)*s*s) % d == 0
            term = (SIZE-1-i)//d+1
            subtotal += term
            if table[d] == d:
                assert fmpz(d).is_prime()
                prime_hits += term
                live[i::d] = bytes(term)
        # Both progressions lose the same number of complete periods.
        assert subtotal % 2 == ((r < SIZE % d) ^ (t < SIZE % d))
        hits += subtotal
        odd_cells += subtotal % 2
    for d in range(3, LIMIT+1, 2):
        assert counts[d] == expected_roots(d, table)
    survivors = live.count(1)
    print("Denominators, opposite root pairs, odd pair totals, all incidences",
          len(counts), len(distinct)//2, odd_cells, hits)
    print("Prime incidences, eliminated, survivors", prime_hits, SIZE-survivors, survivors)
    print("Survivors by eighth", [live.count(1, i*(SIZE//8), (i+1)*(SIZE//8)) for i in range(8)])
    # Cross-check the sieve at the interval boundaries and on a sparse fixed grid.
    primes = [p for p in range(3, LIMIT+1, 2) if table[p] == p]
    powers = [(p, 58*pow(4, U, p) % p) for p in primes]
    for i in [0, SIZE-1]+[j*1_032_443 for j in range(1, 66)]:
        square = (FIRST+6*i)**2
        assert live[i] == all((1+c*square) % p for p, c in powers)
    digest = sha256(live).hexdigest()
    print("Byte sieve SHA-256", digest)
    return survivors, primes, digest


def independent(digest):
    """Sieve by modular square roots of the original polynomial at each prime."""
    live = bytearray([1])*SIZE
    for p in range(5, LIMIT+1, 2):
        if p == 29 or not fmpz(p).is_prime():
            continue
        value = -pow(29*pow(2, 2*U+1, p), -1, p) % p
        if pow(value, (p-1)//2, p) == 1:
            r = int(fmpz(value).sqrtmod(p))
            for s in (r, -r):
                start = (s-FIRST)*pow(6, -1, p) % p
                live[start::p] = bytes((SIZE-1-start)//p+1)
    assert sha256(live).hexdigest() == digest
    assert live.count(1) == 19_616_945
    return live


def model(survivors, primes):
    """Bound the polynomial constant with the known L(1,chi) and an absolute tail."""
    ctx.prec = 128
    correction = arb(1)
    live_rate = arb(1)
    for p in primes:
        chi = int(fmpz(-58).jacobi(p))
        if p == 29:
            continue
        if chi == 1:
            live_rate *= 1-arb(2)/p
        correction *= 1-arb(chi)/((p-1)*(p-chi))
    # At 29 the polynomial is 1 and the local factor is 29/28.
    center = arb(232).sqrt()/arb.pi()*correction*29/28
    bound = arb(2)/(LIMIT-1)
    low, high = center*(-bound).exp(), center*bound.exp()
    last = FIRST+6*(SIZE-1)
    assert 29*FIRST**2 > 3*SIZE and 29*last**2 < 2**63
    min_log = arb(2*U+1)*arb(2).log()+arb(29*FIRST**2).log()
    max_log = arb(2*U+1)*arb(2).log()+arb(29*last**2+1).log()
    print("Decimal digit limits", int((min_log/arb(10).log()).floor().unique_fmpz())+1,
          int((max_log/arb(10).log()).floor().unique_fmpz())+1)
    print("Constant, local live fraction", low, high, live_rate)
    print("Expected hits, whole interval", SIZE*low/max_log, SIZE*high/min_log)
    print("Expected hits, adjusting for observed survivors",
          survivors*low/(live_rate*max_log), survivors*high/(live_rate*min_log))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    after = process_time()
    survivors, primes, digest = target()
    done = process_time()
    independent(digest)
    check = process_time()
    model(survivors, primes)
    print("CPU seconds for controls, sieve, check, model", round(after-start, 4),
          round(done-after, 4), round(check-done, 4), round(process_time()-check, 4))
