"""Locate up to two prime pixels by counting roots of a single polynomial."""
from collections import Counter
from itertools import count
from math import gcd, prod
from random import Random

from flint import arb, ctx, fmpz

from grid_record_level7_predict import pixels
from grid_sphere_bandrotate import candidate, certify
from grid_sphere_shortcount import R, SIZE, U, Y, lift_four, setup as base_setup, small_factors
from grid_strip_holdout import small_primes

DEPTH = 127
TRITS = 16


def address_prime(last):
    """The first prime large enough to store any pair of addresses."""
    return next(n for n in count(last*last+1) if fmpz(n).is_prime())


def setup(r, cutoff, last, depth, trits, beta, unit, shift):
    """Return A and D for N(a)=A+D*a, with a count tag and an address tag."""
    if depth % 2 != 1 or not 1 <= depth <= r:
        raise ValueError("Expected an odd depth in [1,r]")
    if not 0 < beta < 3**(trits-1) or beta % 3 == 0:
        raise ValueError("Expected a unit beta modulo 3^(trits-1)")
    t = 1 << depth
    code = 3**trits
    q = address_prime(last)
    # The original constructor targets A=-4^b. Here 1+T*A=-4^beta.
    minus_a = (1+pow(4, beta, code))*pow(t, -1, code) % code
    original_beta = lift_four(minus_a, trits)
    wheel, start, _, _ = base_setup(r, cutoff, last, trits, original_beta, 1)
    if not 0 < unit < wheel*q or gcd(unit, wheel*q) != 1:
        raise ValueError("Expected a unit modulo Wq")
    period = 2*code*wheel
    choices = (fmpz(1) << (r-11))//(period*q)-2*last-1
    if not 0 <= shift < choices:
        raise ValueError("Shift outside the common height range")
    scale = pow(2, r+10, q)
    intercept = candidate(r, 2, -3, start) % q
    lift = (-pow(t, -1, q)-intercept)*pow(scale*(period % q), -1, q) % q
    start += period*(lift+q*shift)
    step = 2*code*unit
    assert start+step*last < 1 << (r-11)
    base = candidate(r, 2, -3, start)
    stride = step << (r+10)
    assert fmpz(base) % wheel == 0 and (1+t*base) % q == 0
    assert (1+t*base+pow(4, beta, code)) % code == 0
    assert stride % code == 0 and gcd(step, wheel*q) == 1
    return base, stride


def decode(value, depth, trits, beta, size, stride, cutoff, last):
    """Return hit count, address product mod q and, for at most two, all hits."""
    t = 1 << depth
    q = address_prime(last)
    period = 3**(trits-1)
    phase = lift_four(value*value % (3*period), trits)
    hits = phase*pow(2*beta, -1, period) % period
    if pow(-1, hits, 3) != value % 3:
        hits += period
    if not hits <= size < 2*period:
        raise ValueError("Invalid count or insufficient trits")
    residue = value*pow(t*(stride % q), -hits, q) % q
    if hits > 2:
        return hits, residue, None
    addresses = sorted(int(p) for p, e in fmpz(residue).factor() for _ in range(e))
    if len(addresses) != hits or len(set(addresses)) != hits:
        raise ValueError("Inconsistent address product")
    if any(not cutoff < a <= last for a in addresses):
        raise ValueError("Address outside the selected grid")
    return hits, residue, addresses


def small_rings():
    """Enumerate both equations directly, including repeated prime factors."""
    checks = 0
    for n in range(3, 121, 2):
        for depth in (1, 3, 5, 7):
            t = 1 << depth
            high = [int(p)**e for p, e in fmpz(n).factor() if (p-1) % (2*t) == 0]
            expected = prod(1+t*pe for pe in high)
            roots = pairs = 0
            for x in range(n):
                factor = pow(x, t, n)+1
                if x*factor % n == 0:
                    roots += 1
                    pairs += sum(y*factor % n == 0 for y in range(n))
            lifted = sum(x*(pow(x, t, n*n)+1)**2 % (n*n) == 0 for x in range(n*n))
            assert lifted == pairs == expected
            assert roots == (1+t)**len(high) and roots % 3 == int(not high)
            checks += 1
    print("Direct lifted, pair and simple counts", checks)


def reduced():
    """Exercise the complete construction using small, independently checked grids."""
    r, cutoff, last, trits = 50, 11, 22, 4
    wheel = int(fmpz.primorial_ui(cutoff))//6
    q = address_prime(last)
    addresses = [a for a in small_primes(last) if a > cutoff]
    rng = Random(20261218)
    intercept = (23 << (2*r)) + (6 << r) + 1
    histogram = Counter()
    exceptions = Counter()
    for depth in (3, 7, 17):
        t = 1 << depth
        for shift in range(64):
            beta = rng.choice([b for b in range(3**(trits-1)) if b % 3])
            unit = rng.randrange(1, wheel*q)
            while gcd(unit, wheel*q) != 1:
                unit = rng.randrange(1, wheel*q)
            base, stride = setup(r, cutoff, last, depth, trits, beta, unit, shift)
            row = {a: base+stride*a for a in addresses}
            factors = Counter()
            expected = []
            for a, n in row.items():
                assert gcd(n, 6*wheel) == 1
                c = (n-intercept) >> (r+10)
                prime = bool(fmpz(n).is_prime())
                assert certify(r, 2, -3, c) == prime
                if prime:
                    expected.append(a)
                for p, e in fmpz(n).factor():
                    factors[int(p)] += e
            high = [p**e for p, e in factors.items() if (p-1) % (2*t) == 0]
            value = prod(1+t*pe for pe in high)
            if sorted(high) != [row[a] for a in expected]:
                exceptions[depth] += 1
                continue
            for trit_count in (trits, trits-1):
                result = decode(value % (q*3**trit_count), depth, trit_count,
                                beta, len(row), stride, cutoff, last)
                assert result == (len(expected), prod(expected) % q,
                                  expected if len(expected) <= 2 else None)
            histogram[len(expected)] += 1
    assert {0, 1, 2} <= histogram.keys() and exceptions[3] > 0
    print("Reduced safe grids by count, exceptional grids by depth", dict(histogram),
          dict(exceptions))


def bounds():
    q = address_prime(U)
    assert q == 47_524_000_000_000_063
    assert (3**16*q).bit_length() == 81 and (3**15*q).bit_length() == 80
    assert 2*3**14 > SIZE
    assert arb(10).log()*100_000_000 < (2*R+4)*arb(2).log()
    log_y = arb(Y).log()
    ratio = arb.const_euler().exp()*(log_y+1/(5*log_y))/3
    density = 18*ratio*q/(q-1)
    assert density < 199
    failure = SIZE*density*(1+(R+3)*arb(2).log()+2**14)/2**(DEPTH+1)
    assert failure < arb(2)**-71
    print("Address prime, density loss, log2 failure bound", q, float(density),
          float(failure.log()/arb(2).log()))


def collision():
    """Check a failure of reducing each input to the output modulus first."""
    r, depth, trits = 50, 17, 4
    modulus = address_prime(22)*3**(trits-1)
    labels = (13, 17, 19)
    for shift, expected, residue in ((0, [], 1), (1, [17], 5612)):
        base, stride = setup(r, 11, 22, depth, trits, 1, 1, shift)
        row = [base+stride*a for a in labels]
        assert [n % modulus for n in row] == [2339, 773, 13139]
        assert prod(row) % modulus == 12554
        assert [a for a, n in zip(labels, row) if fmpz(n).is_prime()] == expected
        factors = small_factors(row)
        high = [p**e for p, e in factors.items() if (p-1) % (2 << depth) == 0]
        assert high == [base+stride*a for a in expected]
        assert prod(1+(pe << depth) for pe in high) % modulus == residue
        assert decode(residue, depth, trits-1, 1, len(labels), stride, 11, 22)[2] == expected
        print("Shift, reduced input, root count residue and addresses", shift, 12554, residue, expected)


def full_readout():
    """Check the large tags on synthetic hit sets, without forming the product."""
    beta = 1
    base, stride = setup(R, Y, U, DEPTH, TRITS, beta, 1, 0)
    assert base.bit_length() == (base+stride*U).bit_length() == 2*R+5
    q = address_prime(U)
    low = [p for p in range(Y+1, Y+300) if fmpz(p).is_prime()][:2]
    high = [p for p in range(U, U-300, -1) if fmpz(p).is_prime()][:2]
    assert len(low) == len(high) == 2 and all(pixels(low+high).values())
    modulus = 3**TRITS*q
    base %= modulus
    stride %= modulus
    t = 1 << DEPTH
    checks = 0
    for trits in (TRITS, TRITS-1):
        for selected in ([], low[:1], high[:1], low, high, low+high):
            value = prod(1+t*(base+stride*a) for a in selected) % (3**trits*q)
            result = decode(value, DEPTH, trits, beta, SIZE, stride, Y, U)
            assert result == (len(selected), prod(selected) % q,
                              sorted(selected) if len(selected) <= 2 else None)
            checks += 1
        for hits in (3, 3**14-1, 3**14, 3**14+1, SIZE-1, SIZE):
            # A repeated address checks decoding across the odd-period boundary.
            factor = 1+t*(base+stride*low[0])
            value = pow(factor, hits, 3**trits*q)
            result = decode(value, DEPTH, trits, beta, SIZE, stride, Y, U)
            assert result == (hits, pow(low[0], hits, q), None)
            checks += 1
    print("Full-sized synthetic decodes, viewer endpoints", checks, low, high)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    small_rings()
    reduced()
    collision()
    bounds()
    full_readout()
