"""Exact state packing checks for the shift-four generalized Fermat proof."""

from collections import Counter
from decimal import Decimal
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import gcd, prod

from flint import arb, ctx

from gfn_axis_separation import L, component
from gfn_discovery_batch_frontier import END, QUOTAS, eligible, panel


LIMIT = (1 << 40) - 1
BASE_MIN = 16 * 52_097_788_600
BASE_MAX = 16 * END
STATES = (81, 243, 729)
WEIGHTS = (-3, 4, -1)


def small_collisions(a, b):
    """Find the first pigeonhole collision for every ordered residue pair."""
    moduli = (a*a+1, b*b+1)
    assert gcd(a-b, moduli[0]) == 1
    assert a*a*(b+1)**2 > prod(moduli)
    probes = [(i+a*j, i+b*j) for i, j in product(range(b+1), repeat=2)]
    denoms = [(i+a*j, i+b*j) for i, j in product(range(a), repeat=2)]
    outcomes = Counter()
    for r, s in product(range(moduli[0]), range(moduli[1])):
        seen = {}
        for (c, d), (u, v) in product(denoms, probes):
            key = (u-r*c) % moduli[0], (v-s*d) % moduli[1]
            if key in seen:
                old_c, old_d, old_u, old_v = seen[key]
                h, k = c-old_c, d-old_d
                assert 0 < abs(h) < moduli[0]
                assert 0 < abs(k) < moduli[1]
                assert (u-old_u-r*h) % moduli[0] == 0
                assert (v-old_v-s*k) % moduli[1] == 0
                g, f = gcd(h, moduli[0]), gcd(k, moduli[1])
                assert g < moduli[0] and f < moduli[1]
                outcomes["unit" if g == f == 1 else "proper"] += 1
                break
            seen[key] = c, d, u, v
        else:
            raise AssertionError("missing collision")
    assert outcomes.total() == prod(moduli)
    return outcomes


def small():
    totals = Counter()
    for a, b in ((2, 3), (3, 4), (4, 5), (4, 6), (5, 6)):
        totals.update(small_collisions(a, b))
    assert totals["proper"] > 0
    print("Small residue pairs, unit denominators, compositeness",
          totals.total(), totals["unit"], totals["proper"])
    # Allowing C digits through 3 admits the difference zeta-3,
    # failing the unit test but giving no proper divisor at the first base.
    denoms = [base-3 for base in (3, 4)]
    assert [gcd(v, n) for v, n in zip(denoms, (10, 17))] == [10, 1]
    assert all((r*v) % n == 0 for r, v, n in zip((1, 0), denoms, (10, 17)))
    # A=7-zeta, C=0 shows why the ideals need to be coprime.
    assert all((7-base) % (base**2+1) == 0 for base in (2, 7))
    # Degree two, two coprime evaluation ideals. Check the sup-norm
    # bound both by multiplication and by testing all small remainders.
    tests = hits = 0
    for a, b in ((2, 3), (3, 4), (4, 6)):
        for u, v in product(range(-12, 13), repeat=2):
            if not (u or v):
                continue
            size = max(abs(u), abs(v))
            for base in (a, b):
                u, v = base*u+v, base*v-u
                assert max(abs(u), abs(v)) >= (base-1)*size
                size = max(abs(u), abs(v))
            tests += 1
        for u, v in product(range(-32, 33), repeat=2):
            if not (u or v):
                continue
            if (u+a*v) % (a*a+1) == 0 and (u+b*v) % (b*b+1) == 0:
                assert max(abs(u), abs(v)) >= (a-1)*(b-1)
                hits += 1
    print("Signed products, simultaneous nonzero remainders", tests, hits)


def head(factors):
    """Read three leading exponent bits using integer enclosures and Arb."""
    parts = sorted((p**e, p) for p, e in factors.items() if p != 2)
    core = prod(term for term, _ in parts)
    omit = sum(len(parts) >= threshold for threshold in (5, 8, 9))
    divisor = prod(component(p) for _, p in parts[omit:])
    assert divisor.bit_length() <= 369 and pow(core, L, divisor) == 0
    low = high = core
    for _ in range(23):
        low, high = low*low, high*high
        shift = max(0, high.bit_length()-512)
        low >>= shift
        high = -(-high >> shift)
    low, high = low//divisor, -(-high//divisor)
    shift = low.bit_length()-3
    leading = low >> shift
    assert high >> shift == leading
    logarithm = (L*arb(core).log()-arb(divisor).log())/arb(2).log()
    mantissa = ((logarithm-logarithm.floor())*arb(2).log()).exp()
    assert int((4*mantissa).floor().unique_fmpz()) == leading
    return leading


def pack(first, second, r, s):
    """Write A/(K-zeta) with values r and s at the two given bases."""
    assert r < s and first != second
    k, remainder = divmod(s*second-r*first, s-r)
    assert not remainder
    a = r*(k-first)
    assert a == s*(k-second)
    assert max(abs(a), abs(k)) <= LIMIT
    assert 0 < abs(k-first) <= LIMIT and 0 < abs(k-second) <= LIMIT
    return a, k


def max_carries(bases):
    return tuple((r+1)*LIMIT//(base-1) for base, r in zip(bases, STATES))


def carry_count(bases):
    """Enumerate the simultaneous relations for one coefficient of each U."""
    limits = max_carries(bases)
    assert sum(abs(w)*m for w, m in zip(WEIGHTS, limits)) < gcd(*bases)
    a, b, c = bases
    count = 0
    for u in range(-limits[0], limits[0]+1):
        for v in range(-limits[1], limits[1]+1):
            w = -3*u+4*v
            if abs(w) <= limits[2] and -3*a*u+4*b*v-c*w == 0:
                count += 1
    return count


def physical():
    xs, ys, primes = panel()
    x = min(xs)
    stride = 16*x
    heads = {y: head(xs[x]+ys[y]) for y in ys}

    @cache
    def live(y):
        return eligible(x, y, xs, ys, primes)

    def find(compatible):
        for a in ys:
            if heads[a] != 4:
                continue
            for b in ys:
                if not a < b <= a+500 or heads[b] != 5:
                    continue
                if compatible:
                    last = [b+(b-a)//3] if (b-a) % 3 == 0 else []
                else:
                    last = range(b+330, b+700)
                for c in last:
                    if heads.get(c) != 6:
                        continue
                    if not compatible and gcd(b-a, c-b) != 1:
                        continue
                    if live(a) and live(b) and live(c):
                        return a, b, c
        raise AssertionError("no witness on this x")

    used = set()
    for compatible in (False, True):
        keys = find(compatible)
        bases = tuple(stride*y for y in keys)
        used.update(bases)
        coeffs = [pack(bases[i], bases[j], STATES[i], STATES[j])
                  for i, j in combinations(range(3), 2)]
        possible = carry_count(bases)
        assert (possible > 1) == compatible
        assert (len(set(coeffs)) == 1) == compatible
        print("Compatible, x, y, max carries, scalar solutions",
              compatible, x, keys, max_carries(bases), possible)
        print("Pair witnesses (A, K)", coeffs)
        for y, target in zip(keys, STATES):
            assert x*y <= END and 3**heads[y] == target
    for base in used:
        for q in primes:
            z = base % q
            for _ in range(23):
                z = z*z % q
            assert z == pow(base, L, q) != q-1
    print("Head pairs checked, independent sieve checks", len(heads), len(used)*len(primes))


def capacity(e, *, energy=False):
    assert 3**e > LIMIT
    width = (1+3**e)*LIMIT
    if energy:
        limit, step = L*width**2, BASE_MIN**2
    else:
        limit, step = width, BASE_MIN-1
    size = 0
    while limit >= step:
        limit //= step
        size += 1
    return size


def quotient_bound(e, m):
    return (1+3**e)*LIMIT//(BASE_MIN-1)**m


def minor_certificate():
    """Check all exceptional multiplicities against one another exactly."""
    g, h = BASE_MIN, BASE_MAX
    assert g*g > h and h <= LIMIT and L >= 2
    assert 2*L > 3**3-1
    delta = Fraction(h-g, h*(g-1))
    events = [(e, 2) for e in range(26, 39)] + [(50, 3), (51, 3)]
    assert max(quotient_bound(*event) for event in events) == 2_137_612
    assert quotient_bound(51, 3) == 4
    largest = Counter()
    for (e, m), (f, n) in combinations(events, 2):
        u, v = quotient_bound(e, m), quotient_bound(f, n)
        assert u+v < 3**e
        if m == n:
            ratio = Fraction(h**m, g**m * 3**(f-e))
            error = Fraction(LIMIT, (g-1)**m) + ratio*((1+delta)**m-1)*v
            minor = 2*v*error
            assert ratio+error < 1
        else:
            a = Fraction(LIMIT, g**m) + u*((1+Fraction(1, g))**m-1)
            b = Fraction(LIMIT, g**n) + v*((1+Fraction(1, g))**n-1)
            minor = 2*(a*v+b*u+a*b)
        assert minor < 1
        largest[m, n] = max(largest[m, n], minor)
    v = quotient_bound(39, 2)
    error = Fraction(LIMIT, (g-1)**2) + Fraction(h*h, 3*g*g)*((1+delta)**2-1)*v
    assert 2*v*error > 1
    print("Pairwise minor ceilings and failed 38/39 extension",
          {key: float(value) for key, value in largest.items()}, float(2*v*error))
    return 1+sum(capacity(e)-int((e, capacity(e)) in events) for e in range(26, 52))


def price():
    assert 3**25 <= LIMIT < 3**26
    assert BASE_MIN > 2**39
    record = 2*41*L//8
    bound = minor_certificate()
    assert bound == 40
    for count in QUOTAS:
        entries = (count+bound-1)//bound
        print("Refined entries, bytes, write seconds", entries, entries*record,
              round(entries*record/320_000_000_000, 8))
    for first in (32, 26):
        exponents = range(first, 2*first)
        direct = Counter(capacity(e) for e in exponents)
        energy = Counter(capacity(e, energy=True) for e in exponents)
        bound = sum(k*v for k, v in direct.items())
        print("First, norm, coefficient, ceiling", first, sorted(energy.items()),
              sorted(direct.items()), bound)
        assert bound < 100
        for n in QUOTAS:
            entries = (n+bound-1)//bound
            print("Jobs, entries, bytes, one dense write seconds", n, entries,
                  entries*record, round(entries*record/320_000_000_000, 8))
    assert (16 << 30)//record == 199
    for count, years in zip(QUOTAS, ("112524.879600", "113642.206628")):
        saved = Decimal(".00648008869930816857")*5*count/31_557_600
        print("Jobs, free five steps years, percent", count, round(saved, 9),
              round(100*saved/Decimal(years), 10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    ctx.prec = 160
    small()
    physical()
    price()
