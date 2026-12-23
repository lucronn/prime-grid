"""Ideal sieve and finite residue-cell bounds for planted real norm records."""

from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction as F
from math import gcd, isqrt, prod

from gfn_theta_line_circle_discriminants import character, primes_through
from gfn_theta_line_lift_price import DAY, TARIFF, YEAR
from gfn_theta_line_linear import BITS, rate


def prime_ideals(limit, modulus):
    for p in primes_through(limit):
        if modulus % p == 0:
            continue
        roots = [a for a in range(p) if (a*a-2) % p == 0]
        for a in roots:
            yield p, a, p
        if not roots and p*p <= limit:
            yield p, None, p*p


def membership(x, y, atoms):
    mask = 0
    for j, (p, root, _) in enumerate(atoms):
        if root is None:
            hit = x % p == y % p == 0
        else:
            hit = (x+root*y) % p == 0
        if hit:
            mask |= 1 << j
    return mask


def local():
    split = inert = 0
    for p in primes_through(37):
        atoms = list(prime_ideals(p*p, 1))
        atoms = [atom for atom in atoms if atom[0] == p]
        assert len(atoms) == 1+(character(p) == 1)
        counts = Counter(membership(x, y, atoms) for x in range(p) for y in range(p))
        assert counts[0] == (p-1)*(p-character(p))
        if len(atoms) == 2:
            assert counts[3] == 1 and counts[1] == counts[2] == p-1
            split += counts[2]
        if character(p) == -1:
            assert counts[1] == 1 and atoms[0][2] == p*p
            inert += counts[1]
    assert split and inert
    print("Misses from dropping a split branch or inert square", split, inert)


def weights(limit, modulus):
    atoms = list(prime_ideals(limit, modulus))
    norms = {0: 1}
    for j, (_, _, size) in enumerate(atoms):
        norms.update({mask | (1 << j): n*size for mask, n in norms.items()
                      if n*size <= limit})
    harmonic = sum(F(1, n)*sum(character(d) for d in range(1, n+1) if n % d == 0)
                   for n in range(1, limit+1) if gcd(n, modulus) == 1)
    inverse_phi = {}
    for mask in norms:
        phi = prod(q-1 for j, (_, _, q) in enumerate(atoms) if mask >> j & 1)
        inverse_phi[mask] = F(1, phi)
    denominator = sum(inverse_phi.values())
    assert denominator >= harmonic
    coefficients = {}
    for i, n in norms.items():
        tail = sum(g for j, g in inverse_phi.items() if i & j == i)
        coefficients[i] = (-1)**i.bit_count()*n*tail/denominator
    assert coefficients[0] == 1 and max(map(abs, coefficients.values())) == 1
    expanded = defaultdict(F)
    for i, a in coefficients.items():
        for j, b in coefficients.items():
            expanded[i | j] += a*b
    sizes = {mask: prod(q for j, (_, _, q) in enumerate(atoms) if mask >> j & 1)
             for mask in expanded}
    assert sum(value/sizes[mask] for mask, value in expanded.items()) == 1/denominator
    return atoms, coefficients, expanded, sizes


def panel(step, first, radius, top, modulus, limit, slope):
    """Exhaust one rank and group records in the chosen coordinate cells."""
    atoms, coefficients, expanded, sizes = weights(limit, modulus)
    rows = defaultdict(list)
    for y in range(step):
        for x in range(step):
            if (x*x-2*y*y-first) % step == 0:
                rows[y].append(x)
    lower, upper = radius**2, top**2
    levels = range(lower+(first-lower) % step, upper, step)
    small = primes_through(top)
    primes = {n for n in levels if all(n % p for p in small)}
    cells = defaultdict(Counter)
    prime_hits = Counter()
    content = large = 0
    for y in range(1, isqrt((upper-1)//2)+1):
        left = max(slope*y+1, isqrt(lower+2*y*y-1)+1)
        right = isqrt(upper+2*y*y-1)
        for residue in rows[y % step]:
            for x in range(left+(residue-left) % step, right+1, step):
                n = x*x-2*y*y
                assert n in levels
                if gcd(n, modulus) > 1:
                    assert n not in primes
                    continue
                mask = membership(x, y, atoms)
                cells[x % modulus, y % modulus][mask] += 1
                if n in primes:
                    assert mask == 0 and gcd(x, y) == 1
                    prime_hits[n] += 1
                common = gcd(x, y)
                content += common > 1
                large += any(common % p == 0 for p in small if 2*top < p*modulus)
    assert max(prime_hits.values()) == 1
    if slope == 2:
        assert set(prime_hits) == primes
    # Integral from zero to 1/slope of 1/(1-2t²), truncated from below.
    integral = sum(F(2**j, (2*j+1)*slope**(2*j+1)) for j in range(45))
    expected = (upper-lower)*integral/(2*modulus**2)
    checks = 0
    for counts in cells.values():
        exact = sum(count*sum(v for i, v in coefficients.items() if mask & i == i)**2
                    for mask, count in counts.items())
        assert exact >= counts[0]
        total = F(0)
        for i, order in sizes.items():
            observed = sum(c for mask, c in counts.items() if mask & i == i)
            total += observed*expanded[i]
            # Integer upper rounding of the absolute discrepancy, including the series tail.
            gap = abs(observed*expected.denominator*order-expected.numerator)
            unit = expected.denominator*order
            root = isqrt(order-1)+1
            assert (gap//unit+2)*modulus*root <= 1024*(top+modulus*root)
            checks += 1
        assert total == exact
    print("Step, modulus, slope, levels, cells, records, prime hits, content, large, checks",
          step, modulus, slope, len(levels), len(cells), sum(c.total() for c in cells.values()),
          prime_hits.total(), content, large, checks)
    return large


def min_trials(quota):
    # Enclose log(2) and -log(1-1/quota) by positive series with geometric tails.
    log_two = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(18))
    log_two_hi = log_two+F(3, 3**37)
    hazard = sum(F(1, j*quota**j) for j in range(1, 9))
    hazard_hi = hazard+F(1, (quota-1)*quota**8)
    trials = int(log_two/hazard_hi)+1
    assert (trials-1)*hazard_hi < log_two < log_two_hi < trials*hazard
    return trials


def certificates():
    y = 2**25
    assert F(623, 1000)*F(69314, 100000)*25 > 10
    assert 1024*(2592+36) < 2**22
    assert (160_403_000+5_693_418 == 166_096_418)
    assert 2*166_096_420 < 21_892**2*F(69314, 100000)
    for bits, area in ((0, 60), (1_000_000, 100_000), (5_000_000, 100_000),
                       (5_600_000, 91_000), (5_691_000, 0)):
        z = 5_693_418-bits-area-256
        loss = 1-F(2*bits, 25*y)
        bound = F(224, 10_000)*(z-25)*loss*F(99998, 100_000)
        quota = int(bound)
        prime_upper = 1/(bound*F(999986, 999980))+F(1, 2**200)
        mass_lower = 1-F(1, y)-F(1, 2**200)
        assert F(1, quota) > prime_upper/mass_lower
        trials = min_trials(quota)
        proof = 2*TARIFF*(2*BITS-112_000_000)
        price = ((trials+1)*proof+75*DAY)/YEAR
        nominal = rate(25, Decimal(1))
        print("Bits, area loss, z, inverse rate floor, trials, years, nominal multiple",
              bits, area, z, quota, trials, round(price, 6), round(1/(quota*nominal), 4))
        if bits == 0:
            assert quota > 120_000
        if bits == 1_000_000:
            assert quota > 100_000
        assert price > 1


if __name__ == "__main__":
    certificates()
    local()
    panel(48, 41, 256, 512, 48, 31, 2)
    large = panel(48, 41, 256, 512, 336, 31, 3)
    large += panel(480, 401, 1024, 1536, 480, 55, 2)
    assert large
