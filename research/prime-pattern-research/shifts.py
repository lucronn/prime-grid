"""Exact small controls and target bounds for shifts.md, Python 3.10+."""

from itertools import combinations_with_replacement, product
from math import gcd

from shared import M, SIZE, YEAR_BITS, multiplier, primes, survivor_count


def limits(bits, k_bits):
    gap = 2 * bits + k_bits + 3
    radius = 2 * (gap - 1)
    height = bits + radius + k_bits + 1
    return gap, radius, height


def run_bound(h, bits, k_bits):
    """Number of consecutive covered states allowed by the height argument."""
    gap, radius, height = limits(bits, k_bits)
    if radius >= h // 2 or h // 2 + 2 * height + 1 > h:
        raise ValueError("Insufficient room for the quadratic lift")
    if 2 * height < 3 * k_bits:
        raise ValueError("The output side also needs a height allowance")
    gamma_bound = max(2 * h * height, k_bits * (2 * h + height))
    links = (gamma_bound - 1).bit_length()
    return gap, radius, height, links + 1


def generic_bound(height):
    """Doubling integral valuation determinants, away from cube multipliers."""
    largest_u = 30 * (SIZE - 1) + 3
    assert largest_u < 7**12
    assert all(t % 30 != 3 for t in range(3**19, largest_u + 1, 3**19))
    assert 3**2 > 2**3 and 7**5 > 2**14
    # |D| < 2H max(11/(3/2), 37/(14/5)) = 185H/7.
    return ((185 * height - 1) // 7).bit_length() + 1


def cube_controls():
    cubes = []
    r = 1
    while r**3 <= 10 * (SIZE - 1) + 1:
        if r**3 % 10 == 1:
            cubes.append(r)
        r += 1
    assert cubes == list(range(1, 1102, 10))
    survivors = checks = 0
    for r in cubes:
        k = multiplier((r**3 - 1) // 10)
        assert k == 27 * r**6 and M % 3 == 2
        survivors += all((1 + k * pow(2, M, p)) % p for p in primes(97))
        small_m = 1028
        modulus = 1 + (k << small_m)
        x = (-3 * r**2 << ((small_m + 1) // 3)) % modulus
        assert pow(x, 3, modulus) == 2
        for t in range(29):
            quotient, e = divmod(1 << t, 3)
            c = (-3 * r**2)**e
            assert abs(c) < 1 << 44 and e * ((M + 1) // 3) + quotient < M
            position = e * ((small_m + 1) // 3) + quotient
            assert c * pow(2, position, modulus) % modulus == x
            x = x**2 % modulus
            checks += 1
    print(f"cube indices={len(cubes)} survivors97={survivors} alternative powers={checks}")
    return survivors


def target():
    h = M // 2
    assert h % 4 == 2 and h % 3 and multiplier(SIZE - 1) < 2**66
    assert survivor_count(M, SIZE) == 53_352_670
    trials = 18_865_889
    exceptions = cube_controls()
    for bits in (64, 8_000_000):
        gap, radius, height, longest = run_bound(h, bits, 66)
        mandatory = M // (longest + 1)
        writes = mandatory * (bits + 1)
        generic = generic_bound(height)
        generic_writes = (M // (generic + 1)) * (bits + 1)
        total = (trials - exceptions) * generic_writes + exceptions * writes
        print(f"B={bits} G={gap} radius={radius} H={height} max_run={longest}")
        print(f"  long states >= {mandatory}, bits/path >= {writes}, "
              f"unshared years >= {writes * trials / YEAR_BITS:.6f}")
        print(f"  noncube max_run={generic}, bits/path >= {generic_writes}, "
              f"all trials unshared >= {total / YEAR_BITS:.8f} years")
    print(f"full tests plus one replay: {(trials + 1) * 26.11 / 365.25:.3f} T4-years")


# In Z[R] use pairs (a,b) for a+bR, where R=-u sqrt(-3), R^2=-k.
def multiply(x, y, k):
    a, b = x
    c, d = y
    return a * c - k * b * d, a * d + b * c


def power(x, exponent, k):
    result = (1, 0)
    while exponent:
        if exponent & 1:
            result = multiply(result, x, k)
        x = multiply(x, x, k)
        exponent //= 2
    return result


def norm(x, k):
    return x[0]**2 + k * x[1]**2


def scaled(x, factor):
    return x[0] * factor, x[1] * factor


def gamma_height(anchor, numerator, h, k):
    """Return 2^H(gamma) from the primitive polynomial of a quadratic."""
    size = norm(numerator, k)
    valuation = (size & -size).bit_length() - 1
    assert valuation % 2 == 0
    w = valuation // 2
    r_power = h + anchor + w
    # gamma = numerator^h / (2^(wh) R^(h+anchor+w)).
    a = power(numerator, h, k)
    if r_power % 2:
        a = multiply(a, (0, -1), k)
    denominator = k**((r_power + 1) // 2) << (w * h)
    # A possible overall sign has no effect on height.
    constant = norm(a, k)
    leading = denominator**2
    content = gcd(leading, 2 * a[0] * denominator, constant)
    return max(leading, constant) // content


def residue(terms, modulus):
    return sum(a << v for a, v in terms) % modulus


def lift(terms, h, k, bits):
    """Recover a nearby pair of shifts and build 2^s A/R exactly."""
    _, radius, height = limits(bits, k.bit_length())
    assert all(abs(c) < 1 << bits and 0 <= v < 2*h for c, v in terms)
    s = terms[0][1] % h
    if len(terms) == 2 and (terms[1][1] - s) % h > radius:
        s = terms[1][1] % h
    a = b = 0
    for c, exponent in terms:
        quotient, offset = divmod(exponent - s, h)
        assert offset <= radius and -1 <= quotient <= 1
        x, y = ((-k, 0), (0, 1), (1, 0))[quotient + 1]
        a += (c * x) << offset
        b += (c * y) << offset
    numerator = (a, b)
    modulus = 1 + (k << (2*h))
    assert 0 < norm(numerator, k) < 1 << (2*height)
    assert (a - b * (k << h)) * (1 << (s + h)) % modulus == residue(terms, modulus)
    return s, numerator, gamma_height(s, numerator, h, k)


def compare(first, second, h, k):
    s, a, before = first
    t, b, after = second
    ell, shift = divmod(2 * s - t + h // 2, h)
    shift -= h // 2
    assert -1 <= ell <= 2
    left = scaled(multiply(a, a, k), 1 << max(0, shift))
    right = multiply(b, power((0, 1), ell + 1, k), k)
    assert left == scaled(right, 1 << max(0, -shift))
    assert after == before**2


def signed_units(value, m):
    """Canonical expansion, using either two set bits or one run of ones."""
    magnitude = abs(value)
    if not 0 < magnitude <= 1 << m:
        return None
    sign = 1 if value > 0 else -1
    if magnitude == 1 << m:
        return ((sign, m - 1),) * 2
    low = (magnitude & -magnitude).bit_length() - 1
    high = magnitude.bit_length() - 1
    if low == high:
        return ((sign, low),)
    if magnitude.bit_count() == 2:
        return ((sign, low), (sign, high))
    if high + 1 < m and magnitude + (1 << low) == 1 << (high + 1):
        return ((-sign, low), (sign, high + 1))
    return None


def unit_controls():
    h, k = 122, multiplier(0)
    m = 2 * h
    modulus = 1 + (k << m)
    run_bound(h, 1, k.bit_length())
    _, radius, _ = limits(1, k.bit_length())
    checks = edges = cancelled = 0
    triples = set()
    for length in (1, 2):
        for shifts in combinations_with_replacement(range(m), length):
            for signs in product((-1, 1), repeat=length):
                x = sum(c << v for c, v in zip(signs, shifts))
                checks += 1
                if x == 0:
                    cancelled += 1
                    continue
                source = signed_units(x, m)
                assert source and residue(source, modulus) == x % modulus
                y = x**2 % modulus
                assert y
                if y > modulus // 2:
                    y -= modulus
                output = signed_units(y, m)
                if not output:
                    continue
                assert residue(output, modulus) == y % modulus
                edges += 1
                diff = shifts[-1] - shifts[0]
                assert min(diff % h, -diff % h) <= radius
                z = y**2 % modulus
                assert z
                if z > modulus // 2:
                    z -= modulus
                if x not in triples and signed_units(z, m):
                    compare(lift(source, h, k, 1), lift(output, h, k, 1), h, k)
                    triples.add(x)
    print(f"signed units: {checks} representations, {cancelled} cancellations, "
          f"{edges} covered edges, {len(triples)} distinct triples")


def constructed_controls():
    h, bits = 514, 48
    links = units = 0
    for j in (0, 1, 7):
        k = multiplier(j)
        u = 30 * j + 3
        modulus = 1 + (k << (2*h))
        for initial in ((5, 0), (1, -1)):
            x = initial
            chain = []
            while max(abs(x[0]), abs(k * x[1])) < 1 << bits:
                terms = ((x[0], 0), (-k * x[1], h))
                chain.append(terms)
                x = multiply(x, x, k)
            assert len(chain) >= 3
            for a, b in zip(chain, chain[1:]):
                assert pow(residue(a, modulus), 2, modulus) == residue(b, modulus)
            for a, b in zip(chain, chain[1:-1]):
                first = lift(a, h, k, bits)
                second = lift(b, h, k, bits)
                assert first[2] > 1
                compare(first, second, h, k)
                links += 1
        roots = [((k, 2*h-1), (sign * 3 * u, h-1)) for sign in (1, -1)]
        for a, b in (roots, roots[::-1]):
            x = residue(a, modulus)
            assert x != 1 and (x**2 + x + 1) % modulus == 0
            assert x**2 % modulus == residue(b, modulus)
            first, second = lift(a, h, k, bits), lift(b, h, k, bits)
            assert first[2] == 1
            compare(first, second, h, k)
            units += 1
    print(f"constructed: {links} nontorsion links, {units} unit links")


if __name__ == "__main__":
    unit_controls()
    constructed_controls()
    target()
