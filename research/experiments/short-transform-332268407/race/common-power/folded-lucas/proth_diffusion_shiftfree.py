"""Choose eight raw two-digit branches directly and optimize the low-weight cutoff."""

from collections import Counter
from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_bridge import certificates
from proth_diffusion_core import KEYS, ODDS
from proth_diffusion_heat import ADDITIONAL, FACTORS
from proth_diffusion_highdigits import branches, profiles
from proth_diffusion_recode import (
    TARGET, children, combine, impose, parity, reduce_row, select, selectors, short_labels,
)
from proth_diffusion_scalar import multiply, power
from proth_diffusion_slope import direct
from proth_diffusion_squares import unresolved
from proth_eta import EXPONENT
from proth_eta_paths import substitute


CAP = 64
PRIMES = FACTORS+ADDITIONAL
RAW = {(a, h): 1 << (CAP*i+h-1) for i, a in enumerate(ODDS)
       for h in range(1, CAP+1)}


@cache
def residue(modulus):
    return pow(2, EXPONENT, modulus)


def raw_zero(a, h):
    """Use odd valuations and nonsquare cofactors from the fixed witnesses."""
    for p in PRIMES:
        if (a*a+h*residue(p)) % p:
            continue
        valuation = 1
        modulus = p*p
        while not (a*a+h*residue(modulus)) % modulus:
            valuation += 1
            modulus *= p
        if not valuation % 2:
            continue
        if p % 8 != 1 or valuation % 4 == 3:
            return True
        for q in PRIMES[:20]:
            if pow((a*a+h*residue(q))*p, (q-1)//2, q) == q-1:
                return True
    return False


def primitive(a, h):
    for d in range(a, 0, -1):
        if not a % d and not h % (d*d):
            return a//d, h//(d*d)


def initial():
    columns = Counter()
    for key, bit in RAW.items():
        columns[primitive(*key)] |= bit
    equations = {}
    impose(equations, (row for key, row in columns.items()
                       if key != TARGET and not raw_zero(*key)))
    return columns[TARGET], equations


def raw_table():
    """Pack the 512 raw Laurent coefficients by branch, then increasing height."""
    size = CAP+36
    delta = sum(1 << (i*i-1) for i in range(1, isqrt(size)+1, 2))
    powers = {t: power(delta, t, size) for t in range(-35, CAP+1)}
    roots = [tuple((order, substitute(unit, size)) for order, unit in branches(a, 2, size))
             for a in ODDS]

    @cache
    def units(q, k, epsilon):
        result = []
        for group in roots:
            pole, unit = 0, 1
            for (order, series), n in zip(group, (epsilon, k, 2*q), strict=True):
                pole += order*n
                unit = multiply(unit, power(series, -n, size), size)
            result.append((pole, unit))
        return result

    @cache
    def value(q, k, epsilon, d):
        packed = 0
        for i, (pole, unit) in enumerate(units(q, k, epsilon)):
            t = d-pole
            if t > CAP:
                continue
            assert t >= -35
            bits = multiply(powers[t], unit, size)
            bits = bits << t if t >= 0 else bits >> -t
            packed |= ((bits >> 1) % (1 << CAP)) << (CAP*i)
        return packed

    return value


def prefixes(width):
    """The eight-bit prefix may have a nonzero integer head."""
    row = radix_rows(2*CAP)
    return {p for u in range(width) for v in monomials(row(u))
            for p in range(2*v, min(4*CAP+1, 2*v+width-u))}


def choose(value):
    @cache
    def response(n, q, k, ep, d):
        if not n:
            return value(q, k, ep, d)
        return combine(response(n-1, *t) for t in children(q, k, ep, d))

    target, equations = initial()
    groups = selectors()
    words = [[combine(response(5, q, k, ep, d+v) for q, k, ep, d in group)
              for group in groups] for v in range(32*CAP+1)]
    fifth = short_labels(16*CAP, words)
    pending = unresolved(fifth, 5, PRIMES)
    print("Initial rank, fifth labels, pending", len(equations), len(fifth), len(pending))
    impose(equations, pending.values())
    print("After fifth", len(equations))
    accepted = set()
    for width in range(1, 4*CAP+2):
        new = prefixes(width)-accepted
        enlarged = equations.copy()
        impose(enlarged, (response(8, *key, 64*p+d) for p in sorted(new)
                          for key in KEYS for d in range(82)))
        if not reduce_row(enlarged, target):
            break
        equations = enlarged
        accepted.update(new)
    else:
        width += 1
        print("All possible cost prefixes vanish")
    print("Maximum width, prefixes, rank, first impossible rank",
          width-1, len(accepted), len(equations), len(enlarged))
    response.cache_clear()

    for j, step in ((4, 4), (3, 16)):
        earlier = short_labels(16*CAP//step, words[::step])
        extra = equations.copy()
        impose(extra, unresolved(earlier, j, PRIMES).values())
        if reduce_row(extra, target):
            equations = extra
            print("Included earlier split", j, len(equations))

    empty = combine(bit for (a, h), bit in RAW.items() if h == 2*isqrt(h//2)**2)
    if reduce_row(equations, target ^ empty):
        impose(equations, [empty])
    chosen = select(equations, target)
    heights = {a: tuple(h for (b, h), bit in RAW.items() if a == b and bit & chosen)
               for a in ODDS}
    actual = {key: 1 for key, row in fifth.items() if parity(chosen & row)}
    assert not unresolved(actual, 5, PRIMES)
    assert not any(parity(chosen & row) for row in words[0])
    print("Selected raw count, empty parity, odd fifth labels",
          chosen.bit_count(), parity(chosen & empty), len(actual))
    print("Heights", heights)
    return chosen, heights


def controls(value):
    """Compare ordinary unrestricted tails and two bounded digits to actual squares."""
    for m, height in ((9, 3), (10, 12)):
        base = 1 << (m-4)
        grouped, _ = profiles(base, height, 2)
        packed = combine(value(q, k, ep, d) for (d, ep, k, q), count in grouped.items()
                         if count % 2)
        unit = 2 if m % 2 else 1
        ones = 0
        for (a, h), bit in RAW.items():
            if h > height:
                continue
            empty = int(h == unit*isqrt(h//unit)**2)
            actual = int(bool(packed & bit)) ^ empty
            assert actual == len(direct(a*a+(h << m))) % 2
            ones += actual
        print("Scaled exponent, profiles, comparisons, ones", m, len(grouped), 8*height, ones)


def lambert_check(value):
    """Check the raw q coefficients using the odd divisor sums for Delta*A_j^2."""
    size = CAP+36
    delta = sum(1 << (i*i-1) for i in range(1, isqrt(size)+1, 2))
    half = sum(1 << ((i*i-1)//2) for i in range(1, isqrt(2*size-1)+1, 2))
    powers = [power(delta, d, size) for d in range(size)]
    checked = 0
    for i, a in enumerate(ODDS):
        roots = []
        for modulus in (8, 16, 32):
            least = min(a % modulus, -a % modulus)
            stop = least+2*size
            unit = 0
            for divisor in range(least, stop, 2):
                if divisor % modulus not in (least, modulus-least):
                    continue
                for n in range(divisor, stop, 2*divisor):
                    unit ^= 1 << ((n-least)//2)
            roots.append(((least-1)//2, multiply(unit, power(half, -1, size), size)))
        for q, k, ep in KEYS:
            order, unit = 0, 1
            for (v, series), n in zip(roots, (ep, k, 2*q), strict=True):
                order += v*n
                unit = multiply(unit, power(series, -n, size), size)
            for d in range(size):
                actual = (value(q, k, ep, d) >> (CAP*i)) % (1 << CAP)
                polynomial = multiply(powers[d], unit, size)
                expected = ((polynomial << d) >> (order+1)) % (1 << CAP)
                assert actual == expected
                checked += CAP
    print("Lambert coefficient checks", checked)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert len(set(PRIMES)) == 383 and all(fmpz(p).is_prime() for p in PRIMES)
    certificates()
    value = raw_table()
    lambert_check(value)
    controls(value)
    choose(value)
    print("CPU seconds", round(process_time()-start, 4))
