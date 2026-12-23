"""Compute integer divisor rows of scaled octic batches by sparse theta quotients."""
from collections import Counter
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_octic import FIRST, R, value
from grid_octic_row import residue, valuation
from grid_octic_weighted import scan


def multiply(left, right, limit):
    """Truncate the product of two sparse series."""
    result = Counter()
    for i, x in left.items():
        for j, y in right.items():
            if i+j <= limit:
                result[i+j] += x*y
    return {i: x for i, x in result.items() if x}


def theta(base, offset, limit):
    """Jacobi theta with Q=z^base, x=z^offset."""
    assert 0 < offset < base
    terms = Counter({0: 1})
    for first in (offset, base-offset):
        index, step, sign = first, base+first, -1
        while index <= limit:
            terms[index] += sign
            index, step, sign = index+step, step+base, -sign
    return terms


def numerator(base, offset, limit):
    """Euler cubed times one theta, using the two triangular expansions."""
    euler = {}
    j = 0
    while base*j*(j+1)//2 <= limit:
        euler[base*j*(j+1)//2] = (-1)**j*(2*j+1)
        j += 1
    return multiply(euler, theta(base, offset, limit), limit)


def dense(n, base, c, d, offset, index, sign):
    """Control extraction by ordinary power series division on the small batches."""
    modulus = 2147483647
    assert 2*isqrt(n) < modulus
    terms = numerator(base, offset, index)
    denominator = multiply(theta(base, c, index), theta(base, d, index), index)
    poly = nmod_poly([], modulus)
    for i, x in denominator.items():
        poly[i] = x
    inverse = poly.inverse_series_trunc(index+1)
    return sign*sum(x*int(inverse[index-i]) for i, x in terms.items()) % modulus


def geometric(index, u, v):
    """Coefficient of 1/((1-z^u)(1-z^v)) from a single arithmetic progression."""
    g = gcd(u, v)
    if index % g:
        return 0
    index, u, v = index//g, u//g, v//g
    first = index*pow(u, -1, v) % v
    return (index-first*u)//(u*v)+1


def correction(u, base, index):
    """After removing 1-z^u, use 1+A+A^2 for the inverse of 1-A."""
    terms = {base-u: 1, base: 1, base+u: 1}
    inverse = Counter({0: 1})
    inverse.update({i: x for i, x in terms.items() if i <= index})
    inverse.update(multiply(terms, terms, index))
    return inverse


def sparse(n, base, c, d, offset, index, sign):
    """Extract the integer coefficient without expanding either geometric factor."""
    assert 2*n < 3*base**2 and 2*index < 3*base
    u, v = min(c, base-c), min(d, base-d)
    terms = numerator(base, offset, index)
    for step in (u, v):
        terms = multiply(terms, correction(step, base, index), index)
    return sign*sum(x*geometric(index-i, u, v) for i, x in terms.items())


def row(labels, precision, extract=sparse):
    """Use the polynomial labels alone. Return counts in oriented classes mod 3*2^H."""
    assert precision >= 4
    n = prod(value(t) for t in labels)
    level = precision
    if extract is sparse:
        while 2*n >= 27 << (2*level):
            level += 1
    base = 3 << level
    counts = Counter()
    calls = 0
    for start in (1, 7):
        for c in range(start, base, 48):
            d = n*pow(c, -1, base) % base
            assert d % 48 in (1, 7)
            if c > d:
                continue
            calls += 1
            index = (n-c*d)//base
            offset, sign = c+d, 1
            if offset > base:
                offset -= base
                index += offset
                sign = -1
            if index < 0:
                continue
            count = extract(n, base, c, d, offset, index, sign)
            assert count >= 0
            if count:
                for r in {c, d}:
                    counts[r % (3 << precision)] += count
    return counts, level, calls


def check():
    examples = [
        ((-2,), 5), ((2,), 5), ((-2, 2), 5),
        ((-4,), 10), ((4,), 10), ((-4, 4), 10),
        ((-2, 4), 5), ((-4, 2), 5), ((-4, 2), 10),
        ((-8,), 12), ((8,), 12), ((-24,), 12), ((32,), 18),
    ]
    results = {}
    for labels, h in examples:
        counts, level, calls = row(labels, h)
        results[labels, h] = counts
        print("t, H, K, paired bins, divisors, minimum valuation",
              labels, h, level, calls, sum(counts.values()), min(map(valuation, counts.values())))
    print("Mixed pair at H=10", dict(sorted(results[(-4, 4), 10].items())))

    # Cross-check the sparse extraction at the original, coarser level.
    for labels, h in examples[:5]:
        counts, _, _ = row(labels, h, dense)
        assert counts == results[labels, h]

    # Only now use the reference divisor scan and independent primality checks.
    for (labels, h), counts in results.items():
        divisors = scan(prod(value(t) for t in labels))
        assert all(d % 48 in (1, 7) for d in divisors)
        assert counts == Counter(d % (3 << h) for d in divisors)
        converted = {residue(c, h): count for c, count in counts.items()}
        assert converted == Counter(residue(d, h) for d in divisors)
        hits = sum(int(fmpz(value(t)).is_prime()) for t in labels)
        prediction = min(map(valuation, counts.values()))
        if (labels, h) == ((-4, 2), 5):
            # The production gap assumptions fail in this small example.
            assert hits == 0 and prediction == 1
        else:
            assert hits == prediction
    print("Dense comparisons, ordinary row checks", 5, len(results))


def bounds():
    """Operate on exponent bounds alone at full grid size."""
    assert FIRST > 1 << 27
    bits = 8*R+220
    h = 8*R//3+80+48
    assert h < 3*R+3
    assert (bits, h) == (332192812, 110730992)
    length = bits//2-h-2
    assert 2*(length+h+2) <= bits
    print("Original paired-bin and single theta length exponents", h-4, length)
    for size in (1, 6072399):
        # 2*M < 27*2^(2K) implies size*bits < 2K+4.
        level = (size*bits-4)//2+1
        print("Labels, lower exponents for fine level and paired bins", size, level, level-4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    check()
    bounds()
    print("CPU seconds", round(process_time()-start, 3))
