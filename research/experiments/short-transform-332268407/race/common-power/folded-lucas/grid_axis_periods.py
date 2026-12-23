"""Direct coefficient, cyclotomic trace, and bounded-degree prime counts."""
from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly


TRACE_MOD = 3**15
BITS = 24
COUNT_MOD = 1 << BITS
GRID_SIZE = 1 << 23


def shift(values, multiplier):
    """Substitute X^multiplier for X modulo X^n-1."""
    n = len(values)
    assert gcd(multiplier, n) == 1
    result = [0]*n
    for index, value in enumerate(values):
        result[index*multiplier % n] = value
    return result


def trace_square(values, order):
    """Cyclic square and log2(order) doublings of the automorphism sum."""
    n = len(values)
    a = nmod_poly([v % TRACE_MOD for v in values], TRACE_MOD)
    linear = [int(c) for c in (a*a).coeffs()]
    linear.extend([0]*(2*n-len(linear)))
    total = [(u+v) % TRACE_MOD for u, v in zip(linear[:n], linear[n:])]
    multiplier = 3
    assert order.bit_count() == 1
    for _ in range(order.bit_length()-1):
        moved = shift(total, multiplier)
        total = [(u+v) % TRACE_MOD for u, v in zip(total, moved)]
        multiplier = multiplier**2 % n
    return total


def quartic_checks(n, units, prime):
    """Test the four scaled fourth powers and the short projections."""
    assert shift(units, 16) == units
    combined = units.copy()
    for a in (3, 9, 27):
        shifted = shift(units, a)
        for i, value in enumerate(shifted):
            combined[i] += value
    assert combined[0] == 0
    assert all(v % 16 == 4*prime for v in combined[1:])
    integer_projection = sum(combined[1::3])-sum(combined[::3])
    assert integer_projection % 16 == 4*prime
    if n <= 3200:
        # Quotient by all nontrivial n-th roots, stronger than just primitive ones.
        modulus = nmod_poly([1]*n, COUNT_MOD)
        z = nmod_poly([(-v//4) % COUNT_MOD for v in combined], COUNT_MOD)
        assert pow(z, 12, modulus) == nmod_poly([prime], COUNT_MOD)


def check_label(n, order):
    """Check the group-ring identities at every coefficient."""
    half = order//2
    prime = int(fmpz(n).is_prime())
    powers = [0]*n
    chars = [0]*n
    half_period = [0]*n
    units = [0]*n
    for x in range(n):
        powered = pow(x, half, n)
        half_period[powered] += 1
        powers[powered**2 % n] += 1
        chi = int(fmpz(x).jacobi(n))
        chars[powered] += chi
        if chi:
            units[pow(x, 4, n)] += 1
    twist = shift(powers, pow(3, half, n))
    difference = [a-b for a, b in zip(powers, twist)]
    assert difference == [2*c for c in chars]
    assert chars[1] == half*prime
    assert sum(v*v for v in difference) == 2*order*(n-1)*prime
    # Test exact mod-3 orbit length for the compressed signed period.
    if prime:
        assert shift(half_period, pow(3, half, n)) == half_period
        midway = shift(half_period, pow(3, half//2, n))
        assert any((a-b) % 3 for a, b in zip(half_period, midway))
        moved = shift(difference, pow(3, half, n))
        assert moved == [-v for v in difference]
        assert any(v % 3 for v in difference)
        assert shift(moved, pow(3, half, n)) == difference
    quartic_checks(n, units, prime)
    assert units[1] % 4 == 0
    index = units[1]//4
    assert index == 4**(len(fmpz(n).factor())-1)
    assert index % 4 == prime
    summed = trace_square(difference, order)
    target = 2*order**2*prime
    assert summed[0] == target*(1-n) % TRACE_MOD
    assert all(v == target % TRACE_MOD for v in summed[1:])
    answer = (summed[1]-summed[0])*pow(2*n*order**2, -1, TRACE_MOD) % TRACE_MOD
    assert answer == prime
    return index, prime, answer


def filter_coefficients(degree):
    """Coefficients in increasing order for the filter with degree d."""
    coeffs = [1]
    denom = 1
    for i in range(1, degree+1):
        root = 4**i
        coeffs = [a-root*b for a, b in zip([0]+coeffs, coeffs+[0])]
        denom *= 1-root
    return [c*pow(denom, -1, COUNT_MOD) % COUNT_MOD for c in coeffs]


def pooled_count(indices, degree):
    """Use only the selection size and totals of ordered quartic-root tuples."""
    coeffs = filter_coefficients(degree)
    total = 0
    for i, coefficient in enumerate(coeffs):
        if coefficient:
            precision = COUNT_MOD * 4**i // gcd(coefficient, COUNT_MOD)
            tuples = sum((4*c)**i for c in indices) % precision
            total += coefficient * (tuples//4**i)
    return total % COUNT_MOD


def filter_checks():
    assert GRID_SIZE < min(TRACE_MOD, COUNT_MOD)
    assert 5*6 >= BITS > 4*5
    points = [4**j for j in range(1, 6)]
    valuations = []
    for z in points:
        denom = abs(prod(z-w for w in points if z != w))
        valuations.append((denom & -denom).bit_length()-1)
    assert max(valuations) == 20
    print("Five-node denominator valuations", valuations)
    assert pooled_count([1], 5) == 1
    assert all(pooled_count([4**j], 5) == 0 for j in range(1, 65))
    assert pooled_count([4**5], 4) == 1 << 20
    widths = [BITS + 2*i - (gcd(a, COUNT_MOD).bit_length()-1)
              for i, a in enumerate(filter_coefficients(5)) if a]
    assert widths == [6, 16, 24, 30, 34]
    # The lower-degree filters suffice up to their smaller precision.
    for d in range(1, 6):
        modulus = 1 << min(BITS, d*(d+1))
        for j in range(24):
            assert pooled_count([4**j], d) % modulus == int(j == 0)
    print("Degree-five filter mod 2^24", filter_coefficients(5))


def isolate(indices):
    """Find a hit by keeping a subgroup with nonzero count modulo a power of two."""
    for degree in range(1, 6):
        modulus = 1 << min(BITS, degree*(degree+1))
        if pooled_count(indices, degree) % modulus:
            break
    else:
        return None
    start, end = 0, len(indices)
    while end-start > 1:
        mid = (start+end)//2
        if pooled_count(indices[start:mid], degree) % modulus:
            end = mid
        else:
            start = mid
    return start


def controls():
    cases = []
    polynomial_checks = 0
    for k in range(2, 17, 2):
        order = 1 << k
        for b in range(1, isqrt((68_000-1)//order)+1, 2):
            if b % 3 == 0:
                continue
            n = 1+order*b*b
            if any(n % d == 0 for d in range(order+1, isqrt(n)+1, order)):
                continue
            cases.append(check_label(n, order))
            polynomial_checks += n <= 3200
    indices, decisions, answers = zip(*cases)
    assert len(cases) == 55 and sum(decisions) == 28
    assert sum(answers) % TRACE_MOD == pooled_count(indices, 5) == sum(decisions)
    print("Labels, prime count, normalized quartic-root histogram",
          len(cases), sum(decisions), dict(Counter(indices)))
    print("Twelfth powers in the quotient by 1+...+X^(n-1)", polynomial_checks)
    # Check every subset of a mixed population of twelve labels.
    example = [r for r in cases if r[1]][:5] + [r for r in cases if not r[1]][:7]
    subset_count = 0
    for size in range(len(example)+1):
        for group in combinations(example, size):
            selected = [c for c, _, _ in group]
            total = pooled_count(selected, 5)
            assert total == sum(flag for _, flag, _ in group)
            result = isolate(selected)
            assert (result is None) == (total == 0)
            assert result is None or group[result][1] == 1
            subset_count += 1
    print("Exact subset counts and isolation checks", subset_count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    filter_checks()
    controls()
    print("Single-thread CPU seconds after imports", process_time()-start)
