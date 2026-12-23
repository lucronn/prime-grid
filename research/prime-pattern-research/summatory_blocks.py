"""Monic remainder trees, weighted factorials and the effect of shared small factors."""

from collections import Counter
from math import factorial, gcd, isqrt, lcm, prod
from time import perf_counter

from divisor_product import fields, power_product, project
from overlap_check import factor
from primitive import divisors
from structure import primes_through
from word_sigma import Q, S, local_sigma


def multiply(f, g, modulus):
    result = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            result[i+j] += a*b
    return [c % modulus for c in result]


def tree(roots, modulus):
    if len(roots) == 1:
        return [(-roots[0]) % modulus, 1], ()
    mid = len(roots)//2
    left = tree(roots[:mid], modulus)
    right = tree(roots[mid:], modulus)
    return multiply(left[0], right[0], modulus), (left, right)


def evaluate(poly, node, modulus):
    divisor, children = node
    work = poly.copy()
    while len(work) >= len(divisor):
        leading = work.pop()
        offset = len(work)+1-len(divisor)
        for j, coefficient in enumerate(divisor[:-1]):
            work[offset+j] = (work[offset+j]-leading*coefficient) % modulus
    if children:
        for child in children:
            yield from evaluate(work, child, modulus)
    else:
        yield work[0] if work else 0


def rising(start, step, length, modulus):
    if not length:
        return 1
    width = isqrt(length)
    blocks = length//width
    polynomial = tree([-step*j for j in range(width)], modulus)[0]
    points = tree([start+step*width*k for k in range(blocks)], modulus)
    result = 1
    for value in evaluate(polynomial, points, modulus):
        result = result*value % modulus
    for j in range(blocks*width, length):
        result = result*(start+step*j) % modulus
    return result


def weighted(length, modulus):
    """Return factorial, hyperfactorial and harmonic sum for a unit prefix."""
    if not length:
        return 1, 1, 0
    width = isqrt(length)
    starts = list(range(0, length-width+1, width))
    points = tree(starts, modulus)
    roots = list(range(-1, -width-1, -1))
    polynomial = tree(roots, modulus)[0]
    derivative = [j*c % modulus for j, c in enumerate(polynomial) if j]
    ordinary = weighted_product = 1
    harmonic = 0
    values = evaluate(polynomial, points, modulus)
    slopes = evaluate(derivative, points, modulus)
    for start, value, slope in zip(starts, values, slopes, strict=True):
        ordinary = ordinary*value % modulus
        weighted_product = weighted_product*pow(value, start, modulus) % modulus
        harmonic = (harmonic+slope*pow(value, -1, modulus)) % modulus
    for bit in range(width.bit_length()):
        subset = [r for r in roots if (-r >> bit) & 1]
        component = tree(subset, modulus)[0]
        for value in evaluate(component, points, modulus):
            weighted_product = weighted_product*pow(value, 1 << bit, modulus) % modulus
    for i in range(len(starts)*width+1, length+1):
        ordinary = ordinary*i % modulus
        weighted_product = weighted_product*pow(i, i, modulus) % modulus
        harmonic = (harmonic+pow(i, -1, modulus)) % modulus
    return ordinary, weighted_product, harmonic


def polynomial_controls():
    lengths = [*range(20), 63, 64, 65, 111, 512, 999, 1023, 1024, 4095, 4096]
    stats = Counter()
    auxiliary = fields(Q)
    for modulus in (4099, 4099**3, Q**3, *auxiliary):
        for n in lengths:
            expected = (factorial(n) % modulus, power_product(range(1, n+1), modulus),
                        sum(pow(i, -1, modulus) for i in range(1, n+1)) % modulus)
            assert weighted(n, modulus) == expected
            stats["factorial triples"] += 1
            for start, step in ((27, 4099), (0, 0), (Q*pow(2, S, modulus)-1, 105*Q*pow(2, S, modulus))):
                direct = 1
                for j in range(n):
                    direct = direct*(start+j*step) % modulus
                assert rising(start, step, n, modulus) == direct
                stats["rising products"] += 1
    print("tree checks, square root widths", dict(stats), [isqrt(v) for v in (Q, *auxiliary)])


def raw_controls():
    primes = primes_through(10_000)
    stats = Counter()
    for q in (11, 23, 47):
        for s in (6, 7, 8, 9):
            h = q << s
            k = 3*pow(h, -1, 5) % 5
            step = 5*h
            for b in range(24):
                raw = [h*(k+5*(4*b+i))-1 for i in range(4)]
                if 4*(raw[-1]+1) >= 1 << (3*s):
                    continue
                assert isqrt(raw[-1]) < primes[-1]
                each = [Counter(dict(factor(n, primes))) for n in raw]
                full = sum(each, Counter())
                maximum = Counter()
                for parts in each:
                    maximum |= parts
                kept = sum((part for part in each if all(p > 7 for p in part)), Counter())
                remove = Counter({p: e for p, e in factor(factorial(len(raw)), primes) if step % p})
                assert remove <= full and full-remove <= maximum
                assert prod(p**e for p, e in maximum.items()) == lcm(*raw)
                for p, exponent in full.items():
                    power = p
                    extra = remainder = 0
                    while power <= raw[-1]:
                        root = -raw[0]*pow(step, -1, power) % power
                        extra += max(0, (len(raw)-1-root)//power)
                        remainder += root < len(raw) % power
                        power *= p
                    assert extra == exponent-maximum[p] and remainder == exponent-remove[p]
                stats["blocks"] += 1
                stats["overlap"] += full != maximum
                stats["composite positions removed"] += sum(gcd(n, 105) > 1 for n in raw)
                for parts in (full, maximum, full-remove, kept):
                    zero = local_sigma(parts.items(), q) == 0
                    singular = any(p % q == q-1 and e % 2 for p, e in parts.items())
                    guarded = all(e+1 < (q-1)//2 for e in parts.values())
                    if guarded:
                        assert singular == zero
                    stats["guarded"] += guarded
                    stats["unguarded mismatch"] += singular != zero
                    if parts != kept:
                        assert all(e == full[p] for p, e in parts.items() if p > 4)
                        assert all(parts[p] == e for p, e in full.items() if p > 4)
                if all(e+1 < (q-1)//2 for e in full.values()):
                    answers = [local_sigma(part.items(), q) == 0
                               for part in (full, maximum, full-remove, kept)]
                    assert len(set(answers[:3])) == 1
                    stats["extra unscreened zero"] += answers[0] and not answers[3]
    print("valuation comparisons", dict(stats))


def regular_controls():
    checks = 0
    for q in (11, 23, 47):
        primes = fields(q)
        modulus = q**3*prod(primes)
        step = (q << 9)*105
        # Each term is 2 mod 3,5,7 and -1 mod q.
        first = (q << 9)*(3*pow(q << 9, -1, 105) % 105)-1
        for b in range(8):
            start = first+4*b*step
            row = [start+i*step for i in range(4)]
            assert all(gcd(n, 105) == 1 for n in row)
            assert all(gcd(n, m) == 1 for i, n in enumerate(row) for m in row[:i])
            assert rising(start, step, 4, modulus) == prod(row) % modulus
            ds = [divisors(n) for n in row]
            full = [1]
            for part in ds:
                full = [a*d for a in full for d in part]
            result = project(power_product(full, modulus), q, primes)
            for p, c, value in zip((q**3, *primes), (q-1, *((v-1)//q**2 for v in primes)), result):
                direct = 1
                for d in full:
                    direct = direct*pow(d, c*d, p) % p
                assert direct == value
            checks += 1
    print("regular full-sieve blocks", checks)


if __name__ == "__main__":
    for check in (polynomial_controls, raw_controls, regular_controls):
        start = perf_counter()
        check()
        print(check.__name__, "elapsed ms", 1000*(perf_counter()-start))
