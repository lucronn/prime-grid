"""One-sided Jacobi orientations on small complete divisor boxes."""

from collections import Counter
from functools import reduce
from math import gcd, isqrt, prod
from operator import xor

from flint import ctx, fmpz

from quadratic_line_middle import divisors
from quadratic_line_radius import X_BITS
from quadratic_line_radius_boxes import in_box
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_ternary import first_power
from quadratic_line_radius_wheel_trace import offsets, reduce_column, sign_vector, split_primes


def symbol(n, b):
    return int(fmpz(n % b).jacobi(b))


def anchors():
    b = 761_838_257_287
    assert 193_707_721*b == 2**67-1 and X_BITS % 67 == 0
    assert pow(2, X_BITS, b) == 1 and b % 8 == 7 and symbol(-1, b) == -1
    primes = split_primes(2**20)
    assert len(primes) == 41_003 and all(gcd(p, b) == 1 for p in primes)
    assert [symbol(1-z*z, 7) for z in (1, 2, 3)] == [0, 1, -1]
    print("Anchor bits and wheel primes", b.bit_length(), len(primes))


def tiny_basis(a, drop):
    x = 2**a
    h = first_power(x*x)//3**(drop+1)
    step = 8*h
    positions = offsets(x*x//step, 2*x*x//step)
    if not len(positions):
        return None
    order = 0
    while h > 1:
        h //= 3
        order += 1
    primes, basis = [], {}
    for p in split_primes(127):
        vector = sign_vector(p, a, order, positions)
        if vector is None:
            continue
        column, choice = reduce_column(vector, 1 << len(primes), basis)
        if column:
            basis[column.bit_length()-1] = column, choice
            primes.append(p)
        if len(primes) == len(positions):
            return step, list(map(int, positions)), primes, basis
    return None


def signs(d, moduli):
    return sum((symbol(d, p) == -1) << i for i, p in enumerate(moduli))


def pair_coefficients(m, a, moduli, mask, target, stats):
    assert isqrt(m)**2 != m and m % 3
    if gcd(m, moduli[-1]) > 1:
        assert not target
        stats["singular aliases"] += 1
        return 0
    result = 0
    for d in divisors(m):
        e = m//d
        if d > e:
            break
        if not in_box(d, e, a) or d % 8 not in (1, 7) or d % 8 != e % 8:
            continue
        pair = signs(d, moduli) ^ signs(e, moduli)
        assert (pair & mask).bit_count() % 2 == target
        result ^= pair
        stats["unordered pairs"] += 1
    return result


def batch(a, data, b, u, decoder, stats):
    step, positions, primes, basis = data
    moduli = primes+[b]
    x = 2**a
    scale = u*prod(primes)
    limit = min(33, isqrt(x-2)//scale)
    omega = decoder.field.generator(3)
    columns = [0]*len(moduli)
    expected = stale = 0
    first = None
    for j, t in enumerate(range(1, limit+1, 2)):
        n = (x-1)**2-x*(scale*t)**2
        common = gcd(x-1, scale*t)
        if common > 1:
            assert n % common**2 == 0 and n > common
            stats["imprimitive slots"] += 1
            continue
        assert symbol(n, b) == -1 and all(symbol(n, p) == 1 for p in primes)
        rhs = sum((symbol(n+k*step, b) == -1) << i for i, k in enumerate(positions))
        residual, choice = reduce_column(rhs, 0, basis)
        assert not residual
        mask = choice | (1 << len(primes))
        if first is None:
            first = mask
        stats["changed masks"] += first != mask
        tag = decoder.tags[j]
        twisted = decoder.field.mul(tag, omega)
        phases = (tag, twisted, tag ^ twisted)
        answer = len(divisors(n))//2 % 2
        expected ^= tag*answer
        for k in [0, *positions]:
            m = n+k*step
            if not 0 < m < 2*x*x:
                continue
            bits = pair_coefficients(m, a, moduli, mask, k == 0, stats)
            assert (bits & mask).bit_count() % 2 == (answer if not k else 0)
            weighted = phases[8*k % 3]
            for i in range(len(columns)):
                if bits & mask & (1 << i):
                    columns[i] ^= weighted
            if (bits & first).bit_count() % 2:
                stale ^= weighted
            stats["positive aliases"] += k != 0
        stats["labels"] += 1
        stats["3 divides ut"] += u*t % 3 == 0
    if first is not None:
        assert reduce(xor, columns) == expected
        stats["words"] += 1
        stats["stale word misses"] += stale != expected


if __name__ == "__main__":
    ctx.threads = 1
    anchors()
    stats = Counter()
    decoder = Decoder(17)
    for a in range(9, 36, 2):
        for drop in (1, 2):
            data = tiny_basis(a, drop)
            if not data or prod(data[2])**2 > 2**a-2:
                continue
            print("Height, drop, pivots", a, drop, data[2])
            for b in ([2**a-1, 7] if a % 3 == 0 else [2**a-1]):
                for u in (1, 3, 5, 7):
                    batch(a, data, b, u, decoder, stats)
    print("Anchor replay", dict(stats))
    assert stats["words"] and stats["3 divides ut"] and stats["positive aliases"]
