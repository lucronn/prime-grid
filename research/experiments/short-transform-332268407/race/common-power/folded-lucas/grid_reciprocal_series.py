"""Binary divisor-pair reads from Jacobi and scalar triangular series."""
from collections import defaultdict
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_reciprocal_binary import DEGREE, advance, encode
from grid_reciprocal_flat import HEIGHT, N, SMALL_Y, TRIALS, wheel_bounds
from grid_reciprocal_strip_bounds import COUNT
from grid_strip_holdout import small_primes


def levels():
    primes = [p for p in small_primes(389) if p % 4 == 1]
    assert len(primes) == 36
    return {p: [r for r in range(1, (p+1)//2) if pow(r, (p-1)//2, p) == 1]
            for p in primes}


def exponents(p, r, limit):
    """Exponents for theta at one opposite pair of residue classes."""
    yield 0
    for j in range(1, isqrt(2*limit//p)+3):
        for e in (p*j*(j-1)//2+r*j, p*j*(j+1)//2-r*j):
            if e <= limit:
                yield e


def times_sparse(value, shifts, keep):
    result = 0
    for shift in shifts:
        result ^= value << shift
    return result & keep


def scalar_log(p, r, limit):
    """Multiply the derivative by the Frobenius product for the reciprocal."""
    terms = sorted(exponents(p, r, limit))
    keep = (1 << (limit+1))-1
    value = sum(1 << e for e in terms if e % 2)
    stride = 1
    while stride*r <= limit:
        value = times_sparse(value, (stride*e for e in terms if stride*e <= limit), keep)
        stride *= 2
    return value


def rotate(value, k, p):
    k %= p
    return ((value << k) & ((1 << p)-1)) ^ (value >> (p-k))


def jacobi_log(p, limit):
    """Recover the common z derivative modulo z^p-1 via its two-term numerator."""
    shifts = []
    for j in range(1, isqrt(2*limit)+1):
        e = j*(j+1)//2
        if e > limit:
            break
        # (1+z)F has coefficient z^(-j)+z^(j+1). Differentiate before reduction.
        deriv = 1 << ((-j if j % 2 else j+1) % p)
        for v in range(-j, j+1):
            deriv ^= 1 << ((v+1) % p)
        shifts.append((e, j, deriv))
    output = [0]*(limit+1)
    for n in range(1, limit+1):
        rhs = 0
        for e, j, correction in shifts:
            if e > n:
                break
            if e == n:
                rhs ^= correction
            prev = output[n-e]
            rhs ^= rotate(prev, -j, p) ^ rotate(prev, j+1, p)
        # Solve (1+z)B=rhs using the zero constant coordinate of B.
        value = rhs & ~1
        stride = 1
        while stride < p:
            value ^= value << stride
            stride *= 2
        value &= (1 << p)-1
        assert value ^ rotate(value, 1, p) == rhs
        output[n] = value
    return output


def product_check(p, jacobi):
    """Check the literal product divided by a Q-independent scalar."""
    size = 128
    support = [(j*(j+1)//2, j) for j in range(isqrt(2*size)) if j*(j+1)//2 < size]
    values = [0]*size
    for e, j in support:
        values[e] = 1 << ((-j if j % 2 else j+1) % p)
    step = 1
    while step < size:
        result = [0]*size
        for e, j in support:
            offset = step*e
            if offset >= size:
                break
            for n in range(size-offset):
                result[n+offset] ^= (rotate(values[n], -step*j, p)
                                     ^ rotate(values[n], step*(j+1), p))
        values = result
        step *= 2
    for n in range(1, size):
        assert values[n] == jacobi[n] ^ rotate(jacobi[n], step, p)


def compare_series(table):
    limit = 1024
    tau = [0]*(limit+1)
    sigma = [0]*(limit+1)
    for d in range(1, limit+1):
        for n in range(d, limit+1, d):
            tau[n] += 1
            sigma[n] += d*d
    checked = 0
    for p, reps in table.items():
        scalar = 0
        for r in reps:
            scalar ^= scalar_log(p, r, limit)
        jacobi = jacobi_log(p, limit)
        product_check(p, jacobi)
        independent = [0]*(limit+1)
        for d in range(1, limit+1):
            bit = (1 << (d % p)) ^ (1 << (-d % p))
            for n in range(d, limit+1, d):
                independent[n] ^= bit
        assert independent == jacobi
        select = sum(1 << r for r in reps)
        for n in range(1, limit+1, 2):
            assert sigma[n] % 8 == tau[n] % 8
            bit = (jacobi[n] & select).bit_count() % 2
            extra = len(reps)*tau[n//p] if n % p == 0 else 0
            assert (bit+extra) % 2 == (scalar >> n) & 1
            if pow(n, (p-1)//2, p) == p-1:
                assert bit == tau[n]//2 % 2
                checked += 1
    assert checked == 9048
    print("Jacobi coefficients, odd projections, nonsquare level checks",
          len(table)*limit, len(table)*limit//2, checked)


def section_masks(limit):
    """Masks for gathering bits 0,2,4,... into contiguous locations."""
    size = 1 << limit.bit_length()
    full = (1 << size)-1
    masks = []
    gap = 1
    while gap < size:
        masks.append(full//((1 << gap)+1))
        gap *= 2
    return masks


def section(value, parity, masks):
    if not masks:
        return value
    value = (value >> parity) & masks[0]
    gap = 1
    for mask in masks[1:]:
        value = (value | (value >> gap)) & mask
        gap *= 2
    return value


def ratio_read(planes, p, r, target):
    """Binary sections on each field bit, starting with an odd target."""
    assert target % 2
    terms = list(exponents(p, r, target))
    even = [e//2 for e in terms if e % 2 == 0]
    odd = [e//2 for e in terms if e % 2]
    target //= 2
    keep = (1 << (target+1))-1
    planes = [times_sparse(times_sparse(value, even, keep), odd, keep) for value in planes]
    while target:
        keep = (1 << (target+1))-1
        shifts = [e for e in terms if e <= target]
        masks = section_masks(target)
        planes = [section(times_sparse(v, shifts, keep), target % 2, masks) for v in planes]
        target //= 2
    return sum(value << bit for bit, value in enumerate(planes))


def strip_read(starts_by_p, table, stride, width):
    target = stride*(width+1)-1
    words = [0, 0]
    first = third = 1
    weights = []
    for _ in range(width*sum(map(len, starts_by_p.values()))):
        first = advance(first)
        third = advance(advance(advance(third)))
        weights.append(first | (third << DEGREE))
    for p, starts in starts_by_p.items():
        if not p:
            continue
        planes = [0]*(2*DEGREE)
        for j, a in starts:
            for d in range(1, width+1):
                index = (target-a-stride*d)//2
                value = weights[j*width+d-1]
                while value:
                    bit = value & -value
                    planes[bit.bit_length()-1] ^= 1 << index
                    value ^= bit
        for r in table[p]:
            answer = ratio_read(planes, p, r, target)
            words[0] ^= answer & ((1 << DEGREE)-1)
            words[1] ^= answer >> DEGREE
    return tuple(words)


def strip_check(table):
    wheel, q, width = 2*5*13*17, 3, 4
    stride = wheel*q
    levels = [p for p in table if wheel % p == 0]
    starts = defaultdict(list)
    rows = 0
    for c in range(wheel):
        a = 1+q*c
        if gcd(a, wheel) != 1:
            continue
        level = next((p for p in levels if pow(a, (p-1)//2, p) == p-1), None)
        starts[level].append((rows, a))
        rows += 1
    assert {p: len(s) for p, s in starts.items()} == {5: 384, 13: 192, 17: 96, None: 96}
    start = process_time()
    readings = strip_read(starts, table, stride, width)
    elapsed = process_time()-start
    labels = [(j*width+d, fmpz(a+stride*d)) for p, group in starts.items() if p
              for j, a in group for d in range(1, width+1)]
    start = process_time()
    primes = {i for i, n in labels if n.is_prime()}
    direct = process_time()-start
    expected = {i for i, n in labels if int(n.divisor_sigma(0))//2 % 2}
    assert primes <= expected and encode(expected) == readings
    assert (len(primes), len(expected-primes), readings) == (1183, 92, (938042, 5126015))
    print("Assigned rows by p, positions, prime and extra marks, words",
          {p: len(s) for p, s in starts.items()}, len(labels), len(primes),
          len(expected-primes), readings)
    print("Section read and direct primality CPU ms", elapsed*1000, direct*1000)


def bounds(table):
    two = arb(2)
    assert len(table) == 36 and max(table) < SMALL_Y
    assert sum(map(len, table.values())) == 1625
    assert all(4*len(reps) == p-1 for p, reps in table.items())
    expected = sum(len(reps)*two**-j for j, reps in enumerate(table.values(), 1))
    lower, _ = wheel_bounds()
    missed = TRIALS*two**(-len(table))/lower
    success = arb("0.50010524591")-missed
    assert missed < arb("2.168e-8") and success > arb("0.5001052242")
    assert N == 332_192_810 and HEIGHT == N+44 and COUNT < 2**23
    assert max(table) < 2**9
    power = N//2-5
    collision = COUNT*2**13*two**((HEIGHT+1)/arb(4))
    assert collision < two**83_048_251
    assert two**power-collision > two**166_096_399
    print("Mean scalar fractions per accepted proposal, missed, success", expected, missed, success)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    ctx.prec = 180
    table = levels()
    compare_series(table)
    strip_check(table)
    bounds(table)
