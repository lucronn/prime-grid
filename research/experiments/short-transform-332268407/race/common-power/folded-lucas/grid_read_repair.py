"""Cancel the shifted copies left by a finite cubic tower, then read the grid."""
from math import isqrt
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_prefix_holdout import CENTER, STRIDE
from grid_read_cube import build, cubic_series, displacements, jump, pack
from grid_run_inverse import inverse_ratio, theta
from grid_run_locator import BLOCK, BLOCKS, OFFSETS
from grid_run_theta import odd_pairs
from grid_run_trigger import AFTER
from grid_strip_holdout import small_primes
from proth_eta import EXPONENT


def correction(depth, degree):
    """C_s(u) through u^degree. Only low bits of 3^s are required."""
    if degree == 0:
        return nmod_poly([1], 2)
    size = degree+1
    modulus = 1 << degree.bit_length()
    inverse_three = pow(3, -1, modulus)
    inverse_r = pow(pow(3, depth, 8*modulus), -1, 8*modulus)
    c = -inverse_r % 8
    u = nmod_poly([0, 1], 2)
    # With u=w^3, build x_i=T^i(w) only while it affects this precision.
    cube = u
    factors = []
    while cube:
        factor = (1+cube).pow_trunc(inverse_three, size)
        factors.append(factor)
        cube = (factor+1).pow_trunc(3, size)
    f = nmod_poly([1], 2)
    for factor in reversed(factors):
        f = factor.mul_low(f, size).pow_trunc(inverse_three, size)
    numerator = f.pow_trunc(inverse_r % modulus, size)
    exponent = (-(c+inverse_r)//8) % modulus
    return numerator.mul_low((1+u).pow_trunc(exponent, size), size)


def odd_table():
    """Map each 16-bit chunk to the byte at its odd positions."""
    indices = np.arange(65536, dtype=np.uint16)
    out = np.zeros(65536, dtype=np.uint8)
    for bit in range(8):
        out |= (((indices >> (2*bit+1)) & 1) << bit).astype(np.uint8)
    return out


ODD = odd_table()


def odd_section(word):
    length = 2*((word.bit_length()+15)//16)
    chunks = np.frombuffer(word.to_bytes(length, "little"), "<u2")
    return int.from_bytes(ODD[chunks].tobytes(), "little")


def axis(left, right, stride):
    """As in grid_read_cube.cpp, now with a whole polynomial per entry."""
    for j in range(0, len(left), 5*stride):
        for k in range(j, j+stride):
            block = slice(k, k+5*stride, stride)
            a0, a1, a2, a3, a4 = left[block]
            b0, b1, b2, b3, b4 = right[block]
            left[block] = [0, a0, a2^b0^b1, a4^b1^b2^b3, b3^b4]
            right[block] = [a1^b0, a3^b0^b1^b2, b2^b3^b4, b4, 0]


def corrected_state(step, depth, m, poly):
    """Cartier removes the eighth power on the correction in the first 3 steps."""
    assert m >= 3
    r = 3**depth
    vector, exp, _ = jump(step, depth, 3)
    e0, a = map(int, exp)
    length = 5**(depth-1)
    values = np.array(poly.coeffs(), dtype=np.uint8)
    words = np.zeros(3*len(values), np.uint8)
    words[::3] = values
    mask = pack(words)
    # Multiply the three original terminal coefficients by C_s(x_s^3).
    patterns = np.array([1, 2, 4]) @ vector.reshape(3, length)
    choices = []
    for pattern in range(8):
        value = 0
        for i in range(3):
            if pattern & (1 << i):
                value ^= mask << i
        choices.append(value)
    rows = [choices[i] for i in patterns]
    for _ in range(3, m):
        empty = [0]*length
        if e0 % 2:
            left, right = empty, rows
            e0 = e0//2
        else:
            left, right = rows, empty
            e0 = e0//2+1
        for i in range(depth-1):
            axis(left, right, 5**i)
        rows = [odd_section((x ^ (y << 1) ^ (y << 2) ^ (y << 3)) << (a % 2))
                for x, y in zip(left, right)]
        a = (a+(a % 2)*r)//2
    return rows, e0, a


def multiply_theta(word, offsets, mask):
    value = 0
    for d in offsets:
        value ^= word << d
    return value & mask


def flint_poly(word):
    data = word.to_bytes((word.bit_length()+7)//8, "little")
    return nmod_poly(np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little").tolist(), 2)


def evaluate(depth, limit, rows, e0, a):
    """Substitute w=W(q) after m sections to recover all raw grid parities."""
    size = limit+a+2
    r = 3**depth
    mask = (1 << size)-1
    offsets = [[i*i*3**j for i in range(1, isqrt((size-1)//3**j)+1) if i % 3]
               for j in range(depth+1)]
    # Horner evaluation from the terminal axis back to the first one.
    values = []
    for last in rows:
        value = 0
        for i in range(last.bit_length()-1, -1, -1):
            value = multiply_theta(value, offsets[depth], mask) ^ ((last >> i) & 1)
        values.append(value)
    for j in range(depth-1, 0, -1):
        part = len(values)//5
        for i in range(part):
            value = 0
            for d in range(4, -1, -1):
                value = multiply_theta(value, offsets[j], mask) ^ values[i+part*d]
            values[i] = value
        values = values[:part]
    assert len(values) == 1
    value = values[0]
    for _ in range(e0):
        value = multiply_theta(value, offsets[0], mask)
    # Jacobian W'(q), the denominator, and x_s^(-a/r) without q^(-a).
    value = multiply_theta(value, [i-1 for i in offsets[0] if i % 2], mask)
    den = 1
    for j in range(1, depth+1):
        den ^= multiply_theta(den, [2*k for k in offsets[j]], mask)
    terms = flint_poly(sum(1 << (r*(i*i-1)) for i in range(1, isqrt((size-1)//r+1)+1)
                           if i % 3))
    modulus = 1 << size.bit_length()
    unit = terms.pow_trunc((-a*pow(r, -1, modulus)) % modulus, size)
    f = flint_poly(value).mul_low(unit, size).mul_low(flint_poly(den).inverse_series_trunc(size), size)
    return np.array([int(f[k-1+a]) for k in range(2, limit+1, 3)], bool)


def projection_check():
    """Recover every contributing residue of a general terminal polynomial."""
    size = 2048
    w = theta(size-1)
    ratio = theta(size).right_shift(1)
    for depth in (1, 2, 5, 6):
        r = 3**depth
        inv = pow(r, -1, size)
        power = ratio.pow_trunc(-inv % size, size)
        projected = power.mul_low((1+w.pow_trunc(3, size)).pow_trunc(-inv % 8, size), size)
        assert all(i % 8 == 0 for i, bit in enumerate(projected) if bit)
        for b in range(16):
            monomial = w.pow_trunc(b, size)
            actual = power.mul_low(monomial, size)
            if b % 8 == 0:
                expected = projected.mul_low(monomial, size)
            elif depth % 2 and b % 8 == 2:
                expected = projected.mul_low(w.pow_trunc(b+6, size), size)
            else:
                expected = nmod_poly([], 2)
            assert all(actual[i] == expected[i] for i in range(0, size, 8))


def checks(step):
    """Compare direct reversion, shifted sums, and the corrected transfer."""
    size = 8192
    projection_check()
    exact = inverse_ratio(size)
    for depth in range(1, 7):
        r = 3**depth
        poly = correction(depth, (size-1)//(24*r))
        # Independently construct C_s(w^3)^8 from the true inverse G.
        modulus = 1 << size.bit_length()
        u = nmod_poly([0, 0, 0, 1], 2)
        rhs = exact.pow_trunc(pow(r, -1, modulus), size)
        rhs = rhs.mul_low((1+u).pow_trunc(pow(r, -1, 8)-8+modulus, size), size)
        assert all(i % 24 == 0 for i, value in enumerate(rhs) if value)
        assert all(poly[j] == rhs[24*j] for j in range((size-1)//(24*r)+1))
        partial = cubic_series(depth, size+r)
        for m in (5, 7, 9):
            limit = (size+15) >> m
            numbers = [1+(k << m) for k in range(2, limit+1, 3)]
            expected = np.array([odd_pairs(n) for n in numbers])
            degree = ((limit << m)-16)//(24*r)
            shifts = [24*r*i for i in displacements(depth, degree)]
            raw = evaluate(depth, limit, *corrected_state(step, depth, m, nmod_poly([1], 2)))
            errors = np.array([sum(odd_pairs(n-d) for d in shifts if d < n) % 2
                               for n in numbers], bool)
            assert np.array_equal(raw ^ errors, expected)
            fixed = evaluate(depth, limit, *corrected_state(step, depth, m, poly))
            assert np.array_equal(fixed, expected)
            if not shifts:
                assert all(exact[n-17] == partial[n-17] for n in numbers)
    print("Scaled transfers, shifted sums, exact inverse checks passed")


def pixels(numbers):
    valid = numbers >= 17
    high = int(numbers[-1])
    count = int(valid.sum())
    data = viewer_sieve(high, f"""
        process.stdout.write(primeProgression(last, {count}, {3*STRIDE}).reverse());
    """)
    prime = np.zeros_like(valid)
    prime[valid] = np.frombuffer(data, np.uint8)
    assert all(p == bool(fmpz(int(n)).is_prime()) for n, p in zip(numbers[valid], prime[valid]))
    raw = np.zeros_like(valid)
    raw[valid] = [odd_pairs(int(n)) for n in numbers[valid]]
    assert not (prime & ~raw).any()
    return prime, raw


def diagonal(step):
    k = np.arange(2, CENTER+1, 3)
    numbers = STRIDE*k+1
    m = STRIDE.bit_length()-1
    assert STRIDE == 1 << m and m == 15
    limit = int(k[-1])
    prime, raw = pixels(numbers)
    assert (len(k), int(prime.sum()), int(raw.sum())) == (5461, 829, 939)
    direct = numbers.tolist()
    start = process_time()
    verified = [pow(3, (n-1)//2, n) == n-1 for n in direct]
    elapsed = process_time()-start
    assert np.array_equal(verified, prime)
    print("Direct base-three checks, CPU s", len(verified), round(elapsed, 5))
    for depth in (13, 14, 15):
        unit = 24*3**depth
        degree = (int(numbers[-1])-17)//unit
        shifts = displacements(depth, degree)
        extra = [pixels(numbers-unit*i)[1] for i in shifts]
        copies = np.zeros_like(k)
        for row in extra:
            copies += row
        wrong = (copies % 2).astype(bool)
        print("Depth, copies, changes, missed primes, even overlaps", depth, len(shifts),
              int(wrong.sum()), int((prime & wrong).sum()), int(((copies > 0) & ~wrong).sum()))
        if depth == 14:
            assert shifts == [1, 2]
            example = (extra[0], extra[1])
            assert (int(wrong.sum()), int((prime & wrong).sum()), int((copies == 2).sum())) == (
                1130, 160, 90)
    for depth in (5, 6):
        start = process_time()
        degree = ((limit << m)-16)//(24*3**depth)
        poly = correction(depth, degree)
        state = corrected_state(step, depth, m, poly)
        fixed = evaluate(depth, limit, *state)
        assert np.array_equal(fixed, raw)
        print("Corrected depth, degree, nonconstant terms, matches, CPU s",
              depth, degree, sum(int(x) for x in poly)-1, len(fixed), round(process_time()-start, 3))
    # Strike whole progressions with a squared prime factor.
    keep = fixed.copy()
    for p in small_primes(isqrt(int(numbers[-1])//17)):
        if p >= 5:
            offset = -int(numbers[0])*pow(3*STRIDE, -1, p*p) % (p*p)
            keep[offset::p*p] = False
    assert np.array_equal(keep, prime)
    print("After square removal, primes", int(keep.sum()))
    return numbers, prime, raw, *example


def prize():
    last = range(0, BLOCKS-AFTER, 2)[-1]+AFTER
    with ctx.workprec(160):
        first = 3*BLOCK-1-3*OFFSETS[0]
        lower = (EXPONENT + (arb(first-1)/72).log()/arb(2).log())*arb(5).log()/arb(15).log()
        assert lower > 197427549
        print("Uniform log2 lower bound on the larger dense array length", float(lower))
    for k, bound in [(3*BLOCK-1-3*OFFSETS[0], 209590335),
                     (3*(last+1)*BLOCK-1-3*min(OFFSETS), 209590340)]:
        for gap in (1, 2, 4, 6, 8, 10, 11):
            depth = bound-gap
            with ctx.workprec(160):
                log = EXPONENT*arb(2).log()+arb(k).log()-arb(24).log()-depth*arb(3).log()
                ratio = log.exp()
                degree = int(ratio.floor().unique_fmpz())
                assert ratio-degree > arb("1e-20") and depth > 100
            poly = correction(depth, degree)
            count = sum(int(v) for v in poly)-1
            print("k, depth, correction allowance, nonconstant terms, degree",
                  k, depth, degree, count, poly.degree())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        native = build(folder)
        checks(native)
        diagonal(native)
    prize()
