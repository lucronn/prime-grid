"""Quarter-power certificate and two modular reductions for the packed prime grid."""

from math import prod
from statistics import median
from time import process_time, process_time_ns

from flint import ctx, fmpz
from gmpy2 import mpz, powmod

from grid_axis_mark import K, jump_exponent
from grid_axis_packed import choices, multiplier
from grid_record_shortbasis import GOLD, RADIX, digits, transform
from grid_strip_holdout import small_primes


def quarter_target(y):
    """The signed square root of minus one from quartic reciprocity."""
    assert y % 4 == 0 and y % 3
    return y if y % 3 == 2 else -y


def three_blocks(h, k, exponent):
    """Compute three to the exponent in a signed Montgomery representation."""
    mask = (mpz(1) << k) - 1
    n = 1 + (h << k)
    scale = mpz(1) << (3*k)
    assert 3*n < scale and exponent > 0
    v = 3*scale % n
    for bit in exponent.digits(2)[1:]:
        v = v*v
        if bit == "1":
            v *= 3
        v = (v >> k) - h*(v & mask)
        v = (v >> k) - h*(v & mask)
        v = (v >> k) - h*(v & mask)
    for _ in range(3):
        v = (v >> k) - h*(v & mask)
    return v % n


def convolution(left, right, length, cyclic=False):
    """Exact reduced-size digit convolution on the Goldilocks field."""
    a = digits(int(left))
    b = digits(int(right))
    assert len(a) <= length and len(b) <= length
    assert cyclic or len(a)+len(b)-1 <= length
    assert 2*min(len(a), len(b))*(RADIX//2)**2 < GOLD
    omega = pow(7, (GOLD-1)//length, GOLD)
    assert pow(omega, length//2, GOLD) == GOLD-1
    fa = transform(a + [0]*(length-len(a)), omega)
    fb = fa if left == right else transform(b + [0]*(length-len(b)), omega)
    product = [x*y % GOLD for x, y in zip(fa, fb, strict=True)]
    coeffs = transform(product, pow(omega, -1, GOLD))
    inv_length = pow(length, -1, GOLD)
    result = 0
    for c in reversed(coeffs):
        c = c*inv_length % GOLD
        result = result*RADIX + (c-GOLD if c > GOLD//2 else c)
    return result


def wrapped_chain(h, k, exponent):
    """Test the shortened low product and cyclic correction at every step."""
    b = 1 << k
    n = 1 + b*h
    scale = b**3
    assert 3*n < scale
    d = (h-b*h*h) % (b*b)
    slots = 1
    while RADIX**slots < scale*RADIX:
        slots *= 2
    low_slots = 1
    while low_slots < 2*((2*k+19)//20+1)-1:
        low_slots *= 2
    wrap = RADIX**slots - 1
    rotation = pow(b*b, -1, wrap)
    inverse = pow(scale, -1, n)
    v = 3*scale % n
    steps = 0
    for bit in bin(exponent)[3:]:
        z = convolution(v, v, 2*slots)
        assert z == v*v
        if bit == "1":
            z *= 3
        q, low = divmod(z, b)
        truncated = convolution(d, z % (b*b), low_slots)
        c = (q-truncated) % (b*b)
        m = low + b*c
        correction = convolution(m, h, slots, cyclic=True)
        v = ((q-c-correction)*rotation) % wrap
        if 2*v > wrap:
            v -= wrap
        assert abs(v) < n and v*scale == z-m*n
        assert v % n == z*inverse % n
        steps += 1
    return v*inverse % n, steps


def controls():
    f = mpz(prod(p for p in small_primes(211) if p % 4 == 1))
    weights = choices(4, 5)
    tags = [multiplier(j, 5, weights) for j in range(16)]
    labels = steps = ntt_labels = 0
    counts = [0, 0]
    for k in range(160, 258, 2):
        q = mpz(1) << k
        exponent = jump_exponent(f, k, 5, weights)//2
        for tag in tags:
            h = (f*tag)**2
            y = (f*tag) << (k//2)
            n = y*y + 1
            assert n > q*q and h % q > h//q + 1
            assert 4*exponent % (n-1) == 0 and 4*exponent//(n-1) % 4 == 1
            target = quarter_target(y)
            value = three_blocks(h, k, exponent)
            assert value == powmod(3, exponent, n)
            prime = bool(fmpz(int(n)).is_prime())
            assert (value == target % n) == prime
            labels += 1
            if prime:
                counts[int(target > 0)] += 1
            if k == 216 and (prime or ntt_labels < 2):
                wrapped, updates = wrapped_chain(int(h), k, int(exponent))
                assert wrapped == value
                steps += updates
                ntt_labels += 1
    print("Labels, primes by target sign, transform chains, transform steps",
          labels, counts, ntt_labels, steps)


def layout():
    """Verify exact transform slots, roots and coefficient bounds by integer arithmetic."""
    assert fmpz(GOLD).is_prime() and RADIX == 2**20
    # An extra digit suffices for all carries when converting to balanced digits.
    full = (3*K+19)//20 + 1
    short = (2*K+19)//20 + 1
    square, low, wrap = (v << 20 for v in (34, 24, 17))
    assert 2*full-1 <= square and 2*short-1 <= low and full <= wrap
    assert 2*full*(RADIX//2)**2 < GOLD
    for length in (square, low, wrap):
        assert (GOLD-1) % length == 0
        omega = pow(7, (GOLD-1)//length, GOLD)
        assert pow(omega, length, GOLD) == 1
        for p in (2, 3, 17):
            if length % p == 0:
                assert pow(omega, length//p, GOLD) != 1
    print("Digit bounds, slots per convolution, new and full totals",
          full, short, square, low, wrap, square+low+wrap, 3*square)


def ordinary(h, k, exponent):
    n = 1 + (h << k)
    value = mpz(3)
    for bit in exponent.digits(2)[1:]:
        value = value*value
        if bit == "1":
            value *= 3
        value %= n
    return value


def benchmark():
    for k in (512, 2048, 4096, 8192):
        f = mpz(1)
        for p in small_primes(2*k):
            if p % 4 == 1:
                if (f*p).bit_length() > k-k//64:
                    break
                f *= p
        h = f*f
        n = 1 + (h << k)
        assert h % (1 << k) > (h >> k) + 1
        exponent = 25*(n-1)//4
        clocks = [[], [], []]
        results = []
        for order in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            for which in order:
                start = process_time_ns()
                if which == 0:
                    value = powmod(3, exponent, n)
                elif which == 1:
                    value = ordinary(h, k, exponent)
                else:
                    value = three_blocks(h, k, exponent)
                clocks[which].append((process_time_ns()-start)/1e6)
                results.append(value)
        assert len(set(results)) == 1
        print("k, label bits, power bits, median ms GMP / direct / three blocks",
              k, n.bit_length(), exponent.bit_length(),
              *(round(median(times), 4) for times in clocks))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    layout()
    benchmark()
    print("Single-thread CPU seconds after imports", round(process_time()-start, 3))
