"""Finite independent sections, full folds and a formal coordinate change for E^7."""

from math import gcd, prod

from dyadic import N_BITS, ORDER
from eta import BOUND, euler, seventh
from primitive import multiply
from structure import primes_through


CASCADE = ((2, 5), (10, 11), (10, 41), (11, 23), (11, 89), (11, 683))
ROWS = 41_524_000


def diagonal_index(a, product):
    """Lift a square root of -1/7 at two, then impose odd CRT conditions."""
    target = 2*a+3
    root = 1
    for j in range(3, target):
        if (7*root*root+1) >> j & 1:
            root += 1 << (j-1)
    step = 1 << target
    assert (7*root*root+1) % step == 0
    w = product*pow(product, -1, 21)
    w += 21*product*((root-w)*pow(21*product, -1, step) % step)
    assert 0 < w < step*21*product and w % 21 == 1 and w % product == 0
    k, remainder = divmod(7*w*w+1, step)
    assert remainder == 0 and k % 3 == 1
    return (k-1)//3, w


def section_check():
    primes = primes_through(683)
    product = prod(q for _, q in CASCADE)
    forced = 2
    for h, q in CASCADE:
        assert q in primes and q % 24 != 7 and forced % h == 0
        assert (4**h-1) % q == 0 and (4**h-1) % (q*q)
        assert gcd(forced, q) == 1
        forced *= q
    assert 21*product < 2**36 and forced == 2*product > 2*(ROWS-1)
    assert 8*(ROWS-1)+81 < N_BITS
    checks = 0
    for i in range(16):
        index, w = diagonal_index(2*i, product)
        for j in range(16):
            number = ((3*index+1) << (4*j+3))-1
            if i == j:
                assert number == 7*w*w and w % 7
            else:
                assert any(number % p == 0 and number % (p*p) for _, p in CASCADE)
            checks += 1
    print("finite minor, crossed entries, forced stride, max bit bound",
          ROWS, checks, forced, 8*(ROWS-1)+81)


def fold_check():
    # Each multiple of ORDER contributes 8 times the two-part of its index.
    assert 64*BOUND >= 24*ORDER
    assert 8*(2+N_BITS-6) >= 128
    for bits in range(6, 21):
        count = 1 << (bits-6)
        actual = sum(8*(r & -r) for r in range(1, count+1))
        assert actual == 4*count*(bits-4)
    print("fold multiplicity controls", 15)


def power(poly, exponent, length):
    """The exponent of a unit may be reduced modulo a power of two."""
    mask = (1 << length)-1
    if exponent < 0:
        assert poly & 1
        exponent %= 1 << length.bit_length()
    result = 1
    while exponent:
        if exponent & 1:
            result = multiply(result, poly) & mask
        exponent >>= 1
        poly = multiply(poly, poly) & mask
    return result


def compose_euler(base, variable, length):
    mask = (1 << length)-1
    value = 0
    for bit in bin(base)[2:]:
        value = (multiply(value, variable) & mask) ^ int(bit)
    return value


def inverse_series(length):
    """Find U with U(y) E(y U(y)^24)=1, so Q(x)=x U(x^24)."""
    base = euler(length)
    u = 1
    for _ in range(length.bit_length()+1):
        v = compose_euler(base, power(u, 24, length) << 1, length)
        updated = power(v, -1, length)
        if u == updated:
            assert multiply(u, v) & ((1 << length)-1) == 1
            return u, v
        u = updated
    raise ArithmeticError("Series did not stabilize")


def substitution():
    for h in (32, 128):
        length = (h*61-8)//24+1
        f = seventh(length)
        base = euler(length)
        u, v = inverse_series(length)
        weights = 0
        for k in range(1, 62, 3):
            j = (h*k-8)//24
            count = j//h+1
            # Forward change uses V(y^H)^k, reverse uses E(y^H)^(-k).
            forward = power(v, k, count)
            reverse = power(base, -k, count)
            original = back = 0
            for t in range(count):
                position = j-h*t
                assert 24*position+8 == h*(k-24*t) and position >= 0
                original ^= (u >> position & 1) & (forward >> t & 1)
                back ^= (f >> position & 1) & (reverse >> t & 1)
                weights += 1
            assert original == f >> j & 1
            assert back == u >> j & 1
            assert back == power(base, 7-h*k, j+1) >> j & 1
        print("step, series length, target coefficients, convolution terms",
              h, length, 21, weights)


if __name__ == "__main__":
    section_check()
    fold_check()
    substitution()
