"""Exact limited-independence certificate for the quadratic independent signs."""

from fractions import Fraction as F


N = 1 << 21
ORDER = 200
K = F(3465, 1000)
T = F(204, 10000)


def moment(t):
    """Round up K and use tanh(u) <= u for the ambiguity tilt."""
    b = 1+t*K/2
    g = t*t/(2*(1-3*t*t/4))+4*K*t*(b/65536)**2/(1-t*K/4)
    return N*(b-1)/65536+N*g/8


def series(x, order, upper=False):
    term = total = F(1)
    for j in range(1, order+1):
        term = term*x/j
        total += term
    if upper:
        ratio = x/(order+1)
        assert 0 < ratio < 1
        total += term*ratio/(1-ratio)
    return total


def remainder(x, y):
    while x.bit_length() >= y.bit_length():
        x ^= y << (x.bit_length()-y.bit_length())
    return x


def coprime(x, y):
    while y:
        x, y = y, remainder(x, y)
    return x == 1


def check_field():
    """Frobenius irreducibility criterion for X^21 + X^2 + 1."""
    modulus = (1 << 21)+5
    x = 2
    for j in range(1, 22):
        square = sum(1 << (2*i) for i in range(21) if x >> i & 1)
        x = remainder(square, modulus)
        if j in (3, 7):
            assert coprime(modulus, x ^ 2)
    assert x == 2


def main():
    check_field()
    assert K*K > 12 and ORDER % 2 == 0
    first, second = F(55695, 1000), F(86685, 1000)
    threshold = F(110142, 1000)
    assert moment(T) < first and moment(5*T/4) < second
    assert T*(5413-4*K) > threshold
    upper = series(first, 320, True)+F(4, 5)**(ORDER+1)*series(second, 320, True)
    risk = 4*N*(2**20+683)*upper/series(threshold, ORDER)
    assert risk < F(199, 10**13)
    print("Independent coordinates required, random bytes", 8*ORDER, 8*ORDER*21//8)
    print("Attempt upper bound rounded up in units of 1e-17", 1+int(risk*10**17))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable integer checks")
    main()
