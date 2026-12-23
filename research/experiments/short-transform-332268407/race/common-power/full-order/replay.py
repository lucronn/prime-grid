"""Independent ideal squaring using root lifting and exact scalar divisions."""
from math import prod


def square(m, a, r):
    # Hensel lift the root modulo a to a root modulo a^2.
    quotient, remainder = divmod(r*r-r+m, a)
    if remainder:
        raise ArithmeticError("invalid input ideal")
    lift = -quotient*pow(2*r-1, -1, a) % a
    return a*a, r+a*lift, 1


def times_two(m, a, r):
    if a%2:
        return 2*a, r+(r%2)*a, 1
    if r%2:
        return a//2, r, 2
    if (r*r-r+m)%(2*a) == 0:
        return 2*a, r, 1
    return 2*a, r+a, 1


def operations(p, exponent):
    """Trace only the normalized ideals, recording the scalar at every swap."""
    m = (p+1)//4
    a, r = 2, 0
    for bit in bin(exponent)[3:]:
        for operation in ([square,times_two] if bit == "1" else [square]):
            a, r, content = operation(m,a,r)
            real, imag, denominator = 1, 0, content
            while True:
                r = (r+(a-1)//2)%a - (a-1)//2
                next_a, remainder = divmod(r*r-r+m, a)
                if remainder:
                    raise ArithmeticError("invalid lifted ideal")
                if next_a >= a:
                    break
                real, imag = -r*real-m*imag, real+(1-r)*imag
                denominator *= a
                a,r = next_a,1-r
            yield operation is square, real, imag, denominator
    if a != 1:
        raise ArithmeticError("power is not principal")


def replay(p, exponent, modulus):
    # Carry one factor of each future denominator. At a division the
    # current residues are exact multiples, even at primes dividing a.
    m = (p+1)//4
    steps = list(operations(p,exponent))
    precision = modulus*prod(row[-1] for row in steps)
    x, y = 2, 0
    for squared, u, v, denominator in steps:
        if squared:
            x, y = (x*x-m*y*y)%precision, (y*(2*x+y))%precision
        else:
            x, y = 2*x, 2*y
        real = (x*u-m*y*v)%precision
        imag = (x*v+y*(u+v))%precision
        x, left = divmod(real,denominator)
        y, right = divmod(imag,denominator)
        if left or right:
            raise ArithmeticError("inexact basis change")
        precision //= denominator
    trace = 2*x+y
    sign = 1 if trace%8 == 5 else -1
    return (sign*trace)%modulus, (sign*y)%modulus
