"""Two exact locators for returns of the prime above two."""

from math import gcd, isqrt

from class_orbit import reduce_form
from dyadic import N_BITS


def odd_root(e, a, power):
    """Return b = 1 mod a with b² = 1−4Q mod a^power, and the modulus."""
    if not power:
        return 0, 1
    discriminant = 1 - (a << (e + 2))
    inverse = 1
    depth = 1
    modulus = a
    while depth < power:
        depth = min(2*depth, power)
        modulus = a**depth
        error = (3 - (discriminant % modulus)*inverse**2) % modulus
        inverse = inverse * ((error + (error % 2)*modulus) // 2) % modulus
    return discriminant*inverse % modulus, modulus


def jump(e, a, exponent):
    """P^t = P^r * conjugate(A)^q. Solve the two orientation conditions."""
    q, r = divmod(exponent, e)
    root, odd = odd_root(e, a, q)
    # b = 1 mod 2^(r+1), b = -root mod odd.
    shift = (-1 - root)*pow(1 << (r + 1), -1, odd) % odd
    b = 1 + (shift << (r + 1))
    lead = odd << r
    last, remainder = divmod(b*b - 1 + (a << (e + 2)), 4*lead)
    assert not remainder
    return reduce_form(lead, b, last)


def split_power(value, a):
    """Remove the largest whole power of a, using logarithmically many divisions."""
    if a <= 1 or not value:
        raise ValueError("Require a nonzero value and base above one")
    powers = []
    power = a
    while power <= abs(value) and value % power == 0:
        powers.append(power)
        power *= power
    exponent = 0
    for i in range(len(powers)-1, -1, -1):
        quotient, remainder = divmod(value, powers[i])
        if not remainder:
            exponent += 1 << i
            value = quotient
    return exponent, value


def decode_form(e, a, form):
    """Read a signed distance only when the ideal has the right orientation."""
    lead, b, _ = form
    r = (lead & -lead).bit_length() - 1
    q, odd = split_power(lead >> r, a)
    if odd != 1:
        return None
    if r and b % 4 == 3:
        r = -r
    if q:
        if (b - 1) % (2*a) == 0:
            q = -q
        elif (b + 1) % (2*a):
            return None
    return q*e + r


def window(e, a, center, evaluate=jump, width=None):
    if width is None:
        width = e // (4*a.bit_length())
    if not width:
        return set()
    hits = set()
    for t in (center, center + e//2):
        distance = decode_form(e, a, evaluate(e, a, t))
        if distance is not None:
            m = t - distance
            if center - width*e <= m < center + width*e:
                hits.add(m)
    return hits


def first_jumps(e, a):
    width = e // (4*a.bit_length())
    hits = window(e, a, 3*width*e)
    assert len(hits) <= 1
    return next(iter(hits), None)


def tight_jumps(e, a):
    """Use the exact small-norm threshold for the two prescribed jumps."""
    if a >= 1 << e:
        return None
    radius = (e + 3) // 4
    width = e // (4*a.bit_length())
    while a**(2*width + 1) < 1 << (e - 2*radius):
        width += 1
    hits = window(e, a, 3*width*e, width=width)
    assert len(hits) <= 1
    return next(iter(hits), None)


def signed_residue(value, bits):
    modulus = 1 << bits
    return (value + modulus//2) % modulus - modulus//2


def check_roots(e, a, q, w, first, second):
    """Recover r,u,v and certify the ideal orientation for a return qe+r."""
    if first <= 0 or second <= 0:
        return None
    r = (first & -first).bit_length() - 1
    if not 0 < r < e:
        return None
    u2 = first >> r
    v2, remainder = divmod(second, a << (e-r))
    if remainder:
        return None
    u, v = isqrt(u2), isqrt(v2)
    if w < 0:
        v = -v
    if u*u != u2 or v*v != v2 or u*v != w:
        return None
    if gcd(u, a) != 1 or (v - (u << r)) % a:
        return None
    return q*e + r


def from_product(e, a, q, w):
    if q < 1:
        return None
    total = a**q + w
    discriminant = total*total - ((a*w*w) << (e+2))
    if discriminant < 0:
        return None
    gap = isqrt(discriminant)
    if gap*gap != discriminant or (total - gap) % 2:
        return None
    x, y = (total + gap) // 2, (total - gap) // 2
    return check_roots(e, a, q, w, x, y) or check_roots(e, a, q, w, y, x)


def locate_residue(e, a, top, bits):
    """Require a^top < 2^(e-bits) and a^top/(2 sqrt(Q)-1) < 2^(bits-1)."""
    c = signed_residue(pow(a, top, 1 << bits), bits)
    # The size bound alone often discards the entire interval.
    length = a.bit_length()
    if 2*(abs(c).bit_length()-1) + e + length >= 2*length*top:
        return None
    removed, w = split_power(-c, a)
    return from_product(e, a, top - removed, w)


def first_residue(e, a):
    length = a.bit_length()
    top = 3*e // (4*length)
    if not top:
        return None
    return locate_residue(e, a, top, e - top*length)


def ambiguity(e, a, order):
    if order is None or order % 2:
        return None
    left, middle, right = jump(e, a, order // 2)
    assert left > 1 and (left == middle or left == right)
    divisor = left if left == middle else 2*left - middle
    value = (a << (e + 2)) - 1
    assert 1 < divisor < value and value % divisor == 0
    return divisor


def target():
    e = N_BITS - 2
    top = 5_932_128
    limit = 1 << 28
    excess = 28*(2*top-1) - e - 1
    last = (limit*excess - 1) // (2*top - 1)
    assert excess % 2 == 0
    bits = excess // 2
    precision = bits + 64
    assert precision <= e - 28*top
    mask = (1 << precision) - 1
    chain = bin(top)[3:]
    closest = mask
    for d in range(1, last+1, 2):
        a = limit - d
        x = a
        for step in chain:
            x = x*x & mask
            if step == "1":
                x = x*a & mask
        if d % 2048 == 1:
            assert x == pow(a, top, mask + 1)
        closest = min(closest, x, mask+1-x)
    assert closest >= 1 << bits
    bound = (top+1)*e + e - 28*top + 1
    width = e // (4*28)
    print("odd parts, precision, minimum surplus, order lower",
          (last+1)//2, precision, closest.bit_length()-1-bits, bound)
    print("target T, two-jump exclusive end, residue exclusive end",
          width, 4*width*e, (3*e//(4*28) + 1)*e)


if __name__ == "__main__":
    target()
