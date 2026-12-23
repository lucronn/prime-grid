"""Binary Hasse and independent cyclic readers for the complete wheel row."""

from collections import Counter
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections import levels
from structure import primes_through


def pascal(length):
    """Bit z^k of powers[n] is [z^k](1+z)^n. The dual is reversed."""
    powers, dual = [], []
    row, reverse = 1, 1 << (length-1)
    for _ in range(length):
        powers.append(row)
        dual.append(reverse)
        row ^= row << 1
        reverse ^= reverse >> 1
    assert row == 1 + (1 << length) and reverse == 1 << (length-1)
    return powers, dual


def fold(terms, multiplier, period, low, s):
    """The constant-term check uses rotations only, without Pascal rows."""
    mask = (1 << period)-1
    poly = 0
    for e in terms:
        poly ^= 1 << (multiplier*e % period)
    result = [poly]
    for bit in range(s+1, -1, -1):
        distance = low << bit
        poly ^= (poly >> distance) | ((poly << (period-distance)) & mask)
        result.append(poly)
    return result


def run(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    stride = size//q
    length = 1 << size.bit_length()
    low = stride//(4*wheel)
    assert length//2 < size < length
    inverse = pow(wheel, -1, length//low)
    powers, dual = pascal(length)
    series = factor(size//2-1)
    stats = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if y % 3 == 0:
            continue
        row = coefficients(series, y)[0]
        terms = [e for e, count in row.items() if count % 2]
        expanded = 0
        for e in terms:
            expanded ^= powers[inverse*e % length]
            stats["negative powers"] += e < 0
        cyclic = fold(terms, inverse, length, low, s)
        plain = fold(terms, 1, length, low, s)
        short = fold(terms, inverse, length//2, low, s)
        radius = isqrt(2*y*y-1)
        for x0 in range(1, stride, 4):
            n0 = 2*y*y-x0*x0
            if (n0+1) % (2 << d) != 1 << d or gcd(n0, wheel) != 1:
                continue
            center = (x0-1)//4
            assert 0 <= 2*size-radius-x0 and 2*size+radius-x0 < 4*size
            indices = []
            for i in range(-2*q, 2*q):
                x = x0+i*stride
                n = 2*y*y-x*x
                if n > 0 and x % 3 and multiplicities(x, y, n)[0]:
                    indices.append(i)
            expected = iter(levels(indices, 4*q))
            stats["starts"] += 1
            for depth in range(s+2, -1, -1):
                step = 1 << depth
                count = 4*q//step
                weight = length-1-(count-1)*step*low
                index = s+2-depth
                for label in range(step):
                    first = -2*q+(2*q+label) % step
                    offset = inverse*center+first*low
                    shift = (weight-offset) % length
                    kernel = dual[shift] >> (length-1-weight)
                    hasse = (kernel & expanded).bit_count() % 2
                    bit = next(expected)
                    assert bit == hasse == (cyclic[index] >> (offset % length)) & 1
                    stats["nodes"] += 1
                    stats["ones"] += bit
                    stats["no inverse"] += bit != (plain[index] >> ((center+first*low) % length)) & 1
                    stats["no offset"] += bit != (cyclic[index] >> ((inverse*center) % length)) & 1
                    stats["half period"] += bit != (short[index] >> (offset % (length//2))) & 1
            assert next(expected, None) is None
    print("Wheel, k, d, s", (wheel, k, d, s), dict(stats))
    return stats


def degree_checks():
    tested = shortened = 0
    for wheel, k, s in ((5, 6, 2), (7, 6, 2), (5, 7, 3)):
        length = 1 << (wheel << k).bit_length()
        low = 1 << (k-s-2)
        q = 1 << s
        powers, _ = pascal(length)
        for depth in range(s+3):
            step = 1 << depth
            count = 4*q//step
            expected = length-1-(count-1)*step*low
            for first in range(-2*q, -2*q+step):
                for center in (0, 1, wheel*low-1):
                    mask = 0
                    for i in range(first, 2*q, step):
                        last = 1 << ((center+i*low*wheel) % length)
                        mask ^= last
                    assert mask.bit_count() == count
                    # Evaluate the selector on each (1+V)^d in descending order.
                    actual = next(d for d in range(length-1, -1, -1)
                                  if (powers[d] & mask).bit_count() % 2)
                    assert actual == expected
                    tested += 1
                    if count > 1:
                        assert actual < length-1 and (powers[-1] & (mask ^ last)).bit_count() % 2
                        shortened += 1
    print("Exact full degrees, changed on shortening", tested, shortened)


def production():
    primes = [p for p in primes_through(65536) if p >= 5 and (p <= 1024 or p % 8 in (1, 7))]
    wheel = prod(primes)
    ell = wheel.bit_length()
    s = 16
    width = ell+s+2
    modulus = 1 << width
    inverse = pow(wheel, -1, modulus)
    assert inverse*wheel % modulus == 1 and 241 in primes
    assert 36*1024 < 175*241 and 241 % 8 == 1
    scale = 1 << 96
    density = scale
    for p in primes:
        if p % 8 in (1, 7):
            density = density*(p-2)**2//(p-1)**2
        else:
            density = density*(p*p-2)//(p*p-1)
    assert 1000*wheel > 826 << ell
    assert 2*1414*55*826*(1 << s) > (2*(1 << s)+3)*1000**2*64
    chance = 48*density//283
    miss = scale
    for _ in range(386):
        miss = up(miss*(scale-chance), scale)
    assert 1000*miss < scale
    print("Second legal point, joint lower, all-miss upper",
          density/scale, chance/scale, miss/scale)
    print("High width, low width, M/2^ell", width, 166490646-width, wheel/(1 << ell))
    for label, value in (("M", wheel), ("inverse", inverse),
                         ("centered inverse", min(inverse, modulus-inverse))):
        print(label, value.bit_length(), value.bit_count())


if __name__ == "__main__":
    total = Counter()
    for shape in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        total.update(run(*shape))
    print("Combined", dict(total))
    assert total["nodes"] == 118960 and total["starts"] == 2960
    assert min(total[k] for k in ("no inverse", "no offset", "half period")) > 0
    degree_checks()
    production()
