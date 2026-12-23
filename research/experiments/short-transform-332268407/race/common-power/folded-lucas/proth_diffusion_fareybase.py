"""Certify a large irreducible recurrence factor in the summed Farey baseline."""

from math import gcd, lcm
from time import process_time


def power_bounds(exponent, bits=80):
    """Keep lower and upper mantissas times 2^shift for 5^exponent."""
    lower = upper = 1
    shift = 0
    for digit in bin(exponent)[2:]:
        scale = 5 if digit == "1" else 1
        lower = scale*lower*lower
        upper = scale*upper*upper
        trim = max(upper.bit_length()-bits, 0)
        lower >>= trim
        upper = (upper+(1 << trim)-1) >> trim
        shift = 2*shift+trim
    return lower, upper, shift


def threshold(d):
    inverse = pow(d, -1, 32)
    return min(inverse, 32-inverse)


def certificate(level, exponent, factors):
    """Show that 5^exponent is the unique source of the top 5-part."""
    lower, upper, shift = power_bounds(exponent-1)
    cut = 1 << (level-shift)
    assert 8*upper < cut < 12*lower
    assert len(factors) == 2
    for i, divisor in enumerate(factors, 1):
        assert 1 < divisor < lower
        assert (4*i*pow(5, exponent-1, divisor)+1) % divisor == 0
    # The two cuts give sparse supports for the mask or its complement.
    residue = pow(5, exponent, 32*25)
    e = threshold(residue)
    assert 5*min(e, 16-e) < 16
    bound = e*residue//32 % 25
    moment = -(bound*(bound+1)*(2*bound+1)//3) % 25
    assert moment
    print("Level, exponent, e, prefix mod 25, active square sum mod 25",
          level, exponent, e, bound, moment)


def mask(d, root, height):
    """Multiply a root of -1 by the single combined power of two."""
    part = root*pow(2, height-3, d) % d
    return (d % 32 in (9, 13, 21)) ^ (32*min(part, d-part) > threshold(d)*d)


def direct(d, y, k):
    """Original even-root formula before combining level and depth."""
    part = y*pow(2, k-3, 2*d) % (2*d)
    return (d % 32 in (9, 13, 21)) ^ (16*min(part, 2*d-part) > threshold(d)*d)


def controls(level, exponent):
    cut = 1 << level
    special = 5**exponent
    m = special//5
    assert 5*m < cut < 12*m
    classes = []
    common = m//5
    for d in range(3, cut, 2):
        square = -cut*cut % d
        roots = [y for y in range(2, d, 2) if y*y % d == square]
        if not roots:
            continue
        classes.extend((d, y, y*pow(cut, -1, d) % d) for y in roots)
        if d != special:
            common = lcm(common, sum(gcd(j, d) == 1 for j in range(d)))
    assert common % m
    assert sum(d == special for d, y, root in classes) == 1
    for d, y, root in classes:
        assert (root*root+1) % d == 0
        if d != special:
            assert pow(2, common, d) == 1

    def baseline(height):
        k = height+1-level
        result = 0
        for d, y, root in classes:
            bit = direct(d, y, k)
            assert bit == mask(d, root, height)
            result ^= bit
        return result

    # Use a shift preserving all nonspecial denominators and test the whole sum.
    root = pow(2, m, special)
    assert root*root % special == special-1
    offsets = (0, m, common, common+m)
    start = level+2
    witness = next(h for h in range(start, start+m)
                   if sum(mask(special, root, h+s) for s in offsets) % 2)
    values = [baseline(witness+s) for s in offsets]
    assert sum(values) % 2
    print("Control level, root pairs, witness height, four global bits",
          level, len(classes), witness, values)


if __name__ == "__main__":
    start = process_time()
    for n in range(512):
        lo, hi, shift = power_bounds(n)
        assert lo << shift <= 5**n <= hi << shift
    certificate(83_048_199, 35_766_912, (3, 13))
    certificate(41_524_102, 17_883_457, (113, 3))
    controls(10, 4)
    controls(12, 5)
    print("CPU seconds", round(process_time()-start, 4))
