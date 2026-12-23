"""Exact size tests for dilations of the binary wheel mask."""

from math import isqrt, prod

from structure import primes_through


def minimum(wheel, length, width):
    """Smallest positive x such that the centered x*M has magnitude < width."""
    assert 1 <= width <= length and 0 < wheel < length and wheel % 2
    left, old = 0, -length
    right, new = 1, wheel
    while abs(new) >= width:
        quotient = abs(old)//abs(new)
        left, right = right, left+quotient*right
        old, new = new, old+quotient*new
    assert left <= right and abs(old) >= width > abs(new)
    assert old*new <= 0 and abs(left*new-right*old) == length
    assert (left*wheel-old) % length == (right*wheel-new) % length == 0
    return right, abs(new), abs(old)


def verify_minimum():
    checked = 0
    for h in range(3, 11):
        length = 1 << h
        for wheel in range(1, length, 2):
            for width in (1, 2, 3, length//4, length//2):
                observed = next(x for x in range(1, length+1)
                                if min(x*wheel % length, -x*wheel % length) < width)
                assert observed == minimum(wheel, length, width)[0]
                checked += 1
    print("Exhaustive minima", checked)


def covers(indices, step, h, free):
    """All translations at once. A word bit records one possible translation."""
    length = 1 << h
    all_words = (1 << length)-1
    ways = [all_words]+[0]*free
    for bit in range(h):
        zeros = ones = all_words
        pattern = all_words//((1 << (1 << bit))+1)
        for index in indices:
            distance = index*step % length
            zero = (pattern >> distance) | ((pattern << (length-distance)) & all_words)
            zeros &= zero
            ones &= all_words ^ zero
        fixed = zeros | ones
        for budget in range(free, 0, -1):
            ways[budget] = (ways[budget] & fixed) | ways[budget-1]
        ways[0] &= fixed
    return ways[-1]


def verify_bits():
    h, free = 10, 5
    length = 1 << h
    checks = passed = wrong = 0
    for hole in range(3):
        indices = [i for i in range(30) if i % 3 != hole]
        single = [i for i in range(30) if i % 3 == hole]
        for step in range(1, length, 2):
            masks = covers(indices, step, h, free)
            checks += length
            if masks:
                assert step in (1, length-1)
                passed += masks.bit_count()
            if step not in (1, length-1):
                wrong += covers(single, step, h, free).bit_count()
    assert passed and wrong
    print("Translations, passing, extra with one class", checks, passed, wrong)


def production():
    primes = [p for p in primes_through(65536) if p >= 5 and (p <= 1024 or p % 8 in (1, 7))]
    wheel = prod(primes)
    q = 1 << 16
    bits = wheel.bit_length()+18
    length = 1 << bits
    inverse = pow(wheel, -1, length)
    lo = isqrt(8*(175*q//1024)**2)//3
    high = isqrt(8*(727*q//1024)**2)//3
    assert lo > 1 << 13 and 3*(high-1) > 1 << 17
    assert 184**386 << 239 < 283**386
    print("Minimum progression sizes", lo, high)
    for missing in range(4):
        modulus = length >> missing
        bound = ((1 << (18-missing))-1)//(3*(lo-1))
        for c in range(1, bound+1, 2):
            value = inverse*c % modulus
            absolute = min(value, modulus-value)
            assert absolute.bit_length() >= 47660
            print("Top free, c, minimum bits", missing, c, absolute.bit_length())
    max_gap = isqrt(8*q*q)
    for w in (18, 32, 64, 128, 1024):
        x, residue, previous = minimum(wheel, length, 1 << w)
        lower = (x+max_gap-1)//max_gap
        if w == 18:
            assert lower > 1 << 47660
        print("Interval width bits, x bits, remainders in bits, A bits",
              w, x.bit_length(), residue.bit_length(), previous.bit_length(), lower.bit_length())
        if w == 18:
            print("Certificate absolute remainders, x leading 32 bits",
                  residue, previous, x >> (x.bit_length()-32))


if __name__ == "__main__":
    verify_minimum()
    verify_bits()
    production()
