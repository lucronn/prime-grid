"""Direct binary digit controls for the shared one-word and two-word filters."""
from fractions import Fraction
from math import gcd, isqrt, lcm


def prime(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n) + 1))


def word(t, n, offset, width):
    # Literal long division of the shifted numerator, only at the small controls.
    return ((t << (offset + width)) // n) % (1 << width)


def bound(denominator, draws, width, step, guard):
    """Union of both short tails of nonzero residues."""
    close = 2*((denominator - 1) // (1 << width))
    multiplicity = (draws + denominator - 1)//denominator
    return Fraction(close*multiplicity*step, draws*(step - guard))


def one_word():
    m, x, width, draws = 8, 1, 3, 1 << 15
    pairs = [(1, 1), (3, 1)]
    base = 1 << m
    w = 1 + x*(base//4)
    common = lcm(*(u for u, _ in pairs))**2*x*w
    exponent = (base//4)*common
    assert exponent == 37440
    numbers = []
    for u, s in pairs:
        norm = u*u + 4*s*s
        assert w % norm == 0 and (u*x)**2 + norm < base//2
        h = u*u*x*(w//norm)
        assert common % h == 0 and common//h % 2 == 1
        numbers.append(1 + base*h)
    assert numbers == [3329, 11521]
    step = base >> width
    guard = (draws + min(numbers) - 1)//min(numbers)
    accepted = (draws//step)*(step - guard)
    for n in numbers:
        actual = prime(n)
        assert gcd((1 << exponent) + 1, n) == (n if actual else 1)
        h = (n - 1)//base
        matches = 0
        for t in range(draws):
            if t % step < guard:
                continue
            assert t % n != 0
            reference = word(t, base, 0, width)
            assert reference == word(h*t, n, 0, width)
            matches += word(t, n, exponent - m, width) == reference
        if actual:
            assert matches == accepted
        else:
            assert Fraction(matches, accepted) <= bound(n, draws, width, step, guard)
        print("one word: n, prime, accepted, matches", n, actual, accepted, matches)


def two_words():
    m, width, draws = 8, 3, 1 << 12
    labels = (1, 3, 5, 7)
    common = lcm(*labels)
    base = 1 << m
    bits = max(labels).bit_length()
    k = (m + bits + 1)//2
    high, low = common << (m - 1), common << (k - 1)
    step = base >> width
    guard = draws//base
    accepted = (draws//step)*(step - guard)
    for h in labels:
        n = 1 + base*h
        upper = gcd((1 << high) - 1, n)
        lower = gcd((1 << low) - 1, n)
        active = prime(n) and lower == 1
        if prime(n):
            assert upper == n
        else:
            assert upper == lower
        selected = 0
        for t in range(draws):
            if t % step < guard:
                continue
            assert t % n != 0
            reference = word(-t, base, 0, width)
            assert reference == word(-h*t, n, 0, width)
            equal_high = word(t, n, high - m, width) == reference
            equal_low = word(t, n, low - m, width) == reference
            if active:
                assert equal_high
            selected += equal_high and not equal_low
        if active:
            assert Fraction(accepted - selected, accepted) <= bound(n, draws, width, step, guard)
        elif prime(n):
            assert selected == 0
        else:
            denominator = n//upper
            assert Fraction(selected, accepted) <= bound(denominator, draws, width, step, guard)
        print("two words: n, prime, active, accepted, selected",
              n, prime(n), active, accepted, selected)


def target_bounds():
    m, width, size = 125_000_000, 32, 332_192_890
    assert size - 332_192_839 == 51 and size - 332_192_882 == 8
    assert m - width - 51 > 128
    m2, extra = 332_192_816, 3225
    assert m2 - width - extra - 8 > 128
    tiny = Fraction(1, 1 << 128)
    error = Fraction(257, 256)*Fraction(2, 1 << width)/(1 - tiny)
    assert 6_000_000*error < Fraction(280489, 100_000_000)
    assert 8_994_752*error < Fraction(420487, 100_000_000)
    for count in (1, 6_000_000, 8_994_752, 11_592_535):
        print("labels, upper expectation", count, float(count*error))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    target_bounds()
    one_word()
    two_words()
