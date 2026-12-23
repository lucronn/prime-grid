"""Integer constructions for long runs in the Mersenne two-bit condition."""

from math import gcd, log


def bit(x, modulus):
    residue = x*x % modulus
    return int(min(residue, modulus-residue) > modulus//4)


def nearest(numerator, denominator):
    return (numerator+denominator//2)//denominator


def witness(modulus, a, d, step, first, last, outer):
    """Choose the initial integer for one requested run, using integer rounding."""
    length = last-first+1
    # Choose a phase modulo two, then the closest lift to the required center.
    target = (4*d*d*modulus*(2*outer-1) + (modulus*a)**2
              - 4*(d*step*length)**2)
    phase_index = nearest(target, 8*d*modulus)
    residue = phase_index*pow(a, -1, 2*d) % (2*d)
    shift = nearest(modulus*a-4*d*residue-2*d*step*(first+last), 8*d*d)
    return residue+2*d*shift


def window(p, a, d, multiplier, length, repeat=1):
    """Check all requested run words against direct modular squaring."""
    modulus = (1 << p)-1
    width = 1 << (p//3)
    assert width//2 <= a < 3*width//4 and a % 2 and gcd(a, d) == 1
    assert width <= d < 2*width
    size = length*repeat
    extent = size*multiplier
    assert width >= max(4096, 256*extent**2)
    step = 4*d*multiplier
    radius = (4*extent-3)*d
    seen = set()
    all_ones = (1 << size)-1
    for i in range(length):
        for j in range(i, length):
            first = repeat*i
            last = repeat*(j+1)-1
            run = ((1 << (last-first+1))-1) << first
            for outer in (0, 1):
                x = witness(modulus, a, d, step, first, last, outer)
                end = x+(size-1)*step
                assert 0 <= x <= end <= modulus//2
                assert 4*d*(x+radius) >= modulus*a >= 4*d*(end-radius)
                word = sum(bit(x+t*step, modulus) << t for t in range(size))
                assert word == (run ^ (all_ones if outer else 0))
                seen.add(word)
    assert len(seen) == length*(length-1)+2
    return len(seen), size*length*(length+1)


def literal_window():
    """Independently scan all starts in a short window, without the witness formula."""
    p = 37
    modulus = (1 << p)-1
    d = 1 << (p//3)
    a = d//2+1
    center = modulus*a//(4*d)
    step = 4*d
    words = set()
    for x in range(center-9*d+1, center+d+1):
        words.add(tuple(bit(x+t*step, modulus) for t in range(3)))
    assert len(words) == 8
    print("literal scan length, distinct triples", 10*d, len(words))


def affine_checks():
    """Exhaust small circular intervals, phases and step sizes."""
    count = 0
    maximum = 0
    for denominator in range(2, 22):
        for extent in range(1, denominator):
            for step in range(denominator):
                words = {tuple((x+i*step) % denominator < extent for i in range(3))
                         for x in range(denominator)}
                assert len(words) <= 6
                maximum = max(maximum, len(words))
                count += 1
    assert maximum == 6
    print("affine controls, maximum distinct triples", count, maximum)


def limits():
    lower = 4096
    assert 5/72-(9*log(lower)/8+1)/lower > 1/16
    assert 28*27+2 > 2*364 and 6*5+2 > 4*6+2
    assert 54*53+2 > 4*702+2
    for p in (332_192_807, 335_544_235, 500_000_000):
        for extent, pieces in ((3, 1), (2184, 13), (702**7, 1)):
            assert p//3 >= (256*extent**2-1).bit_length()
            exponent = 2*(p//3)-(4096*extent*pieces-1).bit_length()
            print("p bound, extent, pieces, cost exponent", p, extent, pieces, exponent)


def main():
    literal_window()
    affine_checks()
    checked = 0
    for p in (37, 39, 41, 43, 61, 89, 107, 127, 521, 607, 1279):
        width = 1 << (p//3)
        for a, d in ((width//2+1, width), (3*width//4-1, 2*width-1)):
            while gcd(a, d) != 1:
                a -= 2
            _, bits = window(p, a, d, 1, 3)
            checked += bits
    for p, multiplier, length, repeat in (
        (95, 1, 28, 13), (97, 363, 6, 1), (101, 364, 6, 1),
        (431, 1, 54, 13), (433, 702**6, 54, 13),
    ):
        width = 1 << (p//3)
        words, bits = window(p, width//2+1, width, multiplier, length, repeat)
        print("p, multiplier, word length, distinct words", p, multiplier, length*repeat, words)
        checked += bits
    print("individually checked bits", checked)
    limits()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
