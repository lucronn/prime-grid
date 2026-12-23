"""Exact checks of the first two trace reductions, including adaptive observation costs."""

from fractions import Fraction as F
from math import lcm, prod

from probe import HI, LO
from structure import primes_through


HEIGHT = 332_192_808
ANCHOR_BITS = 166_096_853
DEPTH = 166_094_357
WHEEL = prod(primes_through(1129)[1:])


def raw_traces(stop):
    """Check the Chebyshev recurrence by direct multiplication in Z[sqrt(3)]."""
    x, y = 1, 0
    previous, current = 2, 1
    for _ in range(stop):
        assert x == current and x*x-3*y*y == 1
        yield current
        x, y = 2*x+3*y, x+2*y
        previous, current = current, 4*current-previous


def words():
    count = ties = wrong = 0
    traces = list(raw_traces(36))
    for depth in range(3, 9):
        for odd in range(3, 18, 2):
            modulus = (odd << depth)-1
            for trace in traces:
                for value in (trace, -trace):
                    quotient, remainder = divmod(value, modulus)
                    for r in range(depth+1):
                        scale = 1 << r
                        for bits in range(1, max(1, r)+1):
                            width = 1 << bits
                            numerator = value*width
                            denominator = modulus*scale
                            answer = numerator//denominator % width
                            ties += numerator % denominator == 0
                            if r == 0:
                                assert answer == remainder*width//modulus
                            else:
                                shift = modulus*value*width
                                shifted = (numerator+shift)//denominator % width
                                assert answer == (quotient % scale)*width//scale
                                assert shifted == (remainder % scale)*width//scale
                                wrong += (numerator-shift)//denominator % width != shifted
                            count += 1
    assert ties and wrong
    # The three permitted frequencies would cancel if adjacent indices and
    # their common predecessor could be used at the same depth on one label.
    assert traces[34]-4*traces[33]+traces[32] == 0
    # An actual unspaced pair at one index also cancels, even at different depths.
    assert F(traces[34], 8) == 2*F(traces[34], 16)
    print("signed words, exact endpoints, incorrect opposite shifts", count, ties, wrong)


def adaptive():
    # Each first bit selects a modulus. The answer controls the depth of the
    # next word and the next modulus, which need not be coprime to the first.
    mass = F(0)
    paths = 0
    universe = lcm(6, 10, 9, 15)
    for bit, q in enumerate((6, 10)):
        for residue in range(q):
            length = 1+residue % 3
            for word in range(1 << length):
                modulus = (9, 15)[word % 2]
                counts = [0]*modulus
                for a in range(residue, universe, q):
                    counts[a % modulus] += 1
                for count in counts:
                    if count:
                        assert count*lcm(q, modulus) == universe
                        paths += 1
                        mass += F(1, (2 << length)*lcm(q, modulus))
    assert mass == 1
    print("consistent paths, reference mass", paths, mass)


def first_pair():
    k = HEIGHT//2
    assert ANCHOR_BITS == k+449 and DEPTH == k-2047
    assert WHEEL.bit_length()+DEPTH+1 == k-456
    inverse = prod(F(p, p-1) for p in primes_through(1129))
    assert inverse < F("12.59690")
    # The trace of alpha^r is 2U_r. For an integer y>1, y+1/y is increasing.
    traces = list(raw_traces(11))
    assert 2*traces[8] > 2**15+1 and 2*traces[10] < 2**19
    assert (7*2**24+1)*F(19, 10) < 223_136_975
    assert 3*2**26*F(7, 4)-1 >= 352_321_535
    upper = 7*2**25+1
    assert 4*(upper+2)**2 < 2**58
    assert 1+upper*F(19, 10)-(HEIGHT-1) <= F("114081141.5")
    assert 114_081_142+1 < DEPTH
    assert 114_081_143+1+58+24 == 114_081_226
    assert ANCHOR_BITS-114_081_227-1002 == 52_014_624
    for h, r, limit in [(0, 0, ".0000042"), (24_000_000, 0, ".0000078"),
                        (24_000_000, 24_000_000, ".000147")]:
        cost = 34 if r else F("12.59690")
        assert 30/(1-F(r, 24*2**24)) < 34
        ceiling = 12*cost/((52_014_624-h-r)*LO)
        assert ceiling < F(limit)
        print("first pair: leading, residue bits, upper", h, r, float(ceiling))


def fourth_derivative():
    low, high = 3*2**27, 7*2**26+1
    minimum = low*F(15, 8)
    maximum = high*F(19, 10)
    assert minimum-HEIGHT-33 > 422_781_870
    assert maximum-HEIGHT+31 < 560_355_120
    # For the neighboring pair take up to 2,048 terms and include 24*(4/3)^5.
    assert 24*F(4, 3)**5 < 2**7
    assert 560_355_120+11+7-4*(ANCHOR_BITS+7) < -100_000_000
    assert 4*(ANCHOR_BITS+8)-300_000_000 == 364_387_444
    assert 422_781_870-364_387_444 > 58_394_000
    # Spaced words: the leading term dominates, even for a single unit harmonic.
    tail = 2*F(7, 6)**5*2**76/(2**80-1)
    assert tail < F(".271")
    ratio = (1+tail)/(1-tail)*(1+F(1, 96))**5
    assert ratio < F("1.834")
    lower = minimum-1-32_000_000-HEIGHT-4*(ANCHOR_BITS+8)
    higher = maximum+76-HEIGHT-4*(ANCHOR_BITS+7)+8
    assert lower > -300_000_000 and higher+1 < -100_000_000
    assert 1+80*399_999 <= 32_000_000 and 43*F(15, 8) >= 80
    # After two differences the normalized second derivative error is at
    # most 100*(2^-30000000 + 2^(150000000-n)).
    assert min(30_000_000, ANCHOR_BITS-150_000_000)-8 >= 16_090_000
    exponent = 16_090_000
    for _ in range(2):
        exponent = (min(20_000_000, exponent)-3)//2
    assert exponent > 4_000_000
    print("spaced derivative exponents, tail and ratio", float(lower), float(higher),
          float(tail), float(ratio))


def adjacent():
    rows = [(2048, 1, 4, 25_950, 2_000, ".079"),
            (1024, 8, 5, 54_500, 13_000, ".0121"),
            (512, 32, 5, 111_600, 35_000, ".0045"),
            (256, 256, 8, 226_400, 44_000, ".00356"),
            (32, 8192, 12, 1_880_000, 650_000, ".000241"),
            (1, 1_000_000, 19, 3_999_900, 950_000, ".000165")]
    assert F("12.59690")/(1-F(102, 1129)) < 14
    assert F(2**15+1, 2**15-1)**4096 < F("1.29")
    for slots, bits, cost, saving, z, limit in rows:
        if slots > 1:
            assert saving <= (58_394_000-2*bits-2500*slots)//(slots-1)-50
        assert saving <= 3_999_900
        norm = (1+F(2, 1)/F("3.14")*(1+(bits+30)*HI))/(1-F(1, 2**15))
        assert norm < 2**cost
        loss = 1078+2*slots*(bits+cost)+2*z-saving
        assert loss < -300 and 1024+2*z+saving < ANCHOR_BITS
        ceiling = 6*(F("1.29")*14/(z*LO)+F(1, 2**300))
        assert ceiling < F(limit)
        print("adjacent: slots, bits, error exponent, upper", slots, bits, loss, float(ceiling))


def spaced():
    inflation = (1+F(1, 2**29))/(1-F(1, 2**31))
    assert inflation < 1+F(1, 2**28)
    assert 1/(1-F(400_000, 2**28)) < F("1.002")
    assert (1+F(2, 3)*(1+76*HI))/(1-F(1, 2**31)) < 64
    z, budget = 500_000, 100_000
    assert 30/(1-F(budget, 24*2**24)) < 31
    assert 54+budget+2_800_000+2*z-4_000_000 < -99_900
    assert budget+2*z+4_000_000 < ANCHOR_BITS
    ceiling = 6*(F("1.002")*31/(z*LO)+F(1, 2**300))
    assert ceiling < F(".000538")
    print("spaced: six-choice upper", float(ceiling))
    for updates in (27, 28):
        base = updates*2*F(".0066899224")
        total = base+updates*4*F(".001")
        print("updates, full-width seconds", updates, float(base), float(total))
    for slots, bits in ((400_000, 1), (180_000, 8), (120_000, 16)):
        assert slots*(6+bits) <= 2_800_000
        print("slots, bits, nominal full-width T4 seconds",
              slots, bits, float(slots*base), float(slots*total))


if __name__ == "__main__":
    words()
    adaptive()
    first_pair()
    fourth_derivative()
    adjacent()
    spaced()
