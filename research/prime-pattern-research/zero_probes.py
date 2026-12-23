"""Short-menu obstruction for the TF25 quadratic product and finite CRT controls."""

from fractions import Fraction as F
from math import factorial, gcd, isqrt, prod

from order import series
from probe import LO
from structure import primes_through
from summatory_price import PRIMORIAL_BITS
from torsion_word import exp_lower
from word_sigma import BLOCK, TAKE
from zero_price import FREE
from zero_quadratics import polynomial, roots


def ceiling(depth, width, threshold):
    bits = FREE-PRIMORIAL_BITS-1
    assert bits > 170_000_000
    # Rosser--Schoenfeld product bounds at the endpoints of the additional sieve.
    density = F(25, width)*(1-1/(2*(25*LO)**2))/(1+1/(2*(width*LO)**2))
    assert density*exp_lower(F(6)) > 1
    assert 1025*(width+4)+1100 < bits
    error = F(96**1024, factorial(1024))+F(1, 2**1100)
    assert (2*TAKE)**16*error < F(1, 2**200)
    mean = TAKE*density
    assert mean > threshold
    # Compare the original variance bound with the transferred sixteenth moment.
    variance = (mean+F(1, 2**200))/(mean-threshold)**2
    mgf = series(8/(1-F(4, 3*isqrt(int(mean)))))
    moment = factorial(16)*mgf/4**16
    short = (moment*mean**8+F(1, 2**200))/(mean-threshold)**16
    print("shortage bounds by variance and moment", float(variance), float(short))
    assert width < bits and depth+38+128+TAKE.bit_length()+1 < width-60
    split = F(1, 2**(width-depth-38-128-TAKE.bit_length()-1))
    rate = 4/(F(62, 1000)*bits*LO)
    success = short+split+5*TAKE*rate/threshold
    print("depth, width, density, mean, threshold, short, per-slot, five chances bound",
          depth, width, float(density), float(mean), threshold, float(short),
          float(rate), float(success))
    assert success < F(1, 1000)


def grid():
    # Each free start sees all residues at 7, 11 and 13. Distinct offsets are < 7.
    interval = 7*11*13
    slope = 8*3*5
    one = prod(1-F(1, p) for p in (7, 11, 13))
    pair = prod(1-F(2, p) for p in (7, 11, 13))
    rows = [{b for b in range(interval) if gcd(7+8*15*(b+i), interval) == 1}
            for i in range(6)]
    for i, row in enumerate(rows):
        assert len(row) == one*interval
        for other in rows[:i]:
            assert len(row & other) == pair*interval
    stats = [0, 0]
    for i in range(6):
        offset = 7+slope*i
        shifts = roots(offset, 2)
        # Clear the specialized denominator of (b^2+c)^2-a at b=-offset/slope.
        for c in range(1, 8):
            numerator = offset**2+c*slope**2
            cleared = prod(numerator**2-a*slope**4 for a in shifts)
            assert cleared != 0
            for b in range(128):
                n = offset+slope*b
                direct = gcd(polynomial(b*b+c, shifts, n), n)
                assert direct == gcd(cleared, n)
                stats[direct > 1] += 1
    print("single and pair counts", len(rows[0]), len(rows[0] & rows[1]),
          "specializations unit and nonunit", stats)


if __name__ == "__main__":
    grid()
    ceiling(512, 1024, 160_000)
    ceiling(8192, 8448, 19_400)
