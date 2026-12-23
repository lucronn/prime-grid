"""Start-width tradeoffs for isolating the remaining giant square-prime cases."""
from fractions import Fraction as F
from math import isqrt, log, pi, prod

from quadratic_line_radius_strip_singular_grid_cmcapacity import ACTIVE, H, K
from quadratic_line_radius_strip_singular_grid_cmdebris import COUNTS, REFERENCE, floor, max_parameter

CUTS = (127, 1023, 8191, 262144)
WIDTHS = (1_500_000, 7 << 20, 4*((K-7)//12))
MOMENTS = (0., .021218, 211.663900, 105.831909, 52.915887, 52.915887)
RATIO = F(6999124405, 10**11)


def prefix_bounds():
    # Enumerate products of active prime powers only. Round each weight down.
    bound = 8191
    buckets = [0]*(bound+1)
    grid = 1 << 55

    def visit(start, current, weight):
        for i in range(start, len(ACTIVE)):
            p = ACTIVE[i]
            value = current*p
            if value > bound:
                break
            factor = weight*F(2*(p-1), p-2)
            while value <= bound:
                assert buckets[value] == 0
                buckets[value] = int(factor*grid/(value*value))
                visit(i+1, value, factor)
                value *= p
    visit(0, 1, F(1))
    data = {}
    for cutoff in CUTS[:3]:
        total = sum(buckets[:cutoff+1])
        lower, upper = F(total, grid), F(total+cutoff, grid)
        data[cutoff] = upper, F(1274, 1000)*(RATIO-lower)
        print("Cutoff, short upper, weighted tail", cutoff, float(upper), float(data[cutoff][1]))
    assert prod(ACTIVE[:10]) > 1 << 46
    assert prod(p/(p-1) for p in ACTIVE[:9])*4/pi < 1.861
    t = CUTS[-1]
    data[t] = RATIO, F(1861, 1000)*(F(1, t)+F(1, 2*t*t))
    return data


def prices(width):
    chunks = (width+6999999)//7000000
    micros = 2*chunks+2+int(chunks > 1)
    sieve = (1.85e9*micros*1e-6+10e-9*2**35+50e-9*(2*1.85e9+182*2.77)+1)/86400
    proofs = [2*((H+7*width+13)*.0066899224+(H+19*width+38)*c)/86400
              for c in (0., .001)]
    print("Chunks, sieve, proofs, 26/25 answers", chunks, sieve, proofs,
          [[(290-sieve-proof)/n for proof in proofs] for n in (26, 25)])


def check(width, prefixes):
    d = K-width
    m = width-75
    assert width % 4 == 0 and d >= 2*width+7 and (H-m+64) % 2 == 0
    assert (1+27*pow(2, d-1, 5)) % 5 == 0
    for lag in (20, 21, 22):
        j = isqrt(32 << (2*lag))
        assert 1-(F(j, 2**(lag+1))+F(1, 2**60))**2/8 > F(1, 2**25)
        assert (F(j+1, 2**(lag+1))-F(1, 2**60))**2 > 8
    low, high = m-128, (H-m+64)//2
    assert low > 92 and H < 5*d
    print("W, d, M, giant exponents, span, max multiplicity",
          width, d, m, low, high, high-low, high//low)
    level = width//2-512
    eta_factor = 15.32/(.6232*.6931*(level-32768-20)/2*(1-462/32768))
    assert 2*level-m+(2*2.77*14+2*log(1+level*log(2)))/log(2) < -740
    omissions = [x*eta_factor+2.**-640 for x in MOMENTS]
    print("Transfer, 26 fixed and scaled", eta_factor,
          floor(.05, [.04]*6, omissions=omissions),
          floor(.05, [.04*n/REFERENCE for n in COUNTS], omissions=omissions))
    middle_level = m//2-512
    assert 2*middle_level-m+2*log(1+middle_level*log(2), 2)+46 < -920
    harmonic = .6232*.6931*(middle_level-20)/2
    for cutoff, (prefix, tail) in prefixes.items():
        short = 1.05*3.7003*float(prefix)/((H-25-2*cutoff.bit_length())*log(2))
        medium = float(tail)/harmonic+2.**-46+2.**-93+2.**-128+2.**-920
        charges = [(short+medium)*n+2.**-64+2.**-100 for n in COUNTS]
        results = []
        for first in (0, 1):
            def score(extra):
                return floor(.05, [x+extra for x in charges[first:]],
                             counts=COUNTS[first:], omissions=omissions[first:])
            results.append((score(0.), max_parameter(score, .25) if score(0.) >= .5 else None))
        print("Cut, largest short and medium, 26/25 floors and additional caps",
              cutoff, short*COUNTS[0], medium*COUNTS[0], results)
    prices(width)


if __name__ == "__main__":
    prefixes = prefix_bounds()
    for width in WIDTHS:
        check(width, prefixes)
