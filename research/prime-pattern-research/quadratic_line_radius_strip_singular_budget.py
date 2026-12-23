"""Full singular quadratic rows, finite GRH bounds and balanced decoding."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

from flint import fmpz

from cf_sieve import prime_quotients
from quadratic_line_radius_strip_anchored import marker, symbol
from quadratic_line_radius_strip_cofactor import combine
from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_ternary_line import SQUARE, median
from quadratic_line_radius_strip_third import clear_gap, difference_replay, sum_trace
from structure import primes_through


N = 2**18
Y = 2**19
A = 69_863_447
B_EXPONENT = 104_795_156
LEVEL = 110_343_000
HEIGHT = 220_686_900
RANDOM_BITS = 222_000_128
EPS = F(1, 2**120)
MAX_BITS = 332_192_831
MIN_BITS = 332_192_809
LOG2_LOW, LOG2_HIGH = log_bounds(F(2))
LOG3_LOW, LOG3_HIGH = log_bounds(F(3))


def geometry():
    # Only the ratio B/X is needed here.
    power = 209_590_328
    assert 332_192_810 < power*LOG3_LOW/LOG2_HIGH
    assert power*LOG3_HIGH/LOG2_LOW < 332_192_811
    ratio = 49*F(3)**(2*B_EXPONENT+1-power)
    jump = 8*N*ratio
    top = 1+(2*N-1)**2*ratio
    assert 7 < jump < 8
    assert 938_676 < top < 938_677 < 3**(3*A-power)
    assert 3**(3*A-3-power) < top-1
    assert 110_730_943 < A*LOG3_LOW/LOG2_HIGH
    assert A*LOG3_HIGH/LOG2_LOW < 110_730_944
    assert 3*A*LOG3_HIGH/LOG2_LOW < MAX_BITS
    assert 2*B_EXPONENT+1 > A
    assert 332_192_809*LOG2_LOW > 99_999_999*(3*LOG2_HIGH+log_bounds(F(5, 4))[1])
    assert MAX_BITS*LOG2_HIGH < 100_000_007*(3*LOG2_LOW+log_bounds(F(5, 4))[0])
    print("Jump/X, previous jump/X, upper A/X", float(jump), float(jump/9), float(top))
    counts, _ = prime_quotients(19)
    wheel_bits = sum(k*(counts[2**k]-counts[2**(k-1)]) for k in range(3, 20))
    assert wheel_bits == 774_905 and counts[Y] == 43_390
    # Include an extra factor 43^9 in the screened variant.
    upper_m = 4+110_730_944+wheel_bits+(43**9).bit_length()
    assert 332_192_810-upper_m-2 >= HEIGHT
    assert 332_192_811-110_730_943 <= RANDOM_BITS-128
    assert 63*EPS < F(1, 2**110)
    assert MAX_BITS*LOG2_HIGH < 2**28
    assert (MAX_BITS+1)//2+28+2-HEIGHT < -120-24
    assert 2*LEVEL+4*27+120 < HEIGHT
    assert 1+LEVEL*LOG2_HIGH < 2**27
    print("Wheel primes, wheel bit cap, step bit cap, log count floor",
          counts[Y]-2, wheel_bits, upper_m, HEIGHT)


def rates():
    # Same finite product bound as the square-step budget at the shorter wheel.
    error = 1/(2*(19*LOG2_LOW)**2)
    low = F("1.781")*19*(1-error)/MAX_BITS
    high = F("1.782")*19*(1+error)/MAX_BITS
    assert F("1.782")*19*LOG2_HIGH*(1+error) < 24
    assert low > F(1, 2**24)
    return low, high


def wheel_check():
    scale = 2**80
    lower = upper = scale
    for q in primes_through(Y):
        lower = lower*q//(q-1)
        upper = (upper*q+q-2)//(q-1)
    lo = F(lower, scale)/LOG2_HIGH/MAX_BITS
    hi = F(upper, scale)/LOG2_LOW/MAX_BITS
    g = odd_floor(N, lo, hi)
    assert rates()[0] <= lo < hi <= rates()[1]
    print("Wheel fixed-point bounds, g lower", lower, upper, float(g))
    assert g > F(".01377789167")


def odd_floor(n, mean_rate, joint_rate):
    joint = 2*(joint_rate*MAX_BITS/LEVEL)**2+EPS
    return n*(1-EPS)*mean_rate-n*(n-1)*joint


def floor12(value):
    return f"{int(value*10**12)/10**12:.12f}"


def budgets(n):
    low, high = rates()
    g = min(odd_floor(n, r, r) for r in (low, high))
    assert 0 < g < F(1, 2)
    # Round downward to avoid carrying large rational powers.
    g = F(int(g*10**16), 10**16)
    triple = 6*(high*MAX_BITS/LEVEL)**3+EPS
    bad = n*(n-1)*(n-2)*triple/6
    tail = 48*(F(1, Y**2)+F(1, 210*Y))
    small = 48*(1+EPS)*tail/((HEIGHT-120)*LOG2_LOW)
    assert (MAX_BITS+1)//2+120 < HEIGHT
    false = small+F(1, 2**60)+EPS
    print("n, g, upper triple event, false per row", n, float(g), float(bad), float(n*false))
    planned = 50 if n == N else 51
    for rows in (planned-1, planned):
        bound = 1-(1-g)**rows
        assert 0 < bound < F(3, 4)
        debit = rows*(n*false+F(1, 2**128))
        print("Rows, raw floor, debit, net floor", rows, floor12(bound),
              float(debit), floor12(bound-debit))
        assert (bound-debit > F(1, 2)) == (rows == planned)
    loose = odd_floor(n, low, high)
    assert 1-(1-loose)**50 < F(1, 2)
    best = F(n, 8*(n-1))*F(LEVEL, MAX_BITS)**2
    assert 1-(1-best)**49 < F(1, 2)
    print("Separate endpoints at 50, best 49", floor12(1-(1-loose)**50),
          floor12(1-(1-best)**49))


def pure(sieve):
    b = B_EXPONENT+1
    jump = 8*N*F(3)**(2*b+1-209_590_328)
    assert 1 < jump < 2 and pow(3, 2*b, 7) == 1
    bad = good = 0
    for t in range(1, 2*N, 2):
        if sieve and t % 43 == 0:
            continue
        r = (3-3*t*t) % 7
        if r == 0:
            bad += 1
        else:
            assert r in (3, 4, 5)
            good += 1
    low, high = rates()
    g = min(odd_floor(good, r, r) for r in (low, high))
    g = F(int(g*10**16), 10**16)
    # Small square cofactors through Y must be positive powers of seven.
    upper = high*MAX_BITS/(MIN_BITS-38)
    assert 7**6 < Y < 7**7
    small = bad*(upper/8+6*EPS)
    mid = 288*(1+EPS)/(Y*(HEIGHT-120)*LOG2_LOW)
    big = F(7, 2**60)+EPS
    charge = small+(bad+good)*(mid+big)+F(1, 2**128)
    assert 0 < charge < g
    print("Pure power, screen, usable and seven positions, g, charge",
          b, sieve, good, bad, float(g), float(charge))
    for rows in (62, 63):
        win = (1-charge/g)*(1-(1-g)**rows)
        assert (win > F(1, 2)) == (rows == 63)
        print("Pure rows, floor", rows, floor12(win))


def prices():
    low, high = rates()
    trials = median(high*MAX_BITS/MIN_BITS*(1+EPS)), median(low*(1-EPS))
    b = MAX_BITS-110_730_943-2
    f = MAX_BITS-3
    print("K cap, binary cap, marginal median", b, f, trials)
    for ratio in (1, F(3, 2), 2):
        primary = (2*b+A-1+ratio*(A-1))*SQUARE
        other = min(2*f, b+A+1+ratio*(b+A-2))*SQUARE
        # Charge 18 additional half-row scans during localization.
        free = 290*86400-primary-other-F((50+9)*N, 1000)
        costs = [((primary+F(1, 1000))*count+other+75*86400)/(365*86400)
                 for count in trials]
        pure_free = free-F(13*N, 1000)
        # Bound each scaled lower scan by all the multiples of 43.
        paired_free = pure_free-F(81*((2*N-1+43)//86), 1000)
        print("Ratio, primary and both days, seconds per bit (basic, pure, pair), median years",
              ratio, float(primary/86400), float((primary+other)/86400),
              free//68, pure_free//81, paired_free//162,
              *(round(float(value), 1) for value in costs))
    print("Random bytes, candidate positions", 50*RANDOM_BITS//8, 50*N)


def triangular(i):
    return i*(i+1)//2


def decode(bits):
    n = len(bits)
    assert sum(bits) % 2 and n & (n-1) == 0
    signed = [((2*i+1)*(-1)**i-1)//4 % n for i in range(n)]
    assert sorted(signed) == list(range(n))
    r = 0
    syndrome = 0
    for level in range(n.bit_length()-1):
        modulus = 2**(level+1)
        parity = sum(bit for code, bit in zip(signed, bits) if code % modulus == r) % 2
        if not parity:
            r += modulus//2
        mask = [i for i in range(n) if triangular(i) & (modulus//2)]
        assert len(mask) == n//2
        syndrome += (sum(bits[i] for i in mask) % 2)*(modulus//2)
    winner = signed.index(r)
    assert bits[winner]
    decoded = next(i for i in range(n) if triangular(i) % n == syndrome)
    assert sum(bits) != 1 or decoded == winner
    return bits[decoded]


def decoders():
    stats = Counter()
    for k in range(1, 11):
        n = 2**k
        assert sorted(triangular(i) % n for i in range(n)) == list(range(n))
        assert sorted(((2*i+1)*(-1)**i-1)//4 % n for i in range(n)) == list(range(n))
        if k > 3:
            continue
        for bits in product(range(2), repeat=n):
            s = sum(bits)
            stats["patterns"] += 1
            assert int(s == 1) >= s-s*(s-1)+3*int(s > 1 and s % 2)
            if s % 2:
                stats["odd"] += 1
                stats["balanced miss"] += not decode(bits)
    assert stats["balanced miss"]
    print("Binary checks", dict(stats))


def tiny(height, n, pure_power=False):
    X = 3**(3*height-1)
    B = 3 if pure_power else 3*49
    while 8*n*B < X:
        B *= 9
    left = B*(2*n-1)**2
    D, a = 3, 1
    while D**3 <= left+X:
        D *= 3
        a += 1
    assert B % D == 0
    r, m = combine(8, 16, 1, D), 16*D
    primes = primes_through(2*n)[2:]
    for q in primes:
        if q == 7:
            value = 3 if pure_power else 2
        else:
            value = next(t for t in range(1, q) if symbol(3*t, q) == -1)
        r = combine(r, m, value, q)
        m *= q
    start = left+X//2+1
    centers = range(start+(r-start) % m, left+X, m)
    assert centers
    stats = Counter()
    for center in centers:
        assert center < B*(2*n+1)**2
        bits = []
        count = 0
        for t in range(1, 2*n, 2):
            label = center-B*t*t
            assert X//2 < label < D**3 and label % D == 1
            assert label % 8 == 5
            assert all(label % q for q in primes if q != 7)
            bit = marker(label)
            bits.append(bit)
            stats["labels"] += 1
            if label % 7 == 0:
                assert pure_power and label > 7
                stats["seven marks"] += bit
                stats["extra marks"] += bit
                continue
            assert label % 7 in ((3, 4, 5) if pure_power else (2,))
            K = (label-1)//(4*D)
            c, shifted = divmod(K+D//2, D)
            traced = sum_trace(a, K, label)
            assert difference_replay(label) == traced
            prime = bool(fmpz(label).is_prime())
            assert prime == (traced == label-1 and clear_gap(shifted-D//2, c))
            assert bit >= prime
            count += prime
            stats["extra marks"] += bit-prime
        if sum(bits) % 2:
            stats["odd marks"] += 1
            stats["balanced miss"] += not decode(bits)
        stats["primes"] += count
        stats["pairs"] += count*(count-1)
        stats["triples"] += count*(count-1)*(count-2)
        stats["single prime"] += count == 1
    print("Height, width, pure, centers and totals", height, n, pure_power,
          len(centers), dict(stats))


if __name__ == "__main__":
    geometry()
    wheel_check()
    prices()
    budgets(N)
    budgets(N-(2*N-1+43)//86)
    pure(False)
    pure(True)
    decoders()
    for args in ((6, 4), (7, 4), (8, 8), (9, 8), (15, 16)):
        tiny(*args)
        tiny(*args, pure_power=True)
