"""Common-stride finite probability bounds and disjoint-start controls."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import ceil, prod
from operator import xor

from primitive import divide
from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import half_ladder, trace_ladder
from quadratic_line_radius_strip_singular_one_word import decode
from quadratic_line_radius_strip_singular_riesel_window import gap
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval, pairs, trial
from theta_check import shift_power
from theta_decode import Field


L, U, A = 332_192_807, 332_192_831, 117_510_945
START, STRIDE, Y = 166_098_000, 166_097_000, 2**25
EPS, GRID = F(1, 2**120), 10**24
LOG_LO, LOG_HI = log_interval(3)
# Outward bounds from the independent harmonic sieve in singular_one_word_check.py.
V_LO, V_HI = F(".03240017066179"), F(".03240017180909")
LOW = F(int(GRID/(V_HI*U*LOG_HI)), GRID)-EPS
HIGH = F(ceil(GRID/(V_LO*L*LOG_LO)), GRID)+EPS
TAIL = F(4, 25*Y)+F(1, Y**2-1)
FALSE = F(ceil(GRID*62*TAIL/((START-120)*LOG_LO)), GRID)+F(1, 2**60)+2*EPS


def geometry():
    cap = A+2+48_574_161
    assert cap+START+5+300 < L and cap+23 < L
    assert STRIDE+23+300 < START
    assert (U+1)//2+30+300 < STRIDE and 3*A-2 >= U
    assert U*LOG_HI < 2**28 and 1/V_LO < 31
    assert L*LOG_LO > 99_999_999*(3*LOG_HI+log_interval(9)[1])
    print("Step cap, common sections, two-start bytes, false debit/slot",
          cap, (A-3)//2, (2*START+STRIDE+7)//8, float(FALSE))


def floor(widths, independent=False):
    value = F(0)
    for n in reversed(widths):
        assert 0 < n < 2**23 and n*HIGH < 1
        pairs_cap = F(n*(n-1), 2)*(HIGH**2+EPS)
        good = n*LOW-pairs_cap
        continuation = 1-good-pairs_cap/3 if independent else 1-n*HIGH
        value = good+continuation*value
    return value-sum(widths)*FALSE


def down(value):
    return int(value*10**12)/10**12


def threshold(ratios):
    lo, hi = 0, 6_400_000//sum(ratios)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if floor([r*mid for r in ratios]) > F(1, 2):
            hi = mid
        else:
            lo = mid
    floors = [floor([r*t for r in ratios]) for t in (lo, hi)]
    assert floors[0] < F(1, 2) < floors[1]
    half_degree = max(1, (hi*max(ratios)-1).bit_length())
    half_degree += half_degree % 2
    print("Ratios, unit width, total, packed bits, previous/next",
          ratios, hi, hi*sum(ratios), 2*half_degree*len(ratios), *map(down, floors))


def schedules():
    for widths, target in (((2**21, 2**22), ".53"), ((3_100_000,)*2, ".52"),
                           ((4_973_600,)*2, ".59"), ((1_870_000, 3_740_000), ".50"),
                           ((2**21,)*3, ".53"), ((1_300_000, 1_500_000, 2_750_000), ".50")):
        net = floor(widths)
        print("Widths, common, independent, debit",
              widths, down(net), down(floor(widths, True)), float(sum(widths)*FALSE))
        assert net > F(target)
    for ratios in ((1, 2), (1, 1), (1, 1, 1), (3, 4, 8), (1,)*4, (1,)*8):
        threshold(ratios)
    # All schedules of this lower-bound form need more than log(2)/HIGH visits.
    assert LOW/HIGH > F("0.999999")
    print("Universal total above", int(LOG_LO/HIGH))
    n = 3_100_000
    # Second calculation via s(1+p_empty) and conditional first moments.
    c = n*(n-1)*(HIGH**2+EPS)/2
    assert floor((n, n)) == (2-n*HIGH)*(n*LOW-c)-2*n*FALSE


def pricing():
    prefix, tail = U-A-1, A-2
    squares = 2*prefix+tail
    print("Proof squares per path, linear operations on both", squares, 8*prefix+3*tail)
    for linear in (F(0), F(1, 1000)):
        proof = 2*squares*SQUARE+linear*(8*prefix+3*tail)
        for visits in (2**21+2**22, 6_200_000, 9_947_200, 5_610_000):
            free = 290*86400-proof-F(visits, 1000)
            print("Linear rate, visits, proof days, free seconds, per separate evaluation",
                  float(linear), visits, float(proof/86400), int(free), int(free/2))


class Circle44(Field):
    def __init__(self):
        self.degree = 44
        self.order = (1 << self.degree)-1
        for low in range(3, 1024, 2):
            if shift_power(44, low, 2**44) != 2:
                continue
            self.modulus = (1 << 44)+low
            for d in (4, 22):
                a, b = self.modulus, shift_power(44, low, 2**d) ^ 2
                while b:
                    a, b = b, divide(a, b)[1]
                if a != 1:
                    break
            else:
                return
        raise AssertionError("No field modulus found")


def field_checks():
    field = Circle44()
    order = 2**22+1
    factors = (5, 397, 2113)
    assert order == prod(factors) and all(map(trial, factors))
    alpha = field.generator(order)
    assert field.power(alpha, order) == 1
    assert all(field.power(alpha, order//p) != 1 for p in factors)
    basis = artin_schreier_basis(field)
    addresses = [*range(12), 2**21-1, 2**21, 2**22-2, 2**22-1]
    tags = [field.power(alpha, i) for i in addresses]
    checked = 0
    for k in range(3):
        for values in combinations(tags, k):
            assert decode(field, basis, reduce(xor, values, 0)) == set(values)
            checked += 1
    print("Base modulus, element, checks", hex(field.modulus), hex(alpha), checked)


def packed(series, endpoints, stride, field, alpha):
    """Extract one sparse numerator times a geometric series, in extension coordinates."""
    top = max(endpoints)
    word = 0
    mask = (1 << field.degree)-1
    for index in range(top % stride, top+1, stride):
        new = 0
        for j, position in enumerate(endpoints):
            offset = index-(top-position)
            bit = (series >> offset) & 1 if offset >= 0 else 0
            previous = (word >> (j*field.degree)) & mask
            new |= (field.mul(previous, alpha) ^ bit) << (j*field.degree)
        word = new
    return word


def toy(heights):
    field = Field(8)
    alpha = field.generator(17)
    basis = artin_schreier_basis(field)
    stats = Counter()
    for a in heights:
        D = 2**a
        m = 15*D
        C = 8*m+D*(2*pow(D, -1, 15) % 15)-1
        limit = (C+105*m-7)//24
        euler = euler_product(limit, (1, 2, 4))
        section_step = m//24
        residue = ((C-7)//24) % section_step
        section = sum(((euler >> j) & 1) << k
                      for k, j in enumerate(range(residue, limit+1, section_step)))
        for widths in ((3, 6), (5, 5), (2, 3, 6)):
            draws = list(product(range(2), repeat=len(widths)))
            events = Counter()
            for b in range(4):
                stride = (17+b)*m
                conditional = Counter()
                for starts in draws:
                    endpoints = []
                    expected = 0
                    occupied = []
                    for j, (n, u) in enumerate(zip(widths, starts)):
                        first = C+(2*j+u)*m
                        assert first < stride
                        endpoints.append((first+(n-1)*stride-7)//24)
                        tags = []
                        count = 0
                        for i in range(n):
                            N = first+i*stride
                            assert N < D**3//4 and N % 24 == 7 and N % 5 == 1
                            prime = trial(N)
                            flag = pairs(N) % 2
                            assert not prime or flag
                            count += prime
                            if flag:
                                tags.append(field.power(alpha, n-1-i))
                            k = (N+1)//D
                            assert (not half_ladder(a, k, N) and gap(a, k)) == prime
                            assert (not trace_ladder(a, k, N) and gap(a, k)) == prime
                            stats["labels"] += 1
                            stats["primes"] += prime
                            stats["extras"] += flag and not prime
                        word = reduce(xor, tags, 0)
                        if len(tags) <= 2:
                            assert decode(field, basis, word) == set(tags)
                        occupied.append(count > 0)
                        expected |= word << (j*field.degree)
                    quotients = [address//section_step for address in endpoints]
                    assert all(address % section_step == residue for address in endpoints)
                    assert packed(euler, endpoints, stride//24, field, alpha) == expected
                    assert packed(section, quotients, 17+b, field, alpha) == expected
                    conditional[tuple(occupied)] += 1
                    stats["draws"] += 1
                assert independent(conditional, len(widths))
                events.update(conditional)
                stats["conditional checks"] += 1
            stats["dependent mixtures"] += not independent(events, len(widths))
    print("Heights and census", heights, dict(stats))
    assert stats["dependent mixtures"]


def independent(events, r):
    total = sum(events.values())
    counts = [sum(weight for state, weight in events.items() if state[j]) for j in range(r)]
    return all(events[state]*total**(r-1) == prod(c if bit else total-c
               for c, bit in zip(counts, state)) for state in product((False, True), repeat=r))


if __name__ == "__main__":
    geometry()
    schedules()
    pricing()
    field_checks()
    toy((7, 9))
    toy((11, 13))
