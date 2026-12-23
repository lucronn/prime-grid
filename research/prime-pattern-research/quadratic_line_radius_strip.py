"""A single affine slot progression and a geometric readout in 32 or 64 bits."""

from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, product
from math import comb, gcd, isqrt
from operator import xor
from time import process_time

from flint import arb, ctx

from primitive import divide
from quadratic_line_radius import ALLOWANCE, LOW, W
from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_moments import LEVEL, response_prices
from theta_check import shift_power
from theta_decode import Field


EPS = Q(1, 2**100)
P = LOW*(1-Q(1, 2**27))-EPS
CUT = Q(1, 2**22)
UPPER = Q("8.67e-7")
DEBIT = ALLOWANCE/W+Q(1, 2**45)
CIRCLE = 2**32+1
ORDER_PRIME = 6_700_417
NARROW = 65_536


def check_scale():
    assert 641*ORDER_PRIME == CIRCLE
    for prime in (641, ORDER_PRIME):
        assert all(prime % p for p in range(2, isqrt(prime)+1))
    assert Q(641, 2**64) + Q(641, CIRCLE) < Q(1, 2**22)
    assert 4*Q(1, 2**128)+2*Q(1, 2**132) < EPS
    wheel_bits = 755_450
    minimum_y_bits = 83_048_208-wheel_bits
    assert minimum_y_bits == 82_292_758
    primorial_bits = sum(2**j for j in range(1, 23))+23
    assert minimum_y_bits-primorial_bits > 73_900_000
    assert minimum_y_bits-29-2*LEVEL-50 > 600
    ceiling = arb("7.696031554")/(arb(".31161166")*(LEVEL-20)*arb(2).log())+arb(2)**-600
    assert ceiling < arb("8.67e-7")
    assert (Q(1, 2**27)+EPS)*UPPER < Q(1, 2**47)
    print("Y and enlarged primorial exponents, prime ceiling",
          minimum_y_bits, primorial_bits, ceiling.str(13))


def affine_controls():
    stats = Counter()
    for modulus, count in ((11, 8), (13, 8), (25, 6), (35, 6)):
        ys = [1+2*((j+modulus//2+1) % modulus-modulus//2-1)
              for j in range(modulus)]
        assert sorted(ys) == list(range(-modulus, modulus, 2))
        assert ys[modulus//2] == -modulus
        for i, j in combinations(range(count), 2):
            joint = Counter((ys[(a+i*b) % modulus], ys[(a+j*b) % modulus])
                            for a in range(modulus) for b in range(modulus))
            good = len(joint) == modulus**2
            assert good == (gcd(modulus, j-i) == 1)
            if good:
                assert set(joint.values()) == {1}
                assert sum(v == -w for v, w in joint) == modulus-1
            stats["pair laws"] += 1
            stats["lost independence"] += not good
    print("Signed AP checks", dict(stats))


def totals(width, leaves, x):
    slots = width*leaves
    mean = slots*x
    two = comb(slots, 2)*x**2
    bad = leaves*comb(width, 2)*x**2/3
    return mean, two, bad


def small_success(width, leaves, x, fixed):
    mean, two, _ = totals(width, leaves, x)
    collision = comb(leaves, 2)*(width-1)*x**2 if fixed else 0
    return mean-two-collision


def large_success(width, leaves, x, fixed):
    mean, two, bad = totals(width, leaves, x)
    if fixed:
        repeats = comb(leaves, 2)*(width-1)*x**2
        return (4*mean-2*two)/6-repeats-bad
    miss = Q(width*leaves-1, CIRCLE-641)
    return (1-miss)*(mean/(1+(width*leaves-1)*x)-bad)


def priority(left, right, bad):
    assert 0 <= left <= 1-bad and 0 <= right <= 1
    return left+(1-left-bad)*right


def plan(width, l, r, calls, fixed=False):
    slots = width*(l+r)
    debit = slots*DEBIT+EPS
    h, k = [small_success(width, m, P, fixed) for m in (l, r)]
    bad = totals(width, l, CUT)[2]
    for m in (l, r):
        assert small_success(width, m, CUT, fixed) >= small_success(width, m, P, fixed)
    lo = priority(h, k, bad)-debit
    if fixed:
        # Slide the first array against a fixed second-array fallback.
        assert k < Q(1, 2)

        def slide(x):
            penalty = (k*width*(width-1)+(l-1)*width**2*k**2/3)*x**2/3
            return k+(1-k)*small_success(width, l, x, True)-penalty-debit

        lo = min(slide(P), slide(CUT))
    high = [min(large_success(width, m, x, fixed) for x in (CUT, UPPER))
            for m in (l, r)]
    hi = priority(*high, totals(width, l, UPPER)[2])-debit
    print("Calls, leaves, slots, low/high floors, allowance",
          calls, l, r, slots, float(lo), float(hi), response_prices(slots, calls))
    return min(lo, hi)


def two_calls():
    size = 2**22
    small = small_success(size, 1, P, False)
    assert small_success(size, 1, UPPER, False) < 0
    for cap in (Q("1.05")/W, CUT):
        assert small_success(size, 1, cap, False) >= small
        floor = priority(small, small, totals(size, 1, cap)[2])-2*size*DEBIT-EPS
        assert floor > Q(1, 2)
        print("Two calls, assumed ceiling, floor", float(cap), float(floor))
    print("Two-call allowance", response_prices(2*size, 2))


def schedules():
    assert plan(NARROW, 53, 52, 7, True) > Q(1, 2)
    assert plan(NARROW, 64, 63, 7, True) < Q(1, 2)
    for sizes in ((8, 7), (7, 7)):
        assert plan(2**19, *sizes, 4) > Q(1, 2)
    assert plan(2**19, 7, 6, 4) < Q(1, 2)
    two_calls()


class WideCircle(Field):
    """The existing binary arithmetic with a checked degree-64 modulus."""

    def __init__(self):
        self.degree = 64
        self.modulus = 2**64+0x1B
        self.order = 2**64-1
        half = shift_power(64, 0x1B, 2**32)
        a, b = self.modulus, half ^ 2
        while b:
            a, b = b, divide(a, b)[1]
        assert a == 1 and shift_power(64, 0x1B, 2**64) == 2
        self.basis = artin_schreier_basis(self)

    def norm_one(self, value):
        tag = self.power(value, 2**32-1)
        if not value or self.power(tag, 641) == 1:
            return None
        assert self.power(tag, CIRCLE) == 1
        return tag

    def decode_tags(self, word):
        if not word:
            return set()
        norm = self.mul(word, self.power(word, 2**32))
        if norm == 1:
            return {word}
        rhs = self.inverse(norm)
        root = 0
        while rhs:
            image, lift = self.basis[rhs.bit_length()]
            root ^= lift
            rhs ^= image
        first = self.mul(word, root)
        return {first, first ^ word}


def field_controls():
    clock = process_time()
    field = WideCircle()
    assert field.norm_one(0) is None and field.norm_one(1) is None
    alpha = field.norm_one(2)
    assert alpha is not None and field.power(alpha, ORDER_PRIME) != 1
    assert field.norm_one(field.power(2, ORDER_PRIME)) is None
    assert field.power(alpha, 2**22) != 1
    checks = 0
    for base in (2, 3, 17, field.power(2, 641)):
        tag = field.norm_one(base)
        assert tag is not None
        indices = (0, 1, 2**19-1, 2**19, 2**21, 2**22-2, 2**22-1)
        tags = [field.power(tag, i) for i in indices]
        for count in range(3):
            for chosen in combinations(tags, count):
                word = reduce(xor, chosen, 0)
                assert field.decode_tags(word) == set(chosen)
                checks += 1
    print("64-bit singleton and pair controls, CPU seconds", checks, process_time()-clock)


def four_tags():
    # A norm-one group of order 17 in GF(256), including repeated residues.
    field = Field(8)
    alpha = field.generator(17)
    terms = [field.power(alpha, i) for i in range(23)]
    count = repeated = zero = oversized = 0
    for k in range(1, 6):
        for positions in combinations(range(len(terms)), k):
            word = reduce(xor, (terms[j] for j in positions), 0)
            residues = {j % 17 for j in positions}
            if len(residues) == k and k <= 4:
                assert word
            repeated += len(residues) < k
            zero += not word
            oversized += max(sum(j//5 == v for j in positions) for v in range(5)) >= 3
            assert 6*(bool(word)+(len(residues) < k)) >= k*(5-k)
            count += 1
    assert zero and oversized
    print("Circle masks, repeats, zero, oversize leaves", count, repeated, zero, oversized)


if __name__ == "__main__":
    ctx.prec = 160
    ctx.threads = 1
    check_scale()
    affine_controls()
    schedules()
    field_controls()
    four_tags()
