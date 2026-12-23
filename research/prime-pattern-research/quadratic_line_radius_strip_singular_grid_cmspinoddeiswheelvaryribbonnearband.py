"""The common wheel section, one dense intercept, and two translated arm controls."""

from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import ceil, comb, isqrt, prod
from operator import xor

from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import half_ladder, mark, trace_ladder
from quadratic_line_radius_strip_singular_one_word import Circle48, decode
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval, pairs, trial
from structure import primes_through
from theta_decode import Field


K = 166_096_404
H = 2*K
D_BITS = K-2047
WIDTH = 1 << 23


def wheel_and_cuts():
    primes = primes_through(4096)
    for cap in (97, 257, 521, 1024, 1100, 1129, 1200):
        factors = [p for p in primes if p <= cap]
        wheel = prod(factors)
        ratio = F(wheel, prod(p-1 for p in factors))
        print("wheel", cap, len(factors), wheel.bit_length(), float(ratio))
    wheel = prod(primes[:189])
    assert primes[188:190] == [1129, 1151]
    assert wheel.bit_length() == 1591 and (wheel*1151).bit_length() >= 1600
    ratio = F(wheel, prod(p-1 for p in primes[:189]))
    assert 12 < ratio < F("12.7")
    assert primes[231] == 1459 and prod(primes[2:232]).bit_length() == 2034
    assert prod(primes[2:208]).bit_length() < 1819
    active = [p for p in primes if p % 8 in (1, 7)]
    assert len(active) == 274 and active[201] == 2857
    scale = 8192
    logs = [(p**scale).bit_length() for p in active[:202]]
    squared = sum(max(abs(v-10*scale), abs(v-1-10*scale))**2 for v in logs)
    assert sum(logs) < 1992*scale and squared < 506*scale**2
    assert F(68, 100)*comb(202, 101)*F(16, 17)**2 > 2**197
    assert comb(168, 42) > 2**128
    assert F(3, 2)**230 > 2**134*F(33, 32)
    print("active logs upper, squares upper", sum(logs)/scale, squared/scale**2)
    return ratio


def price(ratio):
    ln_lo, ln_hi = log_interval(3)
    assert D_BITS % 2 and D_BITS+1591 == K-456
    assert D_BITS*3 > H+2 and (H-1)*ln_lo > 99999999*(3*ln_hi+log_interval(9)[1])
    assert H*ln_hi < 100000000*(3*ln_lo+log_interval(9)[0])
    assert H*ln_hi < 2**28
    assert 23+180+97 == 300 and 23+429+4 == 456
    low = ratio/(H*ln_hi)-F(1, 2**200)
    high = ratio/((H-1)*ln_lo)+F(1, 2**200)
    assert F(1, 2**90) < high/F(2**62)
    gap_tail = 2*(F(1, 1132**2)+F(1, 6*1132))
    square_tail = 2*(F(1, 1133**2)+F(1, 6*1133))
    pair_ratio = (1+F(1, 2**96))*(1+F(1, 2**61))/(1-gap_tail)+F(1, 2**38)*(1+F(1, 2**96))/high
    assert pair_ratio < F("1.00038")
    false = ratio/((H-258)*ln_lo)*square_tail+F(1, 2**127)
    assert 2*WIDTH*false < F(".00028")
    print("density", float(low), float(high), "pair cap", float(pair_ratio),
          "false debit", float(2*WIDTH*false))

    def net(n):
        mean = n*low
        cap = comb(n, 2)*high**2*F("1.00038")
        assert n*high < 1 and cap < F(".29289")*mean
        return 2*mean-mean**2-2*cap+2*cap**2-2*n*false-F(".002002")-F(1, 2**60)

    assert net(WIDTH) > F(".5")
    print("mean, full net", float(WIDTH*low), float(net(WIDTH)))
    left, right = WIDTH//2, WIDTH
    while right-left > 1:
        mid = (left+right)//2
        if net(mid) > F(".5"):
            right = mid
        else:
            left = mid
    assert net(left) <= F(".5") < net(right)
    print("bracket per arm", right, float(net(left)), float(net(right)))
    prefix, tail = H-D_BITS-1, D_BITS-2
    squares, linear = 2*prefix+tail, 4*prefix+tail+2
    print("proof counts", squares, linear, "accepted random bits", K+300+2*445)
    getcontext().prec = 50
    def trials(p):
        prob = Decimal(p.numerator)/p.denominator
        return ceil(-Decimal(2).ln()/(1-prob).ln())

    for op, count in ((F(0), trials(high)), (F(".001"), trials(low))):
        time = squares*SQUARE+linear*op
        budget = 290*86400-7200-2*time
        direct = ((count+1)*time+75*86400+F(count, 1000))/(36525*864)
        print("proof incl replay days, reader s, per slot, direct trials and years",
              float(2*time/86400), int(budget), float(budget/(2*WIDTH)), count, float(direct))


def translated_control(counts, info):
    # Delta takes each of 0,1,3,4 once. Its largest squared nontrivial
    # Fourier coefficient on Z/8 is 1/4. Use an exact bound for each rectangle.
    size = len(counts)
    assert size == 8
    groups = [{i for i, c in enumerate(counts) if c == j} for j in range(3)]
    bias = 0
    for left, right in ((0, 1), (1, 0), (0, 2), (2, 0), (1, 1)):
        a, b = groups[left], groups[right]
        joint = F(sum((i+s) % size in b for i in a for s in (0, 1, 3, 4)), 4*size)
        iid = F(len(a)*len(b), size*size)
        assert (joint-iid)**2 <= iid/4
        bias += joint-iid
        info["rectangles"] += 1
    info["changed translations"] += bool(bias)
    iid_good = sum(1 <= i+j <= 2 for i in counts for j in counts)
    shared_good = sum(i == 1 for i in counts)*size
    info["shared errors"] += iid_good != shared_good


def divisor_bit(n):
    # Independently count prime exponents without expanding the scaled theta series.
    total = 1
    for p in (5, 11):
        power = 0
        while n % p == 0:
            power += 1
            n //= p
        total *= power+1
    count = 2*pairs(n)-int(isqrt(n)**2 == n)
    return (total*count//2) % 2


def panels(heights):
    f = Field(8)
    alpha = f.generator(17)
    basis = artin_schreier_basis(f)
    tags = [f.power(alpha, i) for i in range(8)]
    info = Counter()
    for d in heights:
        modulus, wheel = 1 << d, 15
        step = 2*modulus*wheel
        c0 = 2*pow(modulus, -1, wheel) % wheel
        c0 += wheel if c0 % 2 == 0 else 0
        base = 12*step+modulus*c0-1
        top = (base+40*step-7)//24
        theta = euler_product(top, (1, 2, 4))
        flags, primes = {}, {}
        for t in range(41):
            n = base+step*t
            assert n % 24 == 7 and n % wheel == 1
            k = (n+1)//modulus
            prime = trial(n)
            bit = pairs(n) % 2
            assert bit == mark(n) == (theta >> ((n-7)//24)) & 1
            for scale in (25, 121, 3025):
                assert divisor_bit(scale*n) == bit
            if min(k % modulus, -k % modulus) >= (k-1)//(modulus-1):
                first = half_ladder(d, k, n)
                replay = trace_ladder(d, k, n)
                assert 2*first % n == replay and (first == 0) == prime
                info["proved cases"] += 1
            info["distinct"] += 1
            info["prime"] += prime
            info["extra"] += bit and not prime
            flags[t], primes[t] = bit, prime

        for stride in range(5, 9):
            translated_control([sum(primes[a+i*stride] for i in range(4))
                                for a in range(8)], info)
            for first in range(8):
                for delta in range(8):
                    second = (first+delta) % 8
                    ends = [a+3*stride for a in (first, second)]
                    direct = [tags[4*j+3-i] for j, a in enumerate((first, second))
                              for i in range(4) if flags[a+i*stride]]
                    word = reduce(xor, direct, 0)
                    # Evaluate the finite mask on a literal packed E^7 tape.
                    support = {}
                    for j, end in enumerate(ends):
                        for i in range(4):
                            address = max(ends)-end+i*stride
                            support[address] = support.get(address, 0) ^ tags[4*j+i]
                    target = (base+max(ends)*step-7)//24
                    actual = reduce(xor, (tag for address, tag in support.items()
                                          if (theta >> (target-address*(step//24))) & 1), 0)
                    assert word == actual
                    if len(direct) <= 2:
                        assert decode(f, basis, actual) == set(direct)
                        info["decoded"] += 1
                    ghost = 0
                    for j, end in enumerate(ends):
                        for i in range(4, target//(stride*(step//24))+1):
                            index = (base+(end-i*stride)*step-7)//24
                            if index >= 0 and (theta >> index) & 1:
                                ghost ^= f.power(alpha, 4*j+i)
                    info["infinite errors"] += bool(ghost)
                    if first+delta >= 8:
                        info["wrap errors"] += any(flags[second+i*stride] !=
                                                   flags[first+delta+i*stride] for i in range(4))
                    info["false effects"] += any(flags[a+i*stride] != primes[a+i*stride]
                                                 for a in (first, second) for i in range(4))
                    info["draws"] += 1
    print("heights", heights, dict(info))
    assert info["wrap errors"] and info["infinite errors"] and info["shared errors"]


def grid_arithmetic():
    checks = Counter()
    for y in (1 << 13, 1 << 16):
        k = 8*y
        q, r = 25, 121
        for j in range(q):
            t = j*y//q+3
            for b in (0, 1, r//2, r-1):
                delta = b*k//r+5
                for a in (0, k//2, k-1):
                    wrap = (a+delta)//k
                    diff = (a+delta) % k-a
                    slope = r*((32*q+j)*y+3*q-(j*y % q))
                    offset = q*((b-wrap*r)*k+5*r-(b*k % r))
                    assert 0 <= t < y and 0 <= delta < k
                    assert slope == (32*y+t)*q*r and offset == diff*q*r
                    checks["tests"] += 1
                    checks["wraps"] += wrap
                    checks["negative"] += offset < 0
    print("scaled grid", dict(checks))


def physical_tags():
    field = Circle48()
    alpha = field.generator((1 << 24)+1)
    basis = artin_schreier_basis(field)
    tags = [field.power(alpha, i) for i in (0, 1, WIDTH-1, WIDTH, 2*WIDTH-2, 2*WIDTH-1)]
    for size in range(3):
        for subset in combinations(tags, size):
            assert decode(field, basis, reduce(xor, subset, 0)) == set(subset)
    print("degree 48", hex(field.modulus), hex(alpha), "supports", 1+6+15)


if __name__ == "__main__":
    price(wheel_and_cuts())
    grid_arithmetic()
    panels((5, 7))
    panels((9, 11))
    physical_tags()
