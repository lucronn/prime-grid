"""A single rational Euler coefficient with a finite two-mark floor."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import ceil, factorial, isqrt
from operator import xor

from cf_sieve import prime_quotients
from primitive import divide
from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import half_ladder, mark, trace_ladder
from quadratic_line_radius_strip_singular_riesel_window import gap
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval, median, pairs, trial
from theta_check import shift_power
from theta_decode import Field

L, U, A = 332_192_807, 332_192_831, 110_730_945
START_BITS, STRIDE_BITS = 171_000_000, 166_097_000
Y = 1 << 25
EPS = F(1, 2**120)
LOG_LO, LOG_HI = log_interval(3)


def wheel():
    """Bound V via exact small factors and bin bounds on the negative log."""
    bits = 29
    ceiling = 1 << bits
    counts, sums = prime_quotients(bits)
    assert counts[Y] == 2_063_689
    small = isqrt(ceiling)
    last = ceiling//(small+1)
    scale = 10**18
    lower = upper = scale
    for p in range(2, last+1):
        if counts[p] > counts[p-1]:
            lower = lower*(p-1)//p
            upper = (upper*(p-1)+p-1)//p
    log_lo = log_hi = 0
    for j in range(ceiling//Y, small+1):
        a, b = ceiling//(j+1), ceiling//j
        c, total = counts[b]-counts[a], sums[b]-sums[a]
        if c:
            # 1/p <= log(p/(p-1)) <= 1/(p-1).
            log_lo += c*c*scale//total
            log_hi += ceil(F(scale*((a+b-1)*c-total), (a-1)*(b-1)))
    assert 0 < log_lo < log_hi < scale
    vmin = F(lower, scale)*sum(F(-log_hi, scale)**i/factorial(i) for i in range(20))
    vmax = F(upper, scale)*sum(F(-log_lo, scale)**i/factorial(i) for i in range(19))
    print("Small endpoint, scaled log bounds, V", last, log_lo, log_hi, float(vmin), float(vmax))
    return 1/(vmax*U*LOG_HI), 1/(vmin*L*LOG_LO)


def geometry(n):
    modulus_cap = A+2+48_574_161
    assert 2**22 < n < 2**23 < Y and U == L+24
    assert 3*A-2 >= U and modulus_cap+23 < L
    assert L*LOG_LO > 99_999_999*(3*LOG_HI+log_interval(9)[1])
    assert U*LOG_HI < 2**28
    assert modulus_cap+START_BITS+3+300 < L
    assert STRIDE_BITS+23+300 < START_BITS
    assert (U+1)//2+30+300 < STRIDE_BITS
    assert (U+1)//2+30+60+300 < START_BITS
    print("Step modulus cap, sampling bytes", modulus_cap, (START_BITS+STRIDE_BITS+7)//8)


def floors(n, low, high):
    tail = F(4, 25*Y)+F(1, Y*Y-1)
    false = high*L/(L-120)*tail+F(1, 2**60)+2*EPS
    error = max(abs(1-n*low), abs(1-n*high))
    gain = n*low**2/2
    debit = n*false+n*n*EPS
    net = F(1, 2)+gain-error**2/2-debit
    split = n*low-F(n*(n-1), 2)*high**2-debit
    twice_error = error+n*(high-low)/2
    print("n, mean enclosure, diagonal, mean loss, debit", n, float(n*low), float(n*high),
          float(gain), float(error**2/2), float(debit))
    print("Rounded down, doubled width, no diagonal, split",
          *(int(x*10**15)/10**15 for x in (
              net, net-(twice_error**2-error**2)/2, net-gain, split)))
    return net


def price(n, low, high):
    prefix, tail = U-A-1, A-2
    squares = 2*prefix+tail
    print("Squares each, direct median interval", squares, median(high+EPS), median(low-EPS))
    for linear in (F(0), F(1, 1000)):
        first = SQUARE*squares+linear*(4*prefix+2*tail)
        second = SQUARE*squares+linear*(4*prefix+tail)
        remaining = 290*86400-first-second-F(n, 1000)
        years = [(count*(first+F(1, 1000))+second+75*86400)/(365*86400)
                 for count in (median(high+EPS), median(low-EPS))]
        print("Linear, proof+replay days, evaluator seconds, seconds/slot, direct years",
              float(linear), float((first+second)/86400), int(remaining), float(remaining/n),
              *(float(value) for value in years))


class Circle48(Field):
    """First monic degree-48 binary modulus passing the irreducibility test."""

    def __init__(self):
        self.degree = 48
        self.order = 2**48-1
        for low in range(3, 1024, 2):
            if shift_power(48, low, 2**48) != 2:
                continue
            self.modulus = 2**48+low
            for d in (16, 24):
                a, b = self.modulus, shift_power(48, low, 2**d) ^ 2
                while b:
                    a, b = b, divide(a, b)[1]
                if a != 1:
                    break
            else:
                return
        raise AssertionError("no irreducible modulus")


def decode(field, basis, word):
    if not word:
        return set()
    norm = field.mul(word, field.power(word, 2**(field.degree//2)))
    if norm == 1:
        return {word}
    rhs, root = field.inverse(norm), 0
    while rhs:
        image, lift = basis[rhs.bit_length()]
        rhs ^= image
        root ^= lift
    first = field.mul(word, root)
    return {first, first ^ word}


def field_checks(n):
    field = Circle48()
    order = 2**24+1
    alpha = field.generator(order)
    assert order == 97*257*673 and all(trial(p) for p in (97, 257, 673))
    assert field.power(alpha, order) == 1
    assert all(field.power(alpha, order//p) != 1 for p in (97, 257, 673))
    print("Modulus, alpha, order", hex(field.modulus), hex(alpha), order)
    for f, base, indices in ((field, alpha, [*range(16), n//2, n-2, n-1]),
                            (Field(8), Field(8).generator(17), range(17))):
        basis = artin_schreier_basis(f)
        tags = [f.power(base, i) for i in indices]
        seen = {}
        for k in range(3):
            for selected in combinations(tags, k):
                word = reduce(xor, selected, 0)
                assert decode(f, basis, word) == set(selected)
                assert word not in seen
                seen[word] = selected
        print("Field degree, decodes", f.degree, len(seen))
        if f.degree == 8:
            collision = next((vals, seen[reduce(xor, vals)]) for vals in combinations(tags, 3)
                             if reduce(xor, vals) in seen)
            print("Three-mark ambiguity", collision)
    return field, alpha


def toy(heights, field, alpha):
    stats = Counter()
    basis = artin_schreier_basis(field)
    tags = [field.power(alpha, 4-i) for i in range(5)]
    for a in heights:
        D = 1 << a
        m = 15*D
        X = 8*m
        start = X+D*(2*pow(D, -1, 15) % 15)-1
        upper = start+7*m+4*20*m
        assert upper < D**3//4
        product = euler_product(upper//24, (1, 2, 4))
        primes = {}
        for u in range(8):
            for b in range(4):
                initial, step = start+m*u, (17+b)*m
                assert initial < step
                labels = [initial+i*step for i in range(5)]
                marks = []
                for i, label in enumerate(labels):
                    assert label % 24 == 7 and label % 5 == 1
                    flag = mark(label)
                    assert flag == pairs(label) % 2 == (product >> ((label-7)//24)) & 1
                    marks.append(flag)
                    prime = trial(label)
                    assert not prime or flag
                    k = (label+1)//D
                    assert (not half_ladder(a, k, label) and gap(a, k)) == prime
                    assert (not trace_ladder(a, k, label) and gap(a, k)) == prime
                    primes[u, b, i] = prime
                    stats["labels"] += 1
                    stats["primes"] += prime
                    stats["composite marks"] += flag and not prime
                selected = {tag for flag, tag in zip(marks, tags) if flag}
                word = reduce(xor, selected, 0)
                actual = rational(product, labels[-1], step, field, alpha)
                assert word == actual
                if len(selected) <= 2:
                    assert decode(field, basis, word) == selected
                    stats["decoded"] += 1
                stats["rows"] += 1
                short = (5+b)*m
                mistaken = rational(product, initial+4*short, short, field, alpha)
                truncated = reduce(xor, (tags[i] for i in range(5) if mark(initial+i*short)), 0)
                stats["short stride errors"] += mistaken != truncated
        for i, j in combinations(range(5), 2):
            inside = {(u+i*b, b) for u in range(8) for b in range(4)}
            outer = {(h, b) for h in range(8+4*i) for b in range(4)}
            assert len(inside) == 32 and inside <= outer

            def both(h, b):
                first = start+m*(17*i+h)
                return trial(first) and trial(first+(j-i)*(17+b)*m)

            total = sum(primes[u, b, i] and primes[u, b, j] for u in range(8) for b in range(4))
            assert total == sum(both(h, b) for h, b in inside)
            assert total <= sum(both(h, b) for h, b in outer)
            stats["pair domains"] += 1
    assert stats["short stride errors"] > 0
    print("Heights", heights, dict(stats))


def rational(product, top, step, field, alpha):
    degree, stride = (top-7)//24, step//24
    word = 0
    for j in range(degree % stride, degree+1, stride):
        word = field.mul(alpha, word) ^ ((product >> j) & 1)
    return word


if __name__ == "__main__":
    low, high = wheel()
    width = round(2/(low+high))
    geometry(width)
    for offset in (0, -4096, 4096):
        assert (floors(width+offset, low, high) > F(1, 2)) == (offset == 0)
    price(width, low, high)
    field, element = field_checks(width)
    toy((7, 8), field, element)
    toy((9, 10), field, element)
