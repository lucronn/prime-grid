"""Compressed circle words, binary recurrences and one-address detection."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import comb

from primitive import divide
from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_riesel import mark
from quadratic_line_radius_strip_singular_homogeneous_iid import floor, price
from quadratic_line_radius_strip_singular_homogeneous_margin import EPS, FALSE, HIGH, LOW
from quadratic_line_radius_strip_singular_one_word import Circle48, decode
from quadratic_line_radius_strip_ternary_line import pairs, trial
from theta_check import shift_power
from theta_decode import Field, powers


N = 1 << 23
WIDTH = N//2
SPACE = 1 << 48


def weighted(same, across, tangent):
    """One-proof lower bound with separate losses for the two pair types."""
    lo, hi = WIDTH*LOW, WIDTH*HIGH
    cap = comb(WIDTH, 2)*(HIGH**2+EPS)
    a = 2-2*same-4*across
    c = 9-6*same-9*across
    assert a > 0 and a*c >= 4
    # After adding 4(debit-tangent), the linear coefficient in t is nonnegative.
    for x in (lo, hi):
        for debit in (0, x):
            linear = 6*same+(4-6*same-6*across)*x-(10-8*same-12*across)*debit
            assert linear+4*(debit-tangent) >= 0
    assert (1+across)*hi < 1
    slope = -2*(1+same)+(2*same+4*across)*lo+2*a*tangent
    assert slope < 0
    return (2*lo-(1+across)*lo**2+slope*cap-a*tangent**2
            -F(3*N, SPACE-1)-N*FALSE)


def bounds():
    base = floor(2, WIDTH)
    supports = N+comb(N, 2)
    one = (base+N*FALSE)*(1-F(supports-1, 2*(SPACE-1)))-N*FALSE
    same, across = WIDTH*(WIDTH-1), WIDTH**2
    assert F(3*same, 2*(SPACE-1)) < F(3, 32)
    assert F(3*(2*same+across), 2*(SPACE-1)) < F(9, 32)
    assert F(3*(same+across), 2*(SPACE-1)) < F(3, 16)
    cap = comb(WIDTH, 2)*(HIGH**2+EPS)
    uniform = weighted(F(3, 16), F(3, 16), cap)
    two = weighted(F(3, 32), F(9, 32), F(".12"))
    new = base-(N-2)*(HIGH**2+EPS)
    assert uniform < F(1, 2) < min(one, two, new)
    print("48, 47, 46 equal-pair priority, 46 arm-aware, 46 new",
          *(float(v) for v in (base, one, uniform, two, new)))
    print("seconds lower and fused, random bytes", price(2, WIDTH))

    # An admissible count law. Include credit for decoding three and four visits.
    x = WIDTH*LOW
    p2 = comb(WIDTH, 2)*LOW**2
    p1, p0 = x-2*p2, 1-x+p2
    singles = p0*p1/WIDTH
    cross = (p1/WIDTH)**2
    assert p0*LOW**2 >= cross and singles > N*cross
    upper = (2*p0*(p1+p2)+p1**2-(comb(N, 2)-2**44)*cross
             +SPACE*(p1/WIDTH*LOW**2+(WIDTH-1)*LOW**4))
    assert upper < F(1, 2)
    print("44 linear upper", float(upper))
    assert N % 3 == 2 and comb(N, 3) > (2**45-N)*(N//3)


def moment_check():
    checked = 0
    for cuts in combinations_with_replacement(range(13), 5):
        blocks = (0, *cuts, 12)
        freq = [v-u for u, v in zip(blocks, blocks[1:])]
        x = F(sum(i*f for i, f in enumerate(freq)), 12)
        if x > F(".57"):
            continue
        debit = F(freq[2]+sum(i*freq[i] for i in range(3, 6)), 12)
        exact = (2*freq[0]*(freq[1]+F(29, 32)*freq[2])+F(23, 32)*freq[1]**2)/144
        y = F(".12")
        bound = (2*x-F(41, 32)*x*x+(-F(35, 16)+F(21, 16)*x)*debit
                 +F(11, 16)*(2*y*debit-y*y))
        assert exact >= bound
        checked += 1
    print("weighted iid laws", checked)


def kernels(dim):
    if dim == 1:
        for x in range(1, 256):
            yield 0, x
    else:
        for x, y in combinations(range(1, 256), 2):
            if y < x ^ y:
                yield 0, x, y, x ^ y


def test_projection():
    field = Field(8)
    tags = powers(field, field.generator(17), 8)
    category = {v: 0 for v in tags}
    for i, j in combinations(range(8), 2):
        category[tags[i] ^ tags[j]] = 1 if i//4 == j//4 else 2
    assert len(category) == 36
    for dim in (1, 2):
        count = 0
        scores = Counter()
        for kernel in kernels(dim):
            count += 1
            # Every coset is equally likely to deliver any of its top-priority ties.
            groups = {}
            for word, kind in category.items():
                key = min(word ^ k for k in kernel)
                if key not in groups or kind < groups[key][0]:
                    groups[key] = kind, [word]
                elif kind == groups[key][0]:
                    groups[key][1].append(word)
            for _, winners in groups.values():
                for word in winners:
                    scores[word] += 12//len(winners)
        assert count == (255 if dim == 1 else 255*254//6)
        rate = F(2**dim-1, 255)
        minima = []
        for kind in range(3):
            best_bound = 1-rate*(sum(c < kind for c in category.values())
                                 +F(sum(c == kind for c in category.values())-1, 2))
            worst = min(F(scores[w], 12*count) for w in category if category[w] == kind)
            assert worst >= best_bound
            minima.append(float(worst))
        print("kernels, worst singleton, same, cross", count, minima)


class Circle(Field):
    """Choose a sparse reciprocal polynomial with the required generator order."""

    def __init__(self, half):
        self.degree = 2*half
        self.order = (1 << self.degree)-1
        order = 2**half+1
        divisors = {3: (3,), 5: (3, 11), 7: (3, 43), 23: (3, 2_796_203)}[half]
        assert all(trial(p) for p in divisors)
        rest = order
        for p in divisors:
            while rest % p == 0:
                rest //= p
        assert rest == 1
        for count in range(half):
            for exponents in combinations(range(1, half), count):
                low = 1+(1 << half)
                for k in exponents:
                    low += (1 << k)+(1 << (self.degree-k))
                if shift_power(self.degree, low, order) != 1:
                    continue
                if any(shift_power(self.degree, low, order//p) == 1 for p in divisors):
                    continue
                modulus = (1 << self.degree)+low
                if self.irreducible(modulus, low, half):
                    self.modulus = modulus
                    return
        raise AssertionError("missing circle")

    def irreducible(self, modulus, low, half):
        if shift_power(self.degree, low, 1 << self.degree) != 2:
            return False
        for k in (2, half):
            a, b = modulus, shift_power(self.degree, low, 1 << k) ^ 2
            while b:
                a, b = b, divide(a, b)[1]
            if a != 1:
                return False
        return True


def dependence(columns):
    pivots = {}
    for index, col in enumerate(columns):
        word = 1 << index
        while col:
            key = col.bit_length()
            if key not in pivots:
                pivots[key] = col, word
                break
            row, lift = pivots[key]
            col ^= row
            word ^= lift
        if not col:
            return word
    return None


def hankel(field, alpha, translated=False):
    length = field.degree+int(translated)
    values = powers(field, alpha, 2*length)
    bits = sum(((v & 1) ^ translated) << i for i, v in enumerate(values))
    cols = [(bits >> i) % (1 << length) for i in range(length+1)]
    polynomial = dependence(cols)
    assert polynomial.bit_length() == length+1
    if translated:
        assert polynomial == field.modulus ^ (field.modulus << 1)
    else:
        assert polynomial == dependence(values)
    print("scalar rank, polynomial, weight", length, hex(polynomial), polynomial.bit_count())


def sparse(field, half):
    n = 1 << (half-1)
    even, odd = (sum(((field.modulus >> (2*i+j)) & 1) << i
                     for i in range(half+1)) for j in (0, 1))
    assert even and field.mul(even, field.power(2, n)) == odd
    assert even.bit_count()+odd.bit_count() == field.modulus.bit_count()
    # First test arbitrary input bits at the actual recurrence degree.
    state = direct = 0
    for i in range(2*field.degree+1):
        a, b = i % 3 == 1, i % 5 == 0
        state = step(field, state, even*a ^ odd*b)
        direct = field.mul(2, direct) ^ a ^ (field.power(2, n)*b)
        assert state == field.mul(even, direct)
    if half == 23:
        print("input taps", hex(even), hex(odd))
        return
    d = 1 << (half+4)
    m = 15*d
    start = 8*m+d*(2*pow(d, -1, 15) % 15)-1
    checks = 0
    for u, v, stride in ((0, 0, 17), (0, 2, 18), (3, 1, 20)):
        answer = raw = 0
        for i in range(n):
            labels = [start+m*(offset+i*stride) for offset in (u, v)]
            a, b = map(mark, labels)
            answer = step(field, answer, even*a ^ odd*b)
            for j, label in enumerate(labels):
                assert gcd_wheel(label)
                if pairs(label) % 2:
                    raw ^= field.power(2, (j+1)*n-1-i)
                checks += 1
        assert answer == field.mul(even, raw)
    print("height, equal-wheel Euler visits", half+4, checks)


def gcd_wheel(label):
    return label % 24 == 7 and label % 5 == 1


def step(field, state, inject):
    shifted = state << 1
    if shifted >> field.degree:
        shifted ^= field.modulus
    return shifted ^ inject


def circles(half):
    field = Circle(half)
    size = 1 << half
    sparse(field, half)
    if half == 23:
        hankel(field, 2)
        hankel(field, 2, translated=True)
        third = (size+1)//3
        indices = sorted({0, 1, size//2-1, size//2, size-2, size-1,
                          third, 2*third, third-1, 2*third-1})
        tags = [field.power(2, i) for i in indices]
    else:
        tags = powers(field, 2, size)
    basis = artin_schreier_basis(field)
    pair_map = {}
    exceptions = 0
    for a, b in combinations(tags, 2):
        word = a ^ b
        assert word and word not in pair_map
        pair_map[word] = a, b
        if word in tags:
            assert field.power(a, 3) == field.power(b, 3)
            exceptions += 1
        elif half == 23:
            recovered = decode(field, basis, word)
            if len(recovered) == 2:
                assert recovered == {a, b}
            else:
                assert word == field.power(2, size)
    if half < 23:
        assert exceptions == size-2
        for chosen in (*((a,) for a in tags), *combinations(tags, 2)):
            shifted = 0
            for tag in chosen:
                shifted ^= tag ^ 1
            winner = 1 if not shifted else next(v for v in pair_map[shifted] if v != 1)
            assert winner in chosen
    print("half, checked pairs, singleton aliases", half, len(pair_map), exceptions)


if __name__ == "__main__":
    bounds()
    moment_check()
    test_projection()
    old = Circle48()
    hankel(old, old.generator(2**24+1))
    for half in (3, 5, 7, 23):
        circles(half)
