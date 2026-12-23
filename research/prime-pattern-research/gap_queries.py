"""Adaptive linear measurements, truncated products and exact sparse index extraction."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod

from binomial_bounds import RATE, UPPER
from conic_divisor import ceiling_ratio, valuation
from dyadic_mass import CAPACITY, GROUP, PRECISION
from eta import BOUND
from inert_cube import POPULATION
from ordinary_screen import ATTEMPTS, BAND, LENGTH
from probe import HI


def transcript(row, mode, q):
    a, b, c, d = row
    if mode == "individual":
        return a, b
    if mode == "adaptive":
        return a, (b+c if a == 1 else b) % q
    return (a+b+c+d) % q, (a+b*((a+b+c+d) % q)+c*2+d*3) % q


def linear():
    size, q = 4, 17
    bound = Fraction(3, size)*Fraction(q, q-1)**(size-1)
    for mode in ("individual", "adaptive", "dense"):
        counts = defaultdict(Counter)
        for j in range(size):
            for tail in product(range(1, q), repeat=size-1):
                row = tail[:j]+(0,)+tail[j:]
                counts[transcript(row, mode, q)][j] += 1
        total = size*(q-1)**(size-1)
        best = sum(max(c.values()) for c in counts.values())
        assert Fraction(best, total) <= bound
        print(mode, "best decoded, total, bound", best, total, float(bound))


def leading_product(xs, q):
    """Coefficients of ∏(x_i + U − i V) through total degree three."""
    terms = {(0, 0): 1}
    for i, x in enumerate(xs):
        new = Counter()
        for (a, b), coefficient in terms.items():
            new[a, b] += coefficient*x
            if a+b < 3:
                new[a+1, b] += coefficient
                new[a, b+1] -= coefficient*i
        terms = {key: value % q for key, value in new.items() if value % q}
    if not terms:
        return None
    low = min(a+b for a, b in terms)
    leading = [terms.get((j, low-j), 0) for j in range(low+1)]
    assert leading[-1] == prod(x for x in xs if x) % q
    return [i for i in range(len(xs)) if sum(c*i**j for j, c in enumerate(leading)) % q == 0]


def products():
    counts = Counter()
    for xs in product(range(5), repeat=5):
        hits = [j for j, x in enumerate(xs) if x == 0]
        assert leading_product(xs, 5) == (hits if len(hits) <= 3 else None)
        counts[len(hits)] += 1
    print("degree-three product by support", dict(counts))
    # Bonferroni lower bound for each exact count, with the TF28 correction.
    size = POPULATION
    band_min = Fraction(2**BAND, 1)/HI*(Fraction(2, BAND+1)-Fraction(125506, 100000*BAND))
    risk = size*((LENGTH-5)//BAND)/band_min+Fraction(1, 2**128)+Fraction(ATTEMPTS, 4**64)
    probability = 0
    for m in range(1, 5):
        for r in range(m, 21 if m % 2 else 20):
            count = comb(r, m)*comb(size, r)
            if (r-m) % 2:
                probability -= count*UPPER**r
            else:
                loss = Fraction(r*r, 2*(BOUND-r)) if r > 1 else 0
                probability += count*RATE**r*(1-loss)
        print("capacity, lower after risk", m, float(probability-risk))


def moment_word(indices, width, capacity):
    """Sum index powers in disjoint lanes. Indices start at one."""
    answer = 0
    offset = 0
    for degree in range(capacity+1):
        moment = sum(i**degree for i in indices)
        answer += moment << offset
        offset += (degree+1)*width
    return answer


def polynomial(word, width, capacity):
    size = word % (1 << width)
    if size > capacity:
        return None
    powers = []
    for j in range(size+1):
        lane = (j+1)*width
        powers.append(word % (1 << lane))
        word >>= lane
    coefficients = [1]
    for m in range(1, size+1):
        numerator = -sum(coefficients[m-j]*powers[j] for j in range(1, m+1))
        value, remainder = divmod(numerator, m)
        assert not remainder
        coefficients.append(value)
    return coefficients


def roots(coefficients, positions):
    result = []
    for i in positions:
        value = 0
        for a in coefficients:
            value = value*i+a
        if value == 0:
            result.append(i)
    return result


def packed():
    checks = 0
    small_size = 12
    for size in range(13):
        for support in combinations(range(1, 13), size):
            width = small_size.bit_length()
            direct = sum(moment_word([i], width, 5) for i in support)
            assert direct == moment_word(support, width, 5)
            coeffs = polynomial(direct, width, 5)
            if size <= 5:
                assert roots(coeffs, range(1, 13)) == list(support)
            else:
                assert coeffs is None
            checks += 1
    print("short packed supports", checks)
    h = POPULATION
    count = ceiling_ratio(h, GROUP)
    bits = GROUP.bit_length()
    group_bits = count*bits
    width = h.bit_length()
    moment_bits = width*sum(range(1, CAPACITY+2))
    assert moment_bits+group_bits <= PRECISION
    for size in range(CAPACITY+2):
        support = [h-i*(GROUP+1) for i in range(size)]
        coeffs = polynomial(moment_word(support, width, CAPACITY), width, CAPACITY)
        if size <= CAPACITY:
            assert roots(coeffs, [1, GROUP, h-1]+support) == support
        else:
            assert coeffs is None
    cases = [(), (1,), (GROUP,), (GROUP+1,), (h,), (1, GROUP, h), (GROUP, GROUP+1)]
    for support in cases:
        word = sum(1 << (bits*((i-1)//GROUP)) for i in support)
        if word:
            group = valuation(word)//bits
            support_word = sum(1 << ((i-1) % GROUP) for i in support if (i-1)//GROUP == group)
            assert 1+group*GROUP+valuation(support_word) == min(support)
        else:
            assert not support
    full = sum(min(h-j*GROUP, GROUP) << (j*bits) for j in range(count))
    assert full < 1 << group_bits
    assert all((full >> (j*bits)) % (1 << bits) == min(h-j*GROUP, GROUP) for j in range(count))
    print("large supports, dense lanes, combined output bits", CAPACITY+2+len(cases), count,
          group_bits+moment_bits)


if __name__ == "__main__":
    linear()
    products()
    packed()

