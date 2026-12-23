"""Finite checks for the prime-power support and theta contact obstructions over F2."""

from itertools import combinations, permutations, product
from math import gcd, isqrt
from random import Random


def primitive(limit):
    odd = set()
    for x in range(1, isqrt(limit)+1, 2):
        for y in range(4, isqrt(limit-x*x)+1, 4):
            if gcd(x, y) == 1:
                n = x*x+y*y
                odd.symmetric_difference_update((n,))
    return odd


def split_powers(limit):
    sieve = bytearray([1])*(limit+1)
    result = set()
    for p in range(2, limit+1):
        if not sieve[p]:
            continue
        if p*p <= limit:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
        if p % 4 == 1:
            n = p
            while n <= limit:
                result.add(n)
                n *= p
    return result


def columns(limit):
    powers = split_powers(limit)
    marks = {n for n in powers if n % 8 == 1}
    assert primitive(limit) == marks
    assert not any(n % 3 == 0 for n in marks)
    fifth = {n for n in marks if n % 5 == 0}
    assert fifth ^ {25*n for n in fifth if 25*n <= limit} == {25}
    assert not any(n % 5 == 0 for n in marks-fifth)
    even = {1 << i for i in range(limit.bit_length())}
    assert even ^ {2*n for n in even if 2*n <= limit} == {1}

    shifted = {n+8 for n in powers if n % 24 == 17 and n+8 <= limit}
    mask = shifted ^ {n for n in powers if n % 24 == 1}
    projected = {n for n in mask if n % 41 == 8}
    hits = sorted(n for n in projected if n % 7 == 0)
    wrong = sum(n % 7 == 1 for n in projected)
    assert hits == [8+41**j for j in range(1, limit.bit_length(), 2) if 8+41**j <= limit]
    assert hits == [49, 68929]
    if limit == 131072:
        assert (len(marks), len(projected), wrong) == (3067, 41, 6)
    print("Limit, marks, fifth, mask, first projection, joint hits, wrong phase",
          limit, len(marks), sorted(fifth), len(mask), len(projected), hits, wrong)


def square_series(scale, limit):
    return {scale*m*m for m in range(1, isqrt(limit//scale)+1, 2)}


def dilate(series, stride, limit):
    return {stride*i for i in series if stride*i <= limit}


def convolution(left, right, limit):
    result = set()
    for x in left:
        for y in right:
            if x+y <= limit:
                result.symmetric_difference_update((x+y,))
    return result


def adjacent(limit):
    for m in (1, 5, 25, 125):
        x, y = square_series(m, limit), square_series(5*m, limit)
        rhs = convolution(dilate(x ^ y, 2, limit), dilate(x ^ y, 4, limit), limit)
        assert convolution(x, y, limit) == rhs

    def difference(f):
        projected = {n for n in f if n % 5 == 0}
        return projected ^ dilate(projected, 25, limit) ^ {25}

    x = square_series(1, limit)
    z = set()
    for k in range(limit.bit_length()):
        z ^= dilate(x, 1 << k, limit)
    assert z ^ dilate(z, 2, limit) == x
    c = square_series(25, limit) ^ square_series(625, limit)
    dx, dz = difference(x), difference(z)
    assert dx ^ {25} == c
    assert dz ^ dilate(dz, 2, limit) ^ {25, 50} == c
    assert (min(dx), min(dz)) == (225, 50)
    wrong = {n for n in x if n % 5 == 0} ^ dilate(x, 25, limit) ^ {25}
    assert min(wrong ^ dx) == 25
    print("Adjacencies, limit, repeated and separable orders, wrong substitution", 4, limit,
          min(dx), min(dz), min(wrong))


def actions():
    # Fixing three first lines forces a scalar mod 5. Only its lifts are needed.
    counts = [0, 0, 0]
    for scalar in (1, -1):
        for a, b, c, d in product(range(5), repeat=4):
            x, y, z, w = scalar+5*a, 5*b, 5*c, scalar+5*d
            if (x*w-y*z) % 25 != 1:
                continue
            counts[0] += 1
            first = all(((z+w*j)-(x+y*j)*j) % 25 == 0 for j in range(0, 25, 5))
            second = all(((x*j+y)-(z*j+w)*j) % 25 == 0 for j in range(0, 25, 5))
            counts[1] += first
            counts[2] += first and second
    order = 5*(5**2-1)*5**3
    indices = [order//stabilizer for stabilizer in counts]
    assert indices == [60, 300, 1500]
    print("Stabilizers, orbit bounds", counts, indices)


def terms(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits ^= low


def mul(a, b):
    if a.bit_count() > b.bit_count():
        a, b = b, a
    result = 0
    for i in terms(a):
        result ^= b << i
    return result


def det(matrix):
    answer = 0
    for order in permutations(range(len(matrix))):
        term = 1
        for j, i in enumerate(order):
            term = mul(term, matrix[i][j])
        answer ^= term
    return answer


def linearize(poly):
    # Each column is the remainder of (a T)^(2^i) modulo the primitive polynomial.
    s = len(poly)-1
    a = poly[-1]
    rem = [1]+[0]*(s-1)
    vectors = []
    for n in range(1, 2**s+1):
        shifted = [0]+[mul(a, x) for x in rem[:-1]]
        rem = [x ^ mul(rem[-1], c) for x, c in zip(shifted, poly)]
        if n.bit_count() == 1:
            vectors.append(rem)
    for size in range(1, s+2):
        for chosen in combinations(range(s+1), size):
            for rows in combinations(range(s), size-1):
                weights = [det([[vectors[i][j] for i in chosen if i != skip] for j in rows])
                           for skip in chosen]
                if not any(weights):
                    continue
                residual = [0]*s
                coeff = {}
                for i, weight in zip(chosen, weights):
                    for j, val in enumerate(vectors[i]):
                        residual[j] ^= mul(val, weight)
                    power = sum(1 << (k << i) for k in terms(a))
                    if weight:
                        coeff[1 << i] = mul(weight, power)
                if not any(residual):
                    return coeff
    raise AssertionError("missing dependence")


def evaluate(coeff, t, cap):
    answer = 0
    for degree in range(max(coeff), -1, -1):
        answer = (mul(answer, t) ^ coeff.get(degree, 0)) & cap
    assert answer
    return next(terms(answer))


def contact():
    rng = Random(415)
    t = sum(1 << i for i in square_series(25, 4096))
    cap = (1 << 4097)-1
    count = reductions = strict = 0
    for s in range(1, 6):
        tests = [[0]*s+[1], [1]+[0]*(s-1)+[2], [1 << (25*s)]+[0]*(s-1)+[1]]
        tests.extend([rng.randrange(8) for _ in range(s)]+[1] for _ in range(5))
        for poly in tests:
            coeff = linearize(poly)
            # Plant an overlarge least index in the monomial case.
            if poly == tests[0]:
                coeff = {2*i: mul(c, c) for i, c in coeff.items()}
            while min(coeff) >= 2*s:
                parity = next(terms(coeff[min(coeff)])) % 2
                coeff = {i//2: sum(1 << (k//2) for k in terms(c) if k % 2 == parity)
                         for i, c in coeff.items()}
                coeff = {i: c for i, c in coeff.items() if c}
                reductions += 1
            for content in (1, 10):
                base = {i: mul(c, content) for i, c in enumerate(poly)}
                result = {i: mul(c, content) for i, c in coeff.items()}
                r = max(c.bit_length()-1 for c in base.values())
                assert max(c.bit_length()-1 for c in result.values()) <= r*2**(s+1)
                first = evaluate(base, t, cap)
                second = evaluate(result, t, cap)
                assert first <= second
                strict += first < second
                count += 1
    print("Contact polynomials, minimum-index reductions, strict inequalities", count, reductions, strict)


def heights():
    assert 32**16 < 2*31**16
    assert 10**1000 > 2**3321
    assert 99_999_999//1000*3321 > 332_000_000
    for e, theta in ((1, 10300), (2, 20)):
        r_multiplier = 1500*e**9*(130+25*e)
        r_bits = 1000000+r_multiplier.bit_length()
        s = 15000*theta*e**9
        assert s <= 154500000 and r_bits <= 1000028
        b_bits = r_bits+s+1
        k_bits = b_bits+(s+1).bit_length()
        collision = 16*(k_bits+29+327680)+b_bits
        assert collision < 16*165546518
        assert 9*100*s < 2**40
        print("Equation, theta, s, r bits, B bits, K bits, collision log upper",
              e, theta, s, r_bits, b_bits, k_bits, collision/16)


if __name__ == "__main__":
    columns(131072)
    columns(262144)
    adjacent(16384)
    actions()
    contact()
    heights()
