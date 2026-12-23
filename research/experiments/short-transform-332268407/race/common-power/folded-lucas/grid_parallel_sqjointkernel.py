"""Compress the two-adic angular sum into an optimal separated theta kernel."""
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_parallel_sqjointaux import predicted
from grid_parallel_sqjointmoment import decode, slope, accumulate, walk


def cost(j):
    return 10*j-2*j.bit_count()


def rank(bits):
    low, high = 0, bits
    while low < high:
        middle = (low+high)//2
        if cost(middle) < bits:
            low = middle+1
        else:
            high = middle
    return low


def coefficients(bits):
    modulus = 1 << bits
    return [pow(-4, j, modulus)*pow(2*j+1, -1, modulus) % modulus
            for j in range((bits+1)//2)]


def evaluate(coefs, z, modulus):
    value = 0
    for a in reversed(coefs):
        value = (value*z+a) % modulus
    return value


def separate(bits, left, right):
    """Pivot on 1+8j. The first variable absorbs the even part of each pivot."""
    modulus = 1 << bits
    nodes = [1+8*j for j in range(rank(bits))]
    rows = list(left)+nodes
    cols = list(right)+nodes
    coefs = coefficients(bits)
    factors = []
    for j, node in enumerate(nodes):
        i_row = len(left)+j
        i_col = len(right)+j
        u = [evaluate(coefs, x*node, modulus) for x in rows]
        v = [evaluate(coefs, node*y, modulus) for y in cols]
        for a, b in factors:
            u = [(x-z*b[i_col]) % modulus for x, z in zip(u, a)]
            v = [(y-z*a[i_row]) % modulus for y, z in zip(v, b)]
        pivot = u[i_row]
        scale = 1 << cost(j)
        assert pivot == v[i_col] and pivot & -pivot == scale
        assert all(x % scale == 0 for x in u+v)
        reduced = modulus//scale
        reciprocal = pow(pivot//scale, -1, reduced)
        factors.append((u, [(y//scale*reciprocal) % reduced for y in v]))
    return [(a[:len(left)], b[:len(right)]) for a, b in factors]


def check_all_pairs():
    values = [1+8*j for j in range(45)]
    for bits in (2, 8, 9, 18, 19, 26, 27, 39, 63, 107, 177):
        modulus = 1 << bits
        coefs = coefficients(bits)
        factors = separate(bits, values, values)
        for i, x in enumerate(values):
            for j, y in enumerate(values):
                actual = sum(a[i]*b[j] for a, b in factors) % modulus
                assert actual == evaluate(coefs, x*y, modulus)


def theta(bits, bound, compressed):
    """Return angle coefficients at all n=24j+5 through bound."""
    modulus = 1 << bits
    xs = [x for x in range(1, isqrt(bound-4)+1, 2) if x % 3]
    vs = [v for v in range(1, isqrt((bound-1)//4)+1, 2) if v % 3]
    a = [pow(x, -2, modulus) for x in xs]
    b = [v*v % modulus for v in vs]
    if compressed:
        factors = separate(bits, a, b)
    else:
        factors = [([c*pow(x, j, modulus) % modulus for x in a],
                    [pow(y, j, modulus) for y in b])
                   for j, c in enumerate(coefficients(bits))]
    left = [pow(x, -1, modulus)*(1 if x % 8 in (1, 3) else -1) for x in xs]
    right = [v*(1 if v % 4 == 1 else -1) for v in vs]
    answer = nmod_poly([], modulus)
    for u, v in factors:
        first = nmod_poly([], modulus)
        second = nmod_poly([], modulus)
        for x, weight, factor in zip(xs, left, u):
            first[(x*x-1)//24] = weight*factor % modulus
        for y, weight, factor in zip(vs, right, v):
            second[(y*y-1)//6] = weight*factor % modulus
        answer += first*second
    return answer


def counts(bound):
    first = nmod_poly([], 1 << 30)
    second = nmod_poly([], 1 << 30)
    for x in range(1, isqrt(bound-4)+1, 2):
        if x % 3:
            first[(x*x-1)//24] = 1
    for v in range(1, isqrt((bound-1)//4)+1, 2):
        if v % 3:
            second[(v*v-1)//6] = 1
    assert isqrt(bound) < 1 << 30
    return first*second


def prime_positions(bound):
    """Prime-only control. A single weighted product encodes singleton x."""
    height = isqrt(bound)+1
    modulus = 2*height*height
    first = nmod_poly([], modulus)
    second = nmod_poly([], modulus)
    for x in range(1, height, 2):
        if x % 3:
            first[(x*x-1)//24] = height+x
    for v in range(1, isqrt((bound-1)//4)+1, 2):
        if v % 3:
            second[(v*v-1)//6] = 1
    scores = first*second
    primes = []
    for n in range(5, bound+1, 24):
        score = int(scores[(n-5)//24])
        if height < score < 2*height and gcd(n, score-height) == 1:
            primes.append(n)
    return primes


def inverse_map(bits):
    """Invert t -> arctan(2t)/2 by lifting one binary digit at a time."""
    modulus = 1 << bits
    coefs = coefficients(bits)

    def recover(value):
        t = value % 2
        for k in range(1, bits):
            difference = value-t*evaluate(coefs, t*t, modulus)
            t += difference & (1 << k)
        assert t*evaluate(coefs, t*t, modulus) % modulus == value
        return 2*t

    return recover


def compare(e):
    total = 2*3**e
    bits = total.bit_length()-1
    start = process_time()
    compressed = theta(bits, total, True)
    mid = process_time()
    direct = theta(bits, total, False)
    finish = process_time()
    assert compressed == direct
    print("Exponent, bits, convolutions, ms compressed, ms original",
          e, bits, rank(bits), len(coefficients(bits)),
          round((mid-start)*1000, 3), round((finish-mid)*1000, 3))
    start = process_time()
    found = prime_positions(total)
    mid = process_time()
    primes = [n for n in range(5, total+1, 24) if fmpz(n).is_prime()]
    finish = process_time()
    assert found == primes
    print("Labels, primes, ms single score, ms FLINT", len(range(5, total+1, 24)),
          len(found), round(1000*(mid-start), 3), round(1000*(finish-mid), 3))
    if e != 11:
        return
    modulus = 1 << (bits+1)
    recover = inverse_map(bits)
    all_counts = counts(total)
    start = process_time()
    decoded = {}
    for n in range(5, total+1, 24):
        i = (n-5)//24
        count = int(all_counts[i])
        if count % 2:
            angle = recover(int(compressed[i]))
            decoded[n] = decode(n, (1, angle), count, modulus)
    finish = process_time()
    assert primes == [n for n, p in decoded.items() if n == p]
    for n in range(5, total+1, 24):
        _, mark = predicted(n)
        assert decoded.get(n) == (mark[0] if mark else None)
    table = accumulate(walk(e//2), modulus)
    for t, (count, value) in table.items():
        i = (total-t*t-5)//24
        assert all_counts[i] == count
        assert recover(int(compressed[i])) == slope(value, modulus)
    print("Labels, marked, primes, sphere comparisons, ms decode",
          len(range(5, total+1, 24)), len(decoded), len(primes), len(table),
          round(1000*(finish-start), 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    check_all_pairs()
    for e in (11, 13):
        compare(e)
    for bits in (332_192_809, 332_196_493):
        width = rank(bits)
        assert cost(width-1) < bits <= cost(width)
        print("Requested bits, exact universal rank", bits, width)
