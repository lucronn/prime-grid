"""Exact finite bounds and signed geometric theta weights."""

from array import array
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from time import perf_counter

from cf_sieve import prime_quotients
from primitive import multiply
from quadratic_line_radius_strip_singular_section import normalized_phi, polar, unit_power
from quadratic_line_radius_strip_singular_witness import EXPONENT, prime, jacobi
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval


Y, N = 2**20, 510_000
LEVEL, HEIGHT = 109_900_000, 219_801_000
L, U, EPS = 332_192_809, 332_192_831, F(1, 2**120)
M = 2**19-1
L2 = log_interval(3)[0]


def geometry():
    counts, _ = prime_quotients(20)
    bits = sum(i*(counts[2**i]-counts[2**(i-1)]) for i in range(3, 21))
    step = 48+110_730_944+bits
    print("Wheel primes, bit cap, modulus bits, center count exponent",
          counts[Y]-2, bits, step, L-step-1)
    assert L-step-1 >= HEIGHT
    assert HEIGHT > 2*LEVEL+2*27+120
    assert HEIGHT > (U+1)//2+120+29+25
    assert 1+LEVEL < 2**27
    for n in (N, 382_500, 2**18):
        top = F((2*n-1)**2, 3**13)+1
        J = n*(n-1)//2+3**13//8
        print("Width, maximum A/X, J, dense 19-bit bytes, 19-plane summed product bits",
              n, float(top), J, (19*(J+1)+7)//8, (19*(J+1)*(2+J.bit_length())+1)//2)
        assert 8*n > 3**13 and 2*n < Y
        assert top < 3**13 and J < 2**37
    table = bytearray(M)
    for t in range(1, M+1, 2):
        pos = t*t % M
        assert table[pos] == 0
        table[pos] = 1
    assert sum(table) == 2**18
    timing(50, 2**18, 1)


def cover():
    remaining = range(1, 2*N, 2)
    fixed = {7: 1, 19: 5, 37: 8, 61: 35, 127: 11, 271: 28, 331: 268, 397: 15}
    for b in range(3, 80, 2):
        q = (1+3*b*b)//4
        if not prime(q):
            continue
        B = pow(3, EXPONENT, q)
        cubes = {i**3 % q for i in range(q)}
        if q in fixed:
            a = fixed[q]
        else:
            admissible = [i for i in range(q) if pow(3*i, (q-1)//2, q) == q-1]
            a = min(admissible, key=lambda u: sum((u-B*t*t) % q in cubes for t in remaining))
            jacobi(b, q)
        assert pow(3*a, (q-1)//2, q) == q-1
        bad = [(a-B*t*t) % q in cubes for t in range(q)]
        assert all(bad[t] == (pow((a-B*t*t) % q, (q-1)//3, q) == 1) for t in range(q))
        remaining = [t for t in remaining if bad[t % q]]
        print("Witness, residue, remaining", q, a, len(remaining))
        if not remaining:
            return
    raise AssertionError("incomplete cover")


def timing(rows, n, extra):
    visits = (rows+extra)*n
    for ratio in (1, F(3, 2), 2):
        ticks = 512_787_218+ratio*69_863_446
        ticks += min(664_385_656, 291_325_334+ratio*291_325_331)
        free = 290*86400-SQUARE*ticks-F(visits, 1000)
        print("Product rate, seconds for all, each, visits",
              float(ratio), int(free), int(free/(rows+extra)), visits)


def probability():
    error = 1/(2*(20*L2)**2)
    low = F("1.781")*20*(1-error)/U
    high = F("1.782")*20*(1+error)/U
    assert low > F(1, 2**24) and high*U*log_interval(3)[1] < 25
    tail = 48*(F(1, Y**2)+F(1, 210*Y))
    false = 50*(1+EPS)*tail/((HEIGHT-120)*L2)+F(1, 2**60)+EPS
    for n, rows, extra in ((N, 25, 2), (382_500, 34, 3)):
        pairs = n*(n-1)//2
        if n != N:
            pairs += 3*(n//3)*(n//3-1)//2
        g = min(n*(1-EPS)*x-pairs*(2*(x*U/LEVEL)**2+EPS) for x in (low, high))
        g = F(int(g*10**15), 10**15)
        debit = n*false+F(1, 2**128)
        print("n, pair penalty, g, debit", n, pairs, float(g), float(debit))
        for r in (rows-1, rows):
            floor = 1-(1-g)**r-r*debit
            print("Rows, net floor", r, int(floor*10**12)/10**12)
            assert (floor > F(1, 2)) == (r == rows)
        timing(rows, n, extra)


def field():
    start = perf_counter()
    powers = array("I", [0])*M
    logs = array("I", [M])*(M+1)
    a = 1
    for i in range(M):
        assert logs[a] == M and a
        powers[i] = a
        logs[a] = i
        a <<= 1
        if a > M:
            a ^= 0x80027
    assert a == 1 and prime(M)
    print("Field order, bytes, setup seconds", M, (2*M+1)*powers.itemsize, perf_counter()-start)
    return powers, logs


def signed(t):
    return t if t % 4 == 1 else -t


def recovery(powers, logs):
    def mul(a, b):
        return powers[(logs[a]+logs[b]) % M] if a and b else 0

    def moments(values):
        result = []
        for exponent in (1, 3, 5):
            acc = 0
            for a in values:
                acc ^= powers[exponent*logs[a] % M]
            result.append(acc)
        return tuple(result)

    def decode(word, domain):
        a, b, c = word
        a2 = mul(a, a)
        delta = b ^ mul(a2, a)
        if not delta:
            return [a] if a else []
        e2 = mul(c ^ mul(a2, b), powers[-logs[delta] % M])
        e3 = delta ^ mul(a, e2)
        return [t for t in domain if mul(t, mul(t, t ^ a) ^ e2) == e3]

    small = [powers[(signed(t)-1)//4] for t in range(1, 48, 2)]
    count = 0
    for k in (1, 2, 3):
        for items in combinations(small, k):
            assert tuple(decode(moments(items), small)) == items
            count += 1
    offset = 0
    while True:
        collision = [mul(i, powers[offset]) for i in range(1, 8)]
        if all((logs[v]+N//2) % M < N for v in collision):
            break
        offset += 1
        assert offset < M
    left, right = collision[:4], collision[4:]
    assert moments(left) == moments(right)
    # Put a nonzero word on both sides of the collision.
    if not moments(left)[0]:
        left[-1], right[-1] = right[-1], left[-1]
    assert moments(left)[0] and moments(left) == moments(right)
    start = perf_counter()
    domain = [powers[i] for i in range(-N//2, N//2)]
    sample = (domain[0], domain[N//2], domain[-1])
    assert decode(moments(sample), domain) == list(sample)
    assert set(decode(moments(left), domain)) == set(right)
    print("Small decodes, collision scale, tags, two scans seconds", count,
          offset, left, right, perf_counter()-start)


def planes(words, bits, degree):
    """Solve w(F(x)) H(x) = G(x) coefficient by coefficient."""
    H = sum(1 << j for j, _ in words)
    arg = unit_power(H, 8, degree) << 1
    work = [sum(((a >> bit) & 1) << j for j, a in words) for bit in range(bits)]
    inverse = unit_power(H, -1, degree)
    odd = unit_power(H, -4, degree)
    trial = [convert(multiply(w, inverse), odd, degree+1) for w in work]
    weights = [0]*bits
    col = H
    for j in range(degree+1):
        for i in range(bits):
            if (work[i] >> j) & 1:
                weights[i] |= 1 << j
                work[i] ^= col
        col = multiply(col, arg) & ((1 << (degree+1))-1)
    assert not any(work) and weights == trial
    return weights


def convert(poly, odd, size):
    if size == 1:
        return poly & 1
    low = sum(((poly >> i) & 1) << (i//2) for i in range(0, size, 2))
    high = sum(((poly >> i) & 1) << (i//2) for i in range(1, size, 2))
    left = convert(low, odd, (size+1)//2)
    right = convert(multiply(high, odd & ((1 << (size//2))-1)), odd, size//2)
    return sum((((left, right)[i % 2] >> (i//2)) & 1) << i for i in range(size))


def series(powers):
    degree = 255
    terms = [((t*t-1)//8, signed(t)) for t in range(1, isqrt(8*degree+1)+1, 2)]
    addresses = [([(j, powers[(u*((t-1)//4)) % M]) for j, t in terms], 19)
                 for u in (1, 3, 5)]
    addresses.append(([(j, (1, 2, 3)[t % 3]) for j, t in terms], 2))
    addresses.append(([(j, powers[t*t % M]) for j, t in terms], 19))
    masks = [planes(words, size, degree) for words, size in addresses]
    mask = (1 << (degree+1))-1
    S = 1 ^ ((normalized_phi(2, degree) << 1) & mask)
    T = (unit_power(normalized_phi(1, degree), 3, degree) << 1) & mask
    part = 0
    while T:
        part ^= T
        T = multiply(T, T) & mask
    assert masks[3] == [multiply(S, part) & mask, S]

    for height in (1, 3, 5, 7, 9):
        B = 3**height
        rows = labels = nonzero = 0
        for A in range(1792, 25_001, 2304):
            if A < B+13 or (A-B-5)//(8*B) > degree:
                continue
            C, m, J, _ = polar(A, height)
            assert m % 256 == 0 and J <= degree
            direct = [0]*len(masks)
            for k, (j, t) in enumerate(terms):
                if j > J:
                    break
                label = A-B*t*t
                mark = sum(label % d == 0 for d in range(1, isqrt(label)+1)) % 2
                if mark:
                    for i, (words, _) in enumerate(addresses):
                        direct[i] ^= words[k][1]
                labels += 1
            for a, bits in zip(direct, masks):
                assert a == sum(((C & w).bit_count() % 2) << i for i, w in enumerate(bits))
                nonzero += a != 0
            rows += 1
        print("Height, rows, labels, words, nonzero", height, rows, labels, len(masks)*rows, nonzero)


if __name__ == "__main__":
    geometry()
    cover()
    probability()
    powers, logs = field()
    recovery(powers, logs)
    series(powers)
