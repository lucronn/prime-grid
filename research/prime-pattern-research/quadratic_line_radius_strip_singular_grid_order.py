"""Power-of-two norm rows, exact-order trace deletion and aligned pair counts."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_hecke import divisor_mark


L = 332_192_807


def positions(n):
    for w in range(1, isqrt((1 << (n+2))-1)+1, 2):
        if w % 3:
            yield w


def trace(w, d, k, modulus=None):
    """V_k by doubling two consecutive traces, with or without reduction."""
    low, high = 2, w
    norm = 1
    base = 1 << d
    for digit in bin(k)[2:]:
        middle = low*high-w*norm
        if digit == '1':
            low, high = middle, high*high-2*base*norm
            norm = norm*norm*base
        else:
            low, high = low*low-2*norm, middle
            norm *= norm
        if modulus:
            low %= modulus
            high %= modulus
            norm %= modulus
    return low


def vanishes(n, s):
    degree = 2**(s-3)-1
    return 3*(n-1) > 2*(4*degree-1)+3*(s-4)


def toggled(items):
    odd = set()
    for item in items:
        odd.symmetric_difference_update((item,))
    return odd


def small():
    seen = {}
    by_height = {}
    for start, stop in [(1, 21), (23, 27)]:
        counts = Counter()
        for n in range(start, stop+1, 2):
            A = 1 << (n+2)
            data = {}
            first = {}
            for w in positions(n):
                value = A-w*w
                factors = [(int(p), e) for p, e in fmpz(value).factor()]
                core = prod(p for p, e in factors if e % 2)
                mark = divisor_mark(value)
                assert core % 24 == 7 and core not in first
                first[core] = seen.setdefault(core, n)
                assert n % first[core] == 0
                assert mark == (fmpz(core).is_prime() and dict(factors)[core] % 4 == 1)
                data[w] = core, mark
                counts['labels'] += 1
                counts['primes'] += int(value == core and mark)
                counts['false marks'] += int(value != core and mark)
            by_height[n] = data
            lifted = {}
            for d in by_height:
                if n % d:
                    continue
                k = n//d
                image = {}
                for W, (core, mark) in by_height[d].items():
                    w = abs(trace(W, d, k))
                    assert w not in image and data[w][0] == core
                    image[w] = core
                    if k == 1:
                        continue
                    if d >= 3:
                        assert (A-w*w+1) % (1 << (d+2))
                        counts['deep exclusions'] += 1
                    v = k
                    correction = 0
                    while v % core == 0 and fmpz(core).is_prime():
                        v //= core
                        correction ^= 1
                    assert mark ^ correction == data[w][1]
                    counts['proper lifts'] += 1
                    counts['exceptions'] += correction
                assert set(image) == {w for w, (core, _) in data.items() if d % first[core] == 0}
                lifted[d] = set(image)
            for d, image in lifted.items():
                for e in lifted:
                    assert image & lifted[e] == lifted[gcd(d, e)]
                    counts['intersections'] += 1
            for s in range(4, 9):
                D = 1 << s
                parity = toggled(w*w % D for w, (_, bit) in data.items() if bit)
                if vanishes(n, s):
                    assert not parity
                    counts['certified rows'] += 1
                clipped = toggled(w*w % D for w, (_, bit) in data.items() if bit and w*w < A//2)
                counts['clip changes'] += clipped != parity
                primitive = toggled(w*w % D for w, (core, bit) in data.items()
                                    if bit and first[core] == n)
                recovered = parity.copy()
                for d in lifted:
                    if d == n:
                        continue
                    layer = (w for w in lifted[d] if first[data[w][0]] == d and data[w][1])
                    recovered ^= toggled(w*w % D for w in layer)
                assert primitive == recovered
                counts['exact rows'] += 1
                for d in lifted:
                    k = n//d
                    classes = {w*w % D: trace(w, d, k, D)**2 % D for w in range(1, D, 2)}
                    assert len(set(classes.values())) == len(classes) == D//8
                    assert all(trace(w, d, k, D)**2 % D == classes[w*w % D]
                               for w in range(1, D, 2))
                    counts['permutations'] += 1
        print('Odd heights', start, stop, dict(counts))


def small_pair():
    for n in (15, 21, 33, 35):
        A = 1 << (n+2)
        removed = {abs(trace(w, d, n//d)) for d in range(1, n, 2)
                   if n % d == 0 for w in positions(d)}
        labels = [A-w*w for w in positions(n) if w*w % 16 == 1 and w not in removed]
        marks = sum(map(divisor_mark, labels))
        primes = sum(int(fmpz(value).is_prime()) for value in labels)
        assert marks % 2 == (n != 35)
        print('Minus one mod 16, height, positions, primes, extra, parity',
              n, len(labels), primes, marks-primes, marks % 2)


def coprime_pairs(B):
    """Sum 2^omega(a) for a<=B, 3 not dividing a."""
    root = isqrt(B)
    mu = [1]*(root+1)
    for i in range(2, root+1):
        if fmpz(i).is_prime():
            for j in range(i, root+1, i):
                mu[j] *= -1
            for j in range(i*i, root+1, i*i):
                mu[j] = 0

    def units(x):
        return x-x//3

    def pairs(t):
        m = isqrt(t)
        half = sum(units(t//i) for i in range(1, m+1) if i % 3)
        return 2*half-units(m)**2

    return sum(mu[d]*pairs(B//(d*d)) for d in range(1, root+1) if d % 3 and mu[d])


def bounds():
    direct = 0
    for B in range(1, 301):
        if B % 3:
            direct += 2**len(fmpz(B).factor())
        assert coprime_pairs(B) == direct
    for bits in (41, 42, 43, 44, 45, 46, 51, 52, 53, 54, 55):
        print('Core exponent and max order', bits, coprime_pairs(isqrt((1 << bits)//3)))


def seed(d):
    A = 1 << (d+2)
    primes, extras = [], []
    for w in positions(d):
        value = A-w*w
        if divisor_mark(value):
            (primes if fmpz(value).is_prime() else extras).append(w)
    assert (1 in primes+extras) == (d == 29)
    print('Seed, positions, primes, extra marks', d, sum(1 for _ in positions(d)), len(primes), len(extras))
    return primes+extras


def production(seeds, multiple, s):
    D = 1 << s
    qs = []
    t = (multiple*L+4096)//29
    while len(qs) < 3:
        t += 1
        if t % 24 != 7 and all(t % f for f in range(2, isqrt(t)+1)):
            qs.append(t)
    print('Target, depth, q, q mod 24', multiple, s, qs, [q % 24 for q in qs])
    assert 2*29*qs[0]-29*qs[-1]+2 > multiple*L
    for q in qs:
        assert vanishes(q, s-4) and not vanishes(q, s-3)
        answers = []
        for d in (29, 31):
            n = q*d
            assert vanishes(n, s) and not vanishes(n, s+1)
            assert 2*n-d*qs[-1]+2 > multiple*L
            inverse = pow(d, -1, D//8)
            labels = []
            for w in seeds[d]:
                square = trace(w, d, q, D)**2 % D
                assert square == pow(w, 2*q, D)
                labels.append(pow(square, inverse, D))
            assert len(labels) == len(set(labels))
            assert (1 in labels) == (d == 29)
            assert sum(x % (D//16) == 1 for x in labels) % 2 == (d == 29)
            answers.append(set(labels))
        forced = answers[0] ^ answers[1]
        assert 1 in forced
        print('q, normalized common, forced, 1 present', q, len(answers[0] & answers[1]), len(forced), 1 in forced)
    for d in (29, 31):
        lower = d*qs[0]
        height = d*qs[-1]+2
        a = (height+6)//3
        assert 3*a-3 > height and a > qs[-1]+2
        print('Base, min n, max height, proof bits, full and proof log2 supply floors',
              d, lower, height, a, (lower+2)//2-s-2, (lower+2)//2-a-2)
        p = height-a-1
        z = a-2
        fixed = 2*(2*p+z)*Fraction('.0066899224')
        for delay in [0, Fraction(1, 1000)]:
            proof = (fixed+(8*p+3*z)*delay)/86400
            print('Proof and independent replay, days left after 75 reserve', float(proof), float(290-proof))


if __name__ == '__main__':
    small()
    small_pair()
    bounds()
    seeds = {d: seed(d) for d in (29, 31)}
    production(seeds, 1, 29)
    production(seeds, 2, 30)
