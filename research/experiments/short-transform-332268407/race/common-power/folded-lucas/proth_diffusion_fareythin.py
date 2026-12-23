"""Finite certificates for the reciprocal sum over two thin quadratic forms."""

from itertools import accumulate
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpq, fmpz


PERIOD = 232
CUTOFF = 320
TOP = 166_096_435
MAX_H = 42
TYPES = (1, 29)


def chi(n):
    if n % 2 == 0:
        return 0
    return int(fmpz(-232).jacobi(n))


def certify_bounds():
    values = [chi(n) for n in range(1, PERIOD+1)]
    for n in range(1, 2*PERIOD+1):
        sign = (0, 1, 0, 1, 0, -1, 0, -1)[n % 8]
        assert values[(n-1) % PERIOD] == chi(n) == sign*fmpz(n).jacobi(29)
    prefix = list(accumulate(values))
    assert prefix[-1] == 0 and min(prefix) == -4 and max(prefix) == 8
    a = sum(fmpq(x, i) for i, x in enumerate(values, 1))
    b = sum(arb(i).log()*x/i for i, x in enumerate(values, 1))
    assert a > fmpq(2, 5) and b < -arb(3)/5
    assert fmpq(2, 5)-fmpq(4, PERIOD) > fmpq(3, 8)
    assert fmpq(3, 5)-fmpq(2*PERIOD, 2**12)-fmpq(4, PERIOD) > 0
    print("Character prefix min, max, total", min(prefix), max(prefix), prefix[-1])
    print("Period sums A, B", arb(a), b)

    log_two = arb(2).log()
    assert CUTOFF % 10 == 0 and CUTOFF//10 >= 12
    assert CUTOFF*log_two > 5
    area = 2/arb(58).sqrt()
    coefficient = area*80/3 + 7*CUTOFF*log_two*2**MAX_H/2**(CUTOFF//5)
    total = area*CUTOFF*log_two + 8*(arb(TOP)/CUTOFF).log() + 8/(TOP*log_two)
    assert coefficient < 8 and total < 164 < 560
    print("Count coefficient, reciprocal coefficient", coefficient, total)


def local_roots(p):
    return 1+(p-1)*(1+chi(p))


def check_roots():
    moduli = [q for q in range(2, 62)
              if all(e == 1 for _, e in fmpz(q).factor())]
    for q in moduli:
        roots = prod(local_roots(int(p)) for p, _ in fmpz(q).factor())
        assert roots**2 <= q**3
        for H in (1, 2, 5, MAX_H):
            for g in TYPES:
                w = (58//g)*pow(4, H, q) % q
                count = sum((g*b*b+w*c*c) % q == 0
                            for b in range(q) for c in range(q))
                assert count == roots
    print("Modular root counts", len(moduli)*4*len(TYPES))


def check_convolution(z):
    harmonics = [fmpq(0)]
    coefficients = [0]*(z+1)
    for d in range(1, z+1):
        harmonics.append(harmonics[-1]+fmpq(1, d))
        sign = chi(d)
        for m in range(d, z+1, d):
            coefficients[m] += sign
    assert min(coefficients) == 0
    direct = sum(fmpq(a, m) for m, a in enumerate(coefficients[1:], 1))
    transformed = sum(chi(d)*harmonics[z//d]/d for d in range(1, z+1))
    assert direct == transformed
    if z >= PERIOD:
        initial = sum(chi(d)*harmonics[z//d]/d for d in range(1, PERIOD+1))
        assert direct >= initial - 4*harmonics[z//PERIOD]/PERIOD
    if z >= 2**12:
        assert arb(direct) > 3*arb(z).log()/8
    return direct


def sieve_weights(z):
    mu, alpha, h = {}, {}, {}
    for d in range(1, z+1):
        factors = fmpz(d).factor()
        if any(e > 1 for _, e in factors):
            continue
        primes = [int(p) for p, _ in factors]
        mu[d] = (-1)**len(primes)
        alpha[d] = fmpq(prod(local_roots(p) for p in primes), d*d)
        h[d] = fmpq(1)
        for p in primes:
            h[d] *= fmpq(local_roots(p), p*p-local_roots(p))
    G = sum(h.values())
    assert G >= check_convolution(z)
    weights = {}
    for d in h:
        mass = sum(h[j] for j in h if j*d <= z and gcd(j, d) == 1)
        weights[d] = mu[d]*h[d]*mass/(G*alpha[d])
    assert weights[1] == 1 and max(map(abs, weights.values())) == 1
    for r in h:
        diagonal = sum(weights[d]*alpha[d] for d in h if d % r == 0)
        assert diagonal == mu[r]*h[r]/G
    quadratic = sum(weights[d]*weights[e]*alpha[d]*alpha[e]/alpha[gcd(d, e)]
                    for d in h for e in h)
    assert quadratic == 1/G
    return weights


def check_boxes(weights, z):
    pairs = {lcm(d, e) for d in weights for e in weights}
    checked = primes = 0
    for H in (1, 3, 5):
        for g in TYPES:
            w = (58//g)*4**H
            B, C = isqrt(2**14//g), isqrt(2**14//w)
            values = [g*b*b+w*c*c for b in range(1, B+1) for c in range(1, C+1)]
            actual = sum(x > z and fmpz(x).is_prime() for x in values)
            squares = sum(sum(v for d, v in weights.items() if x % d == 0)**2
                          for x in values)
            counts = {}
            for q in pairs:
                roots = prod(local_roots(int(p)) for p, _ in fmpz(q).factor())
                counts[q] = sum(x % q == 0 for x in values)
                error = abs(counts[q]*q*q-roots*B*C)
                assert error <= roots*((B+C)*q+q*q)
            expansion = sum(a*b*counts[lcm(d, e)]
                            for d, a in weights.items() for e, b in weights.items())
            assert actual <= squares == expansion
            checked += len(pairs)
            primes += actual
    print("Box remainder checks, prime occurrences above z", checked, primes)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    certify_bounds()
    check_roots()
    for level in (13, 29, 64, 128):
        weights = sieve_weights(level)
        if level == 29:
            check_boxes(weights, level)
    print("Selberg levels", 13, 29, 64, 128)
    print("Convolution at 4096", arb(check_convolution(4096)))
    print("CPU seconds", round(process_time()-start, 4))
