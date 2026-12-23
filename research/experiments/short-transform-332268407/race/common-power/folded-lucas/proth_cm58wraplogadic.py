"""Exact finite 2-adic prime counts and loss of information under residue folding."""

from fractions import Fraction
from math import comb, gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from proth_cm58wraplogtrace import M, proth

COUNT = 1 << 27
RING = 1 << 56
EXPONENTS = range(23, 30)


def lagrange():
    weights = {}
    for e in EXPONENTS:
        w = prod(Fraction(1 << j, (1 << j) - (1 << e)) for j in EXPONENTS if j != e)
        weights[e] = w.numerator * pow(w.denominator, -1, COUNT) % COUNT
    for j in range(7):
        assert sum(w * (1 << (e*j)) for e, w in weights.items()) % COUNT == int(j == 0)
    return weights


WEIGHTS = lagrange()


def limits():
    # Every possible small prime is included. Computing modular powers needs no live list.
    residues = [(-pow(2, -M, d**16)) % (d**16)
                for d in range(5, 1 << 14, 2) if d % 3]
    assert min(residues) > 3 << 26
    cap = (M+28)//14
    largest = [max(3, (cap//i).bit_length()-1) for i in range(1, 9)]
    assert sum(EXPONENTS) - sum(largest[:7]) >= 27
    assert min(EXPONENTS) >= largest[7]
    print("Small bases, minimum multiplier, large multiplicity ceiling",
          len(residues), min(residues), cap)
    print("Denominator bounds, valuation margin, Lagrange weights",
          largest, sum(EXPONENTS)-sum(largest[:7]), list(WEIGHTS.values()))
    # Sparse residue algebra using J^2 = phi(D) * J at the actual exponent.
    for b in range(27):
        folded = 0
        coefficient = 1 << (26-b)
        order = pow(2, M+b, RING)
        for e in range(1, 30):
            coefficient = (2*coefficient + order*coefficient**2) % RING
            if e in WEIGHTS:
                folded += (coefficient >> e)*WEIGHTS[e]
        assert folded % COUNT == 1 << (26-b)
    print("Prize-scale folded depths predicting every slot prime", 27)


def finite(m, h):
    """Square the actual Dirichlet vector 29 times, applying the product cutoff each time."""
    cap = (3 << (m+h)) + 1
    pairs = [(i*j, i, j, 1 + (i != j))
             for i in range(1, isqrt(cap)+1, 2) if i % 3
             for j in range(i, cap//i+1, 2) if j % 3]
    vector = [int(i % 6 in (1, 5)) for i in range(cap+1)]
    result = {k: 0 for k in range(2, 3 << h, 3)}
    for e in range(1, 30):
        out = [0]*(cap+1)
        for n, i, j, copies in pairs:
            out[n] += copies * vector[i] * vector[j]
        vector = [v % RING for v in out]
        if e in WEIGHTS:
            for k in result:
                value = vector[1+(k << m)]
                assert value % (1 << e) == 0
                result[k] = (result[k] + WEIGHTS[e]*(value >> e)) % COUNT
    return result


def literal_fold():
    m, h = 5, 2
    cap = (3 << (m+h)) + 1
    for b in range(h+1):
        modulus = 3 << (m+b)
        units = [i for i in range(modulus) if gcd(i, modulus) == 1]
        vector = [0]*modulus
        for n in range(1, cap+1):
            if gcd(n, modulus) == 1:
                vector[n % modulus] += 1
        coefficient = 1 << (h-b)
        for _ in range(29):
            out = [0]*modulus
            for i in units:
                for j in units:
                    out[i*j % modulus] += vector[i]*vector[j]
            vector = [v % RING for v in out]
            coefficient = (2*coefficient + len(units)*coefficient**2) % RING
            assert all(vector[i] == (coefficient + int(i == 1)) % RING for i in units)
    print("Literal residue squarings matching the collapsed formula", 29*(h+1))


def benchmark():
    cases = [(5, 2), (7, 3), (9, 4), (11, 1)]
    runs = []
    for _ in range(3):
        start = process_time()
        recovered = [finite(m, h) for m, h in cases]
        split = process_time()
        truth = [{k: int(proth(1+(k << m))) for k in range(2, 3 << h, 3)} for m, h in cases]
        runs.append((split-start, process_time()-split))
        assert recovered == truth
    nodes = 0
    for (m, h), values in zip(cases, recovered):
        flags = {k: int(fmpz(1+(k << m)).is_prime()) for k in values}
        assert flags == values
        for b in range(h+1):
            width = 3 << b
            for r in range(2, width, 3):
                estimate = sum(v for k, v in values.items() if k % width == r) % COUNT
                assert estimate == sum(flags[k] for k in range(r, 3 << h, width))
                nodes += 1
    print("Slots, primes, pooled counts",
          sum(map(len, recovered)), sum(sum(v.values()) for v in recovered), nodes)
    print("Median CPU ms 29 squarings and Proth", *(1000*median(t) for t in zip(*runs)))


def power_binomial(e, d):
    """Compute binomial(2^e+2^d-1,2^d) mod 2^27 by removing odd unit factors."""
    while d >= 2 and min(2*e, e+d) >= 27:
        e -= 1
        d -= 1
    return int(fmpz.bin_uiui((1 << e)+(1 << d)-1, 1 << d) % COUNT)


def high_powers():
    for d in range(16):
        for e in range(15, 18):
            literal = fmpz.bin_uiui((1 << e)+(1 << d)-1, 1 << d)
            assert power_binomial(e, d) == literal % COUNT
    cases = [(24,), (23, 23), (22,)*5, (21,)*11, (23, 22, 22, 22)]
    for ds in cases:
        # Factor exponents 1, 2^d_1, ... . The first supplies the factor 2^e.
        assert sum(1 << d for d in ds) + 1 <= (M+28)//14
        samples = [prod(power_binomial(e, d) for d in ds) % COUNT for e in EXPONENTS]
        assert sum(w*z for w, z in zip(WEIGHTS.values(), samples)) % COUNT == 0
        if ds == (24,):
            print("Large synthetic exponents 1 and 2^24, normalized values", samples)
            assert all(samples)
    print("Independent binomial controls and synthetic patterns", 48, len(cases))


def iwasawa():
    # Work in Z/2^t[g]/(g^N+1). Repeatedly multiply the power by g-1.
    checks = 0
    for n in (2, 4, 8, 16, 32, 64, 128):
        for t in (1, 2, 3, 5, 9):
            v = [1] + [0]*(n-1)
            for degree in range(t*n):
                if degree == t*n-1:
                    assert v == [1 << (t-1)]*n
                shifted = [-v[-1]] + v[:-1]
                v = [(a-b) % (1 << t) for a, b in zip(shifted, v)]
            assert not any(v)
            checks += 1
    print("Sharp dyadic truncation controls", checks)
    # True prime atoms inside and outside the target at reduced levels.
    pairs = 0
    for m in range(5, 16, 2):
        q = 1 << m
        n = q//4
        logs = {pow(5, j, 2*q): j for j in range(2*n)}
        a = next(1+k*q for k in range(2, 3*256, 3) if fmpz(1+k*q).is_prime())
        b = next(1+k*q//2 for k in range(1, 3*512, 6) if fmpz(1+k*q//2).is_prime())
        assert a % 3 == b % 3 == 2 and a % q == 1 and b % q != 1
        i, j = logs[a % (2*q)], logs[b % (2*q)]
        for bits in range(max(1, m-9), m-1):
            first = n >> bits
            assert all((comb(i, r)-comb(j, r)) % (1 << bits) == 0 for r in range(first))
            assert (comb(i, first)-comb(j, first)) % (1 << bits) != 0
            pairs += 1
    witness = 1 + (101 << 513)
    assert witness % 3 == 2 and proth(witness) and fmpz(witness).is_prime()
    print("Prime-atom prefix checks, first different degrees at 27 bits as powers of two",
          pairs, M-2-27, 512-27)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    limits()
    benchmark()
    literal_fold()
    high_powers()
    iwasawa()
    print("CPU seconds", round(process_time()-start, 4))
