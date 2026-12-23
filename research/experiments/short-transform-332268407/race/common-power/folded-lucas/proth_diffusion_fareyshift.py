"""Exact gcd with a shifted quadratic norm via two short power relations."""

from hashlib import sha256
from math import isqrt
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareybelt import direct, previous, strike
from proth_diffusion_fareypool import FIRST, LIMIT, SIZE, U

M = 2*U+1
OTHER = {1_092_236_459: 14_881_123, 1_078_794_083: 37_984_188}


def basis(m, t, a_bits, y_bits):
    """Choose neighboring Euclidean rows with short residuals and coefficients."""
    def cost(row):
        k, j, rem = row
        return k*a_bits + j*y_bits + abs(rem)

    high, low = (1, 0, m), (0, 1, -t)
    if t > m:
        high, low = low, high
    best = tuple(sorted((high, low), key=cost))
    while low[2]:
        q = abs(high[2])//abs(low[2])
        high, low = low, tuple(x+q*y for x, y in zip(high, low))
        pair = tuple(sorted((high, low), key=cost))
        if (cost(pair[0]), cost(pair[1])) < (cost(best[0]), cost(best[1])):
            best = pair
    return best


def multiply(x, y):
    a, b = x
    c, d = y
    return a*c-58*b*d, a*d+b*c


def power(a, j):
    """(-a + sqrt(-58))^j by binary powering."""
    base = -fmpz(a), fmpz(1)
    value = fmpz(1), fmpz(0)
    while j:
        if j & 1:
            value = multiply(value, base)
        j >>= 1
        if j:
            base = multiply(base, base)
    return value


def relation(A, a, row):
    k, j, r = row
    x, y = power(a, j)
    scalar = (-fmpz(A))**k << max(r, 0)
    return x*scalar-(fmpz(1) << max(0, -r)), y*scalar


def norm(v):
    a, b = v
    return a*a+58*b*b


def index(v, w):
    """Index of vO + wO for O = Z[sqrt(-58)], ignoring powers of two."""
    a, b = v
    c, d = w
    result = norm(v).gcd(norm(w)).gcd(a*d-b*c).gcd(a*c+58*b*d)
    return result//(result & -result)


def from_one(A, m, t, a, v):
    """Project both inputs modulo one short norm and take the gcd."""
    R = norm(v)
    if R == 0:
        return None
    n = 1+A*pow(fmpz(2), m, R)
    q = (a+pow(fmpz(2), t, R))**2+58
    return R.gcd(n).gcd(q)


def shifted(A, m, t, a):
    rows = basis(m, t, A.bit_length(), (a*a+58).bit_length()//2+1)
    v = relation(A, a, rows[0])
    rough = max(x.bit_length() for x in v)
    k, j, r = rows[1]
    if abs(r)+k*A.bit_length()+j*((a*a+58).bit_length()//2+1) > 3*rough+64:
        answer = from_one(A, m, t, a, v)
        if answer is not None:
            return answer
    return index(v, relation(A, a, rows[1]))


def literal(A, m, t, a):
    return (1+(fmpz(A) << m)).gcd(((fmpz(1) << t)+a)**2+58)


def controls():
    rng = Random(2026121758)
    checks = hits = repeated = 0
    for m in (3, 5, 11, 19, 31, 67, 113, 257, 1023):
        for t in (*range(0, min(12, m)), m//2, m, m+1, 2*m):
            for _ in range(20):
                a = rng.randint(-7, 7)
                A = rng.randint(1, 4095)
                rows = basis(m, t, A.bit_length(), 4)
                (k, j, _), (l, h, _) = rows
                assert abs(k*h-l*j) == 1
                assert all(k*m-j*t == r for k, j, r in rows)
                expected = literal(A, m, t, a)
                v, w = [relation(A, a, row) for row in rows]
                assert expected == index(v, w) == shifted(A, m, t, a)
                assert from_one(A, m, t, a, v) in (expected, None)
                checks += 1
                hits += expected > 1
                repeated += expected > 1 and any(e > 1 for _, e in expected.factor())
    for p in (31, 37, 59, 61, 67):
        z = int(fmpz(-58 % p).sqrtmod(p))
        z = (z-(z*z+58)*pow(2*z, -1, p*p)) % (p*p)
        for t in (3, 10, 17, 54, 67):
            A = -pow(2, -67, p*p) % (p*p)
            a = (z-pow(2, t, p*p)) % (p*p)
            expected = literal(A, 67, t, a)
            assert expected % (p*p) == 0 and expected == shifted(A, 67, t, a)
            checks += 1
            hits += 1
            repeated += 1
    print("Small checks, nonunit, repeated", checks, hits, repeated)


def anchor(m):
    return (isqrt(5*m*m)-m)//4


def timings():
    A = 29*(FIRST+6*(SIZE-1))**2
    for m, repeats in ((1023, 50), (16383, 16), (262143, 3), (1048575, 1)):
        t = anchor(m)
        start = process_time()
        for _ in range(repeats):
            fast = shifted(A, m, t, 1)
        mid = process_time()
        for _ in range(repeats):
            slow = literal(A, m, t, 1)
        stop = process_time()
        assert fast == slow
        print("m, repeats, compressed and direct seconds per gcd",
              m, repeats, (mid-start)/repeats, (stop-mid)/repeats)


def probes():
    """Find split primes dividing the 64 probes in the first new dyadic band."""
    answers = {}
    for p in range((1 << 20)+1, 1 << 21, 2):
        if not fmpz(p).is_prime() or int(fmpz(-58).jacobi(p)) < 0:
            continue
        z = int(fmpz(-58 % p).sqrtmod(p))
        x = pow(2, anchor(M), p)
        for offset in range(64):
            if x == z-1 or x == p-z-1:
                assert p not in answers
                answers[p] = anchor(M)+offset
            x = (2*x) % p
    return answers


def target():
    start = process_time()
    probes_found = probes()
    print("Probe factors and exponents, CPU", probes_found, process_time()-start)
    assert probes_found == {1_635_031: 102_653_247, 1_997_321: 102_653_265}
    start = process_time()
    mask = previous()
    strike(mask, direct(LIMIT, 8*LIMIT, U, FIRST))
    assert mask.count(1) == 16_670_209
    for p, i in OTHER.items():
        assert fmpz(p).is_prime() and mask[i]
        assert (1+29*(FIRST+6*i)**2*pow(2, M, p)) % p == 0
        mask[i] = 0
    print("Mask reconstruction CPU", process_time()-start)
    checks = []
    witness = sha256()
    for p, t in probes_found.items():
        z = (pow(2, t, p)+1) % p
        assert (z*z+58) % p == 0
        root = z*pow(58*pow(2, U, p), -1, p) % p
        starts = sorted((v-FIRST)*pow(6, -1, p) % p for v in (root, -root))
        raw = new = 0
        for first in starts:
            for i in range(first, SIZE, p):
                raw += 1
                if mask[i]:
                    assert (1+58*pow(4, U, p)*(FIRST+6*i)**2) % p == 0
                    mask[i] = 0
                    new += 1
                    checks.append((29*(FIRST+6*i)**2, t, p))
                    witness.update(i.to_bytes(4, "little")+p.to_bytes(4, "little"))
        print("p, starts, raw, new", p, starts, raw, new)
    print("New pair SHA-256", witness.hexdigest())
    print("Total excluded, remaining, mask SHA-256", SIZE-mask.count(1),
          mask.count(1), sha256(mask).hexdigest())
    # Apply both fixed probe exponents to the four earliest unresolved labels.
    for i in (1, 2, 7, 16):
        assert mask[i]
        for t in probes_found.values():
            checks.append((29*(FIRST+6*i)**2, t, 1))
    del mask
    start = process_time()
    answers = [shifted(A, M, t, 1) for A, t, _ in checks]
    mid = process_time()
    largest = 0
    for (A, t, p), answer in zip(checks, answers):
        rows = basis(M, t, 63, 3)
        v, w = [relation(A, 1, row) for row in rows]
        largest = max(largest, norm(v).bit_length(), norm(w).bit_length())
        assert answer == index(v, w) == from_one(A, M, t, 1, v)
        assert answer == p
    print("GCDs, equal to predicted, largest norm bits", len(checks),
          sum(g == p for g, (_, _, p) in zip(answers, checks)), largest)
    print("Probe basis at 63 bits", [basis(M, t, 63, 3) for t in probes_found.values()])
    print("GCD CPU primary, check", mid-start, process_time()-mid)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    controls()
    timings()
    target()
    print("Internal CPU", process_time()-begin)
