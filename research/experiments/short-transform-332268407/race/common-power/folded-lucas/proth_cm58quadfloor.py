"""Quadratic floor reciprocity, exact spectral weights and a mod-2^b control."""

from math import gcd
from time import process_time

from flint import ctx, fmpz


def roots(n):
    counts = [0]*n
    for x in range(n):
        counts[x*x % n] += 1
    return counts


def floor_checks():
    labels = primes = terms = 0
    for s in range(2, 49, 2):
        if s % 3 == 0:
            continue
        n = 1+58*s*s
        half = (n-1)//2
        bit = sum((x*x-1)//n-(x*x-2)//n for x in range(1, half+1))
        shifted = sum((x*x+58)//n-(x*x+57)//n for x in range(1, half+1))
        assert bit == shifted == 1 << (len(fmpz(n).factor())-1)
        assert bit % 2 == fmpz(n).is_prime()
        labels += 1
        primes += bit % 2
        terms += half
    print("Half-interval controls, primes, terms in each version", labels, primes, terms)


def ramanujan(d):
    """Integer sum of the exact-order frequencies, by elementary sieving."""
    row = [d]+[0]*(d-1)
    # Subtract the lower orders in the primitive-frequency sieve.
    for p, _ in fmpz(d).factor():
        p = int(p)
        width = d//p
        previous = row.copy()
        for j in range(d):
            assert previous[(j*p) % d] % p == 0
            row[j] -= previous[(j*p) % d]//p
    return row


def order_checks():
    tested = zero = 0
    for d in range(1, 512, 2):
        c = ramanujan(d)
        squarefree = all(e == 1 for p, e in fmpz(d).factor())
        for a in (1, 2, 3, -58):
            if gcd(a, d) != 1:
                continue
            actual = sum(c[(x*x-a) % d] for x in range(d))
            expected = d*int(fmpz(a).jacobi(d)) if squarefree else 0
            assert actual == expected
            tested += 1
            zero += not actual
    print("Integer Gauss order checks, zero contributions", tested, zero)


def table(p):
    result = [-1]*p
    for x in range(1, p):
        result[x*x % p] = 1
    result[0] = 0
    return result


def floor_fast(n, a, counts):
    """Return a complete floor sum for each threshold, by its differences."""
    mass = sum(counts)
    assert counts[0] == 1 and mass % 2
    start = a*((n-1)*(2*n-1)//6)-(mass-1)//2
    inverse = pow(a, -1, n)
    values = [start]
    for y in range(n):
        values.append(values[-1]-counts[inverse*y % n])
    assert values[-1] == start-mass

    def at(c):
        q, r = divmod(c, n)
        return values[r]-q*mass

    return at


def ambiguity():
    s, p, q = 28, 37, 1229
    n = 1+58*s*s
    assert n == p*q
    left, right = table(p), table(q)
    real = roots(n)
    other = []
    for y in range(n):
        cp, cq = left[y % p], right[y % q]
        assert real[y] == (1+cp)*(1+cq)
        alternative = 1+cp*cq+int(cq == 0)-int(cp == 0)
        assert alternative in ((1,) if not y else (0, 2))
        assert alternative-real[y] == -cp-int(cp == 0)-cq+int(cq == 0)
        if cp*cq == -1:
            assert not alternative
        other.append(alternative)
    modulus = 4
    assert sum(other) == n+p-q and (p-q) % (2*modulus) == 0
    for point in (0, 1, p, q, -58):
        delta = sum(other[x]*other[(point-x) % n]-real[x]*real[(point-x) % n]
                    for x in range(n))
        assert delta % modulus == 0

    comparisons = 0
    thresholds = tuple(range(-4, 5))+(-58, n//3, n-1, 2*n+1)
    for counts in (real, other):
        base = floor_fast(n, 1, counts)
        for a in (2, 3, 5, 58):
            scaled = floor_fast(n, a, counts)
            for c in thresholds:
                pieces = sum(base(-((j*n-c)//a)) for j in range(a))
                assert (pieces-scaled(c)) % modulus == 0
                comparisons += 1
            if a == 58:
                negative = floor_fast(n, -a, counts)
                for c in thresholds:
                    assert (negative(c)+n+scaled(1-c)) % modulus == 0
                    assert negative(c)-base(c) == -59*((n-1)*(2*n-1)//6)
        for c in (0, 1, 2):
            if counts is real:
                assert base(c) == sum((x*x-c)//n for x in range(n))
        print("Floor residues 0,1,2 and half parity",
              [base(c) % modulus for c in range(3)], (base(1)-base(2))//2 % 2)
    print("Distribution entries, floor comparisons", n, comparisons)


def larger():
    for b, u, s, k in ((27, 122, 81_950_203, 129),
                       (128, 160, 2_808_044_939_098_893_856_111_048_255_050_193_451_830_699, 21)):
        n = 1+58*(s << u)**2
        p = 1+(k << b)
        q, rem = divmod(n, p)
        assert s % 6 == 1 and 29*s*s < 1 << (2*u+1)
        assert not rem and p < q and fmpz(p).is_prime() and fmpz(q).is_prime()
        assert (q-p) % (1 << (b+2)) == 1 << (b+1)
        assert (p+q-2) % (1 << b) == 0
        print("Precision, exponent, index, prime bits", b, u, (s-3073)//6,
              p.bit_length(), q.bit_length())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    floor_checks()
    order_checks()
    ambiguity()
    larger()
    print("Internal CPU", round(process_time()-start, 6))
