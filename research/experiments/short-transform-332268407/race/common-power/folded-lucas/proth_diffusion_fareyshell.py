"""Local norm obstructions for every nonzero shell in a return rectangle."""

from collections import Counter
from math import isqrt, lcm, prod
from time import process_time


U = 166_096_403
B = 2**22
CUTOFF = 2**20
CEILING = 2**26
PERIOD_BITS = 87_000_000
SCALE_BITS = PERIOD_BITS+48


def odds(limit):
    """Index i is the odd integer 2i+1, strictly below an even limit."""
    sieve = bytearray([1])*(limit//2)
    sieve[0] = 0
    for i in range(1, isqrt(limit)//2+1):
        if sieve[i]:
            p = 2*i+1
            start = p*p//2
            sieve[start::p] = bytes((len(sieve)-1-start)//p+1)
    return sieve


def inert(p):
    if p % 29 == 0:
        return False
    return (p % 8 in (1, 3)) != (pow(p, 14, 29) == 1)


def inert_count(sieve, lower):
    count = 0
    for i in range(116):
        if inert(2*i+1):
            first = lower//2+(i-lower//2) % 116
            count += sieve[first::116].count(1)
    return count


def prime_counts():
    large = odds(CEILING)
    fresh = inert_count(large, B)
    del large
    flags = odds(CUTOFF)
    small = []
    for i, flag in enumerate(flags):
        if flag:
            p = 2*i+1
            assert inert(p) == (pow(-58, (p-1)//2, p) == p-1)
            if inert(p):
                small.append(p)
    assert len(small) == inert_count(flags, 0) == 40_913
    assert fresh == 1_831_696
    print("Small and available fresh inert primes", len(small), fresh)
    return small, fresh


def cover(small, fresh):
    # Sign does not change the valuation. Index h=abs(1+t) includes zero.
    alive = bytearray([1])*(B+2)
    for p in small:
        square = p*p
        saved = alive[square::square]
        alive[p::p] = bytes((B+1)//p)
        alive[square::square] = saved
    left = alive.count(1)+alive[:B].count(1)-2
    assert left == 1_641_197 < fresh

    # Independent progression sieve on the signed offsets.
    signed = bytearray([1])*(2*B+1)
    signed[B] = 0
    for p in small:
        square = p*p
        for start in range(p, min(square, B+2), p):
            for sign in (1, -1):
                first = (B-1+sign*start) % square
                if first <= 2*B:
                    signed[first::square] = bytes((2*B-first)//square+1)
    assert signed.count(1) == left
    assert signed[:B] == alive[B-1::-1] and signed[B+1:] == alive[2:]

    log_bound = 2*(20*len(small)+26*left)
    assert log_bound == 86_978_764 < PERIOD_BITS
    assert 3*B*(B+1) < 2**(SCALE_BITS-PERIOD_BITS)
    assert 3073**2 > 2*(B+1)
    print("Excluded, remaining, CRT bit bound", 2*B-left, left, log_bound)
    print("Common dyadic exponent", 2*U-2-SCALE_BITS)


def pure_dyadic():
    i = 15_325
    s = 3073+6*i
    witnesses = [(3, 11), (13, 163), (467, 5), (3, 17),
                 (827, 3), (173, 7), (5, 19), (7, 3)]
    assert (s*s) >> 30 == len(witnesses)
    table = odds(2**17)
    for i, flag in enumerate(table):
        if flag:
            p = 2*i+1
            assert (1+29*s*s*pow(2, 2*U+1, p)) % p
    for t, row in enumerate(witnesses, 1):
        for sign, p in zip((1, -1), row):
            assert table[p//2] and pow(-58, (p-1)//2, p) == p-1
            height = s*s+sign*(t << 30)
            residue = (1+29*height*pow(2, 2*U+1, p*p)) % (p*p)
            assert residue and residue % p == 0
    print("Pure dyadic s, exponent, shells removed", s, 2*U-2+30, 2*len(witnesses))


def build(bound, primes, bits, D):
    """Construct the two common coefficients for a small full replay."""
    weights = {}
    available = iter(primes)
    for t in range(-bound, bound+1):
        if t == 0:
            continue
        if any((1+t*c) % p == 0 and (1+t*c) % (p*p)
               for p, c in weights.items()):
            continue
        p = next(available)
        weights[p] = (p-1)*pow(t, -1, p*p) % (p*p)
    P = prod(p*p for p in weights)
    V = 2**bits
    assert V > 3*P*bound*(bound+1)

    def crt(residue):
        total = 0
        for p, c in weights.items():
            modulus = p*p
            other = P//modulus
            total += residue(c, modulus)*other*pow(other, -1, modulus)
        return total % P

    A = crt(lambda c, m: c*pow(232*D, -1, m))
    C = crt(lambda c, m: c*V)
    C += ((V//(bound+1)-C)//P+1)*P
    if (A+C) % 2 == 0:
        C += P
    assert 0 < A <= P and C*bound < V-P*bound
    return A, C, weights


def rectangle(root, period):
    """Compare a return histogram to clipped shells in the original norm."""
    M = root*root
    width = isqrt(M//14)+1
    heights = [a*(29*a+1)//2 for a in range(-width, width+1)]
    heights = [v for v in heights if v <= M]
    histogram = Counter(j*j % period for j in range(1, root+1))
    returns = sum(histogram[(M-v) % period] for v in heights)
    shells = {}
    for t in range(-(M//period), M//period+1):
        value = 1+232*(M+t*period)
        count = 0
        for j in range(1, root+1):
            square = value-232*j*j
            if 0 < square <= 1+232*M and isqrt(square)**2 == square:
                count += 1
        shells[t] = count
    assert returns == sum(shells.values())
    return shells


def controls():
    checks = aliases = 0
    for exponent in range(3, 8):
        root = 2**exponent
        for shift in range(1, 5):
            shells = rectangle(root, root*root >> shift)
            aliases += sum(count for t, count in shells.items() if t)
            checks += 1
    assert aliases > 0
    print("Unfiltered controls, noncentral points", checks, aliases)

    tested = points = 0
    for bound, bits, prime_list in ((1, 12, (3, 5)), (2, 26, (3, 5, 7, 11))):
        for D in (1, 4):
            A, C, weights = build(bound, prime_list, bits, D)
            for s in (1, 3, 7):
                root = isqrt(D << bits)*s
                q = D*(A+C*s*s)
                M = root*root
                assert q*bound < M < q*(bound+1) and (q//D) % 2
                n = 1+232*M
                for p, c in weights.items():
                    assert (232*q-n*c) % (p*p) == 0 and inert(p)
                for t, count in rectangle(root, q).items():
                    if t:
                        value = n+232*q*t
                        assert any(value % p == 0 and value % (p*p) for p in weights)
                        assert count == 0
                    else:
                        assert count > 0
                        points += count
                tested += 1
    print("Complete small CRT rectangles, central points", tested, points)


def check_obstruction():
    log_bound = 2**27
    assert 3073**2 > 2**23
    assert 15*16*16 < 2**12 and 2*log_bound+12 < 2*U+20
    assert U+17-log_bound == 31_878_692
    P = lcm(*range(3, 16, 2))
    a = 2*P*(5*pow(P, -1, 8) % 8)
    root = 2**23
    M = root*root
    checked = 0
    for q in (2**24, 2**24-1, 2**23+3):
        for r in range(1, M//(16*P*q)+1):
            value = M-8*P*r*q-a*(29*a+1)//2
            assert value > 0 and (value-root*root) % P == 0
            j = 1
            for k in range(3, 64):
                if ((value-j*j) >> k) % 2:
                    j += 1 << (k-1)
            assert (value-j*j) % (2**64) == 0
            checked += 1
    print("Local square controls, target lower bound exponent", checked, U+17-log_bound)


if __name__ == "__main__":
    start = process_time()
    controls()
    check_obstruction()
    pure_dyadic()
    cover(*prime_counts())
    print("CPU seconds", round(process_time()-start, 4))
