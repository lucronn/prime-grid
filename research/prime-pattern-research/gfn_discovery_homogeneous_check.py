"""Independent integer bounds and complete shallow census of a^N + b^N."""

from hashlib import sha256
from itertools import combinations
from math import prod

from flint import fmpz
from gmpy2 import mpz, powmod_base_list, remove


N = 1 << 24
LOW, HIGH = 912_988, 1_260_512
SIZE = 2675
ROW_BYTES = (SIZE+7)//8
EXPECTED = {
    32: (15, 5_645_285, "36ba8abd1551c5d25a62f23e99f38dbac70639646ff9d47ac55c61bc091ee82d"),
    36: (167, 5_075_454, "ef0234fad07865f07e43b58c7ee6c2e9b72c83a692c5e34c6c72633f5c3e2300"),
    38: (628, 4_817_632, "3d2293ccf1c30b0226a8d1f16cb009a87be341a434452e1722e2269d240b9e23"),
}


def axes():
    primes = [p for p in range(2, 1024) if fmpz(p).is_prime()]
    # Grow each integer once, appending full prime powers to earlier rows.
    smooth = [(1, ())]
    for p in primes:
        if p > 211:
            break
        if p == 3:
            continue
        for i in range(len(smooth)):
            value, support = smooth[i]
            value *= p
            while value <= HIGH:
                smooth.append((value, support+(p,)))
                value *= p
    left = sorted(row for row in smooth if row[0] >= LOW and row[0] % 2 == 0)[:SIZE]
    large = [p for p in primes if p > 211][:74]
    right = sorted((p*q, (p, q)) for p, q in combinations(large, 2))[:SIZE]
    a, b = dict(left), dict(right)
    assert len(a) == len(b) == SIZE and len(large) == 74
    assert set().union(*a.values()).isdisjoint(set().union(*b.values()))
    assert all(x % 2 == 0 and x % 3 for x in a)
    assert all(y % 2 and y == prod(b[y]) for y in b)
    assert 1 < min(b) <= max(b) < LOW <= min(a) <= max(a) <= HIGH
    print("Endpoints a and b", min(a), max(a), min(b), max(b))
    return a, b


def size_bounds():
    # Rational bounds on log10(LOW) and log2(HIGH), checked as small powers.
    assert LOW**3617 > 10**21559 and N*21559 > 99_999_999*3617
    assert HIGH**674 < 1 << 13659 and N*13659+674 < 340_000_000*674
    # (a+1)^N/a^N >= 1+N/a > 2. Each row is strictly increasing in b,
    # below 2*a^N and disjoint from every later row.
    assert HIGH < N
    print("Distinct odd candidates in digit and bit range", SIZE**2)


def valuation(base, p, exponent=N):
    # An odd prime can occur only at dyadic order. Once z = 1 mod p,
    # v_p(z^2-1) = v_p(z-1) because z+1 is a unit. At two, each
    # squaring after the first adds exactly one to the valuation.
    if p == 2:
        return int(remove(base*base-1, 2)[1])+exponent.bit_length()-2
    dyadic = (p-1) & -(p-1)
    assert dyadic <= exponent
    return int(remove(mpz(base)**dyadic-1, p)[1])


def supported_bound(a, b):
    # Upper-bound each valuation over all opposite coordinates. Multiplying
    # these separate maxima can overcharge the largest part of a single P-1.
    def bound(axis, other):
        powers = {}
        for p in set().union(*axis.values()):
            v = max(valuation(x, p) for x in other)
            assert v < N
            powers[p] = p**v
        return max(prod(powers[p] for p in support) for support in axis.values())

    limit = bound(a, b)*bound(b, a)
    # An odd p | ab dividing P+1 would need an element of order 2*N.
    # The odd summand is 1 mod 4 and the even summand is 0 mod 4.
    assert HIGH < 2*N and limit.bit_length() == 143
    print("Upper bounds on ab-supported parts of P-1 and P+1", limit, 2,
          "bits", limit.bit_length(), 2)
    exponent = 1024
    assert all(p < exponent for p in set().union(*a.values(), *b.values()))
    for x, y in zip(list(a)[::97], list(reversed(b))[::97], strict=True):
        value = mpz(x)**exponent+mpz(y)**exponent
        for p in a[x]+b[y]:
            base = y if p in a[x] else x
            assert remove(value-1, p)[1] == valuation(base, p, exponent)
            assert remove(value+1, p)[1] == (p == 2)


def census(a, b):
    # For any prime divisor q the unit a/b has order 2*N, so q=1+2*N*k.
    # Store the entire row of b positions per target value, including ties.
    assert ROW_BYTES == 335
    values = list(map(mpz, [*a, *b]))
    masks = [(1 << SIZE)-1]*SIZE
    bits = [1 << i for i in range(SIZE)]
    probes = {(i, SIZE-i-1): True for i in range(0, SIZE, 97)}
    start, primes = 1, 0
    for depth in EXPECTED:
        stop = (1 << depth)//(2*N)
        for k in range(start, stop):
            q = 1+2*N*k
            if not fmpz(q).is_prime():
                continue
            primes += 1
            powers = powmod_base_list(values, N, q)
            buckets = {}
            for y, bit in zip(powers[SIZE:], bits, strict=True):
                target = q-y
                buckets[target] = buckets.get(target, 0) | bit
            for i, x in enumerate(powers[:SIZE]):
                masks[i] &= ~buckets.get(x, 0)
            for i, j in probes:
                residue = pow(int(values[i]), N, q)+pow(int(values[SIZE+j]), N, q)
                probes[i, j] &= residue % q != 0
        start = stop
        assert all(bool(masks[i] & bits[j]) == keep for (i, j), keep in probes.items())
        total = sum(row.bit_count() for row in masks)
        digest = sha256(b"".join(row.to_bytes(ROW_BYTES, "little") for row in masks)).hexdigest()
        assert (primes, total, digest) == EXPECTED[depth]
        print("Depth, progression primes, survivors, SHA-256", depth, primes, total, digest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable integer and support checks")
    left, right = axes()
    size_bounds()
    supported_bound(left, right)
    census(left, right)
