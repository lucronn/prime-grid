"""Tiny trace multiplicities and reduced positive forms for the complete signed block."""

from collections import Counter
from math import comb, gcd, isqrt


POLYNOMIALS = {3: 0b1011, 5: 0b100101, 7: 0b10000011,
               9: (1 << 9)+17, 11: (1 << 11)+5}


def trace_counts(n, stats):
    q = 1 << n

    def mul(a, b):
        result = 0
        while b:
            if b & 1:
                result ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= POLYNOMIALS[n]
        return result

    def inverse(a):
        # Build a^(2^(n-1)-1) and square it.
        b = a
        for _ in range(n-2):
            b = mul(mul(b, b), a)
        b = mul(b, b)
        assert mul(a, b) == 1
        return b

    trace, subtrace = [], []
    for a in range(q):
        t = s = 0
        v = a
        for _ in range(n):
            s ^= mul(t, v)
            t ^= v
            v = mul(v, v)
        assert v == a and t <= 1 and s <= 1
        trace.append(t)
        subtrace.append(s)

    # Bit y holds the value of the corresponding absolute trace at y.
    inverse_trace = sum(trace[inverse(y)] << y for y in range(1, q))
    factors = [sum(trace[mul(1 << i, y)] << y for y in range(q)) for i in range(n)]
    histogram = Counter()
    zeros = 0
    for a in range(1, q):
        linear_trace = 0
        for i, values in enumerate(factors):
            if a & (1 << i):
                linear_trace ^= values
        # K(a) = sum over nonzero y of (-1)^Tr(1/y+ay).
        x = 2*(inverse_trace ^ linear_trace).bit_count()-(q-1)
        assert x % 4 == 1 and x*x < 4*q
        m = (linear_trace & ~inverse_trace).bit_count()
        assert x == 1-q+4*m
        assert m % 4 == trace[a]+2*subtrace[a]
        zeros += m % 4 == 0
        stats["one-bit errors"] += trace[a] == 0 and m % 4 != 0
        histogram[x] += 1
    assert zeros == sum(comb(n, j) for j in range(0, n+1, 4))-1
    stats["field elements"] += q-1
    stats["both zero"] += zeros
    return histogram


def forms(N):
    counts = [0, 0, 0]
    fixed = set()
    for a in range(1, isqrt(N//3)+1):
        for b in range(-a, a+1):
            c, rem = divmod(b*b+N, 4*a)
            if rem or c < a or (b < 0 and (a == c or a == -b)):
                continue
            common = gcd(a, b, c)
            counts[0] += 1
            counts[1] += common == 1
            counts[2] += common % 7 != 0
            if b == a or a == c:
                fixed.add((a, b, c))
    return counts, fixed


def compare(heights):
    stats = Counter()
    for n in heights:
        q = 1 << n
        table = trace_counts(n, stats)
        k = (n-1)//2
        cut = isqrt(4*q)
        values = {}
        for x in range(-cut, cut+1):
            if x % 4 != 1:
                continue
            N = 4*q-x*x
            pairs = [(r, N//r) for r in range(1, isqrt(N)+1) if N % r == 0]
            reduced, fixed = forms(N)
            assert fixed == {(r, r, (s+r)//4) if s >= 3*r
                             else ((r+s)//4, (s-r)//2, (r+s)//4) for r, s in pairs}
            assert reduced[0] == table[x]
            assert reduced[0] % 2 == len(pairs) % 2
            assert reduced[1] % 2 == sum(gcd(r, s) == 1 for r, s in pairs) % 2
            correction = forms(N//49)[0][0] if N % 49 == 0 else 0
            assert reduced[2] == reduced[0]-correction
            cofactor = next(r for r, s in reversed(pairs) if s % r == 0)
            prime_power = all(u == 1 or gcd(u, v) > 1 for u, v in pairs)
            assert reduced[1] % 2 == prime_power
            prime = len(pairs) == 1
            naive = (N % 7 != 0)*len(pairs) % 2
            if naive != reduced[2] % 2:
                assert N//(cofactor*cofactor) == 7
                stats["seven exceptions"] += 1
            stats["traces"] += 1
            stats["forms"] += reduced[0]
            stats["primes"] += prime
            stats["raw extras"] += bool(len(pairs) % 2 and not prime)
            stats["primitive extras"] += prime_power and not prime
            if x % 36 == 1:
                values[x] = len(pairs) % 2
                stats["negative representatives"] += x < 0
        for s in range(3, k+2):
            modulus = 9 << (s-1)
            for residue in range(1, modulus, 36):
                direct = sum(v for x, v in values.items() if x % modulus == residue)
                lifted = sum(v for x, v in table.items() if x % modulus == residue)
                assert direct % 2 == lifted % 2
                stats["whole cells"] += 1
    print("Heights, counts", heights, dict(stats))
    return stats


if __name__ == "__main__":
    result = compare((3, 5, 7))+compare((9, 11))
    for key in ("seven exceptions", "one-bit errors", "primitive extras",
                "raw extras", "negative representatives"):
        assert result[key]
