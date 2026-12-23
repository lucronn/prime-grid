"""Verify the deterministic parity test and the minimum support argument."""
from collections import Counter
from math import gcd, isqrt, prod

from proth_twist import factor, legendre


def jacobi(a, n):
    """Independent binary Jacobi algorithm, returning zero for nonunits."""
    answer = 1
    a %= n
    while a:
        while not a % 2:
            a //= 2
            if n % 8 in (3, 5):
                answer = -answer
        if a % 4 == n % 4 == 3:
            answer = -answer
        n, a = a, n % a
    return answer if n == 1 else 0


def sign(x, n):
    assert x % n
    return 1 if 2*(x % n) < n else -1


def direct_sign(z, n, support):
    return prod(sign(z*x, n) for x in support)


def interval(n):
    return sum(gcd(x, n) == 1 for x in range(n//6+1, n//3+1))


def permutation(n):
    unused = {i for i in range(1, n) if gcd(i, n) == 1}
    answer = 1
    while unused:
        x = unused.pop()
        y = 3*x % n
        while y != x:
            unused.remove(y)
            y = 3*y % n
            answer = -answer
    return answer


def check_candidates():
    results = Counter()
    for n in range(17, 10_000, 24):
        fac = factor(n)
        unit_count = prod((q-1)*q**(e-1) for q, e in fac.items())
        split = prod(1-legendre(-3, q) for q in fac)
        count = interval(n)
        assert 6*count == unit_count+split
        assert jacobi(3, n) == -1
        support = [x for x in range(1, (n+1)//2) if jacobi(x, n) == -1]
        symbol = direct_sign(9, n, support)
        expected = -1 if len(fac) == 1 else 1
        assert symbol == (-1)**count == permutation(n) == expected
        assert len(support)*4 == unit_count
        if len(fac) == 1:
            results["prime" if unit_count == n-1 else "proper_power"] += 1
        else:
            results["composite_nonpower"] += 1
        k = n-1
        while k % 2 == 0:
            k //= 2
        if k*k < n:
            prime = all(n % q for q in range(2, isqrt(n)+1))
            assert (symbol == -1) == prime == (pow(3, (n-1)//2, n) == n-1)
            results["proth"] += 1
        if n <= 400:
            table = [0]+[direct_sign(z, n, support) for z in range(1, n)]
            for s in range(1, n):
                symbol = jacobi(s, n)
                if not symbol:
                    continue
                response = symbol if len(fac) == 1 else 1
                for z in range(1, n):
                    assert table[s*s*z % n] == table[z]*response
                    results["ratios"] += 1
                    results["nonunit_labels"] += gcd(z, n) != 1
    return dict(results)


def check_support(p):
    factors = factor(p-1)
    g = next(a for a in range(2, p) if all(pow(a, (p-1)//q, p) != 1 for q in factors))
    length = (p-1)//2
    power = length & -length
    shifts = []
    for index in range(length):
        # All labels g^i see the sign change after the multiplier g².
        mask = sum(1 << i for i in range(length)
                   if sign(pow(g, i+index+2, p), p) != sign(pow(g, i+index, p), p))
        shifts.append(mask)
    target = (1 << length)-1
    successes = 0
    lowest = length
    # Gray-code enumeration of every subset, including both possible projections.
    seen = 0
    vector = 0
    for t in range(1, 1 << length):
        index = (t & -t).bit_length()-1
        vector ^= shifts[index]
        if vector != target:
            continue
        chosen = t ^ (t >> 1)
        lowest = min(lowest, chosen.bit_count())
        successes += 1
        data = [sum((chosen >> i) & 1 for i in range(j, length, power)) % 2
                for j in range(power)]
        assert all(data[j] == (j % 2)^data[0] for j in range(power))
        assert chosen.bit_count() >= power//2
        seen |= 1 << data[0]
    assert successes and seen == 3
    return p, 1 << length, successes, lowest, power//2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    print(check_candidates())
    print("prime, subsets, exact, minimum, guaranteed minimum")
    for p in (5, 13, 17, 29, 37, 41):
        print(check_support(p))
