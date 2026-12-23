"""Tiny direct controls for the parity of restricted triangular queries."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod

from structure import primes_through


def square(n):
    return isqrt(n)**2 == n


def tables(limit):
    primes = primes_through(isqrt(limit))
    prime = bytearray([1]) * (limit + 1)
    prime[:2] = bytes(2)
    for p in primes:
        prime[p*p::p] = bytes((limit - p*p)//p + 1)
    markers = []
    for d in (4, 12):
        bits = bytearray(limit + 1)
        for v in range(1, isqrt(limit//d) + 1, 2):
            shift = d*v*v
            for x in range(1, isqrt(limit - shift) + 1, 2):
                bits[shift + x*x] ^= 1
        markers.append(bits)
    assert markers[0][13::24] == markers[1][13::24]
    return prime, markers[0]


def factorizations(limit):
    data = [Counter() for _ in range(limit + 1)]
    for p in primes_through(limit):
        power = p
        while power <= limit:
            for n in range(power, limit + 1, power):
                data[n][p] += 1
            power *= p
    return data


def protected(wheel):
    return all(any(pow(-3*p, (q-1)//2, q) == q-1 for q in wheel)
               for p in wheel if p % 24 == 13)


def wheels(factors):
    primes = [p for p in factors if p != 2]
    for size in range(len(primes) + 1):
        for wheel in combinations(primes, size):
            if protected(wheel):
                yield wheel


def sign_class(u, modulus):
    return min(u % modulus, -u % modulus)


def support(marks, modulus):
    counts = Counter(sign_class(u, modulus) for u in marks)
    return {r for r in counts if counts[r] % 2}


def raw8(B, factors):
    if B % 2 == 0:
        return {1, 3} if B % 8 == 4 and square(B//4) else set()
    if square(B):
        return {sign_class(isqrt(B), 8)}
    tau = prod(e+1 for e in factors.values())
    return {1, 3} if B % 8 in (5, 7) and (tau//2) % 2 else set()


def raw16(s, factors):
    answer = {sign_class(s, 16)}
    for classes, d in (((7, 13), 48), ((5, 7), 24)):
        parity = sum((e+1)//2 for p, e in factors.items() if p % 24 in classes) % 2
        direct = sum(square(s*s - d*z*z) for z in range(1, isqrt(s*s//d)+1, 2))
        assert parity == direct % 2, (s, d, direct, parity)
        if parity:
            answer ^= {r for r in (1, 3, 5, 7)
                       if d == 24 or sign_class(r, 8) != sign_class(s, 8)}
    return answer


def slopes(limit):
    eligible = set()
    for p in primes_through(limit):
        if p % 3 != 1:
            continue
        roots = [b for b in range(1, isqrt(p//3)+1) if square(p-3*b*b)]
        assert len(roots) == 1
        if roots[0] % 3:
            eligible.add(p)
    return eligible


def progression(factors, wheel, eligible):
    # The empty divisor contributes no positive pair.
    count = 1
    for p, e in factors.items():
        if p in wheel:
            count *= (p in eligible and e % 3 != 0)
        elif p in eligible:
            count *= 1 + e - e//3
    return (count - (not wheel)) % 2


def positions(B):
    return range(1, isqrt((16*B-1)//3)+1, 2)


def general(data, marker):
    stats = Counter()
    for B in range(1, 4097, 3):
        marks = [u for u in positions(B) if marker[16*B-3*u*u]]
        for wheel in wheels(data[B]):
            expected = set()
            for d in (prod(subset) for k in range(len(wheel)+1)
                      for subset in combinations(wheel, k)):
                if B % (d*d) == 0:
                    reduced = B//(d*d)
                    expected ^= {sign_class(d*r, 8) for r in raw8(reduced, data[reduced])}
            selected = [u for u in marks if gcd(u, prod(wheel)) == 1]
            assert support(selected, 8) == expected, (B, wheel, expected)
            if len(wheel) >= 2:
                assert not expected
                stats["multi"] += 1
                stats["partner"] += any(p % 24 == 13 for p in wheel)
            stats["wheels"] += 1
        stats["B"] += 1
        stats["positions"] += len(positions(B))
    print("general", dict(stats))


def centers(limit, data, prime, marker):
    eligible = slopes(limit)
    stats = [Counter(), Counter()]
    masks = {}
    examples = {}
    previous = {}
    for s in range(1, limit+1, 2):
        if s % 3 == 0:
            continue
        counts = stats[int(s > 105)]
        counts["s"] += 1
        counts["positions"] += len(positions(s*s))
        marks = [u for u in positions(s*s) if marker[16*s*s-3*u*u]]
        masks[s] = raw16(s, data[s])
        assert masks[s] == support(marks, 16)
        tested = list(wheels(data[s]))
        if len(data[s]) == 1 and not protected(tuple(data[s])):
            tested.append(tuple(data[s]))
        for wheel in tested:
            expected = set()
            for k in range(len(wheel)+1):
                for subset in combinations(wheel, k):
                    d = prod(subset)
                    expected ^= {sign_class(d*r, 16) for r in masks[s//d]}
            if wheel == (13,) and len(data[s]) == 1:
                expected ^= {sign_class(s, 16)}
                counts["correction"] += 1
            if len(wheel) >= 2:
                assert not expected
                counts["multi"] += 1
            W = prod(wheel)
            selected = [u for u in marks if gcd(u, W) == 1]
            assert support(selected, 16) == expected, (s, wheel, expected)
            thirds = [u for u in selected if u % 3 == 0]
            assert len(thirds) % 2 == progression(data[s], wheel, eligible), (s, wheel)
            counts["wheels"] += 1
            if len(wheel) != len(data[s]):
                continue
            counts["primitive"] += 1
            counts["odd"] += len(thirds) % 2
            counts["third_marks"] += len(thirds)
            for u in thirds:
                N = 16*s*s - 3*u*u
                if not prime[N]:
                    counts["composite"] += 1
                    examples.setdefault("composite", (s, u, N, len(thirds)))
                    if len(thirds) % 2:
                        examples.setdefault("composite in odd", (s, u, N, len(thirds)))
            if not prime[s]:
                continue
            signature = (s % 96, tuple(sorted(expected)), len(thirds) % 2)
            children = (sorted(support(selected, 32)), sum(u <= s for u in selected) % 2)
            if s > 105:
                first, earlier = previous.setdefault(signature, (s, children))
                for j, name in enumerate(("mod32", "cut")):
                    if earlier[j] != children[j]:
                        examples.setdefault(name, (signature, first, earlier[j], s, children[j]))
            if s in (5, 101):
                examples[s] = (signature, children)
    for name, counts in zip(("exploration", "fresh"), stats):
        print(name, dict(counts))
    print("examples (s, u, N, third marks) or (signature, example data)", examples)


if __name__ == "__main__":
    limit = 343
    prime, marker = tables(16*limit*limit)
    data = factorizations(4096)
    general(data, marker)
    centers(limit, data, prime, marker)
