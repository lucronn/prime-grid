"""Dual characters, invariant cosets and pivot bounds for splits.md."""

from collections import Counter
from fractions import Fraction as Q

from binary_rank import BASE
from probe import HI, LO, M
from specialize import split_privacy
from splits import endpoints, translate, valuation_row, verify, witness
from structure import primes_through


def dual_character(rows, h):
    """Solve M x = 2^(h−1) 1 mod 2^h, using a minimum-valuation pivot."""
    modulus = 2**h
    equations = [(row.copy(), modulus//2) for row in rows]
    triangular = []
    while equations:
        pivots = ((v & -v, i, p) for i, (row, _) in enumerate(equations)
                  for p, v in row.items() if v % modulus)
        choice = min(pivots, default=None)
        if choice is None:
            if any(b % modulus for _, b in equations):
                return None
            break
        scale, i, column = choice
        pivot, target = equations.pop(i)
        if target % scale:
            return None
        inverse = pow(pivot[column]//scale, -1, modulus//scale)
        triangular.append((column, pivot, target, scale, inverse))
        for j, (row, value) in enumerate(equations):
            if column in row:
                multiple = row[column]//scale * inverse % (modulus//scale)
                for p, e in pivot.items():
                    row[p] = (row.get(p, 0)-multiple*e) % modulus
                equations[j] = row, (value-multiple*target) % modulus
    answer = Counter()
    for p, row, value, scale, inverse in reversed(triangular):
        residual = value-sum(e*answer[q] for q, e in row.items())
        answer[p] = residual//scale * inverse % (modulus//scale)
    assert all(sum(e*answer[q] for q, e in row.items()) % modulus == modulus//2
               for row in rows)
    return answer


def certificates():
    primes = primes_through(4096)
    counts = Counter()
    for s in (5, 6, 7, 9, 10, 11):
        d = 2**s
        for k in range(d//2+1, d, 2):
            n = k*d+1
            if any(n % p == 0 for p in BASE if p <= 23):
                continue
            fixed = [(a, n-a) for a in endpoints(s)]
            fixed_rows = [valuation_row(pair, primes) for pair in fixed]
            assert dual_character(fixed_rows, s-1) is not None
            counts["dual obstructions"] += 1
            if s > 7 or any(n % p == 0 for p in primes if p*p <= n):
                continue
            pairs = list(translate(n, s, primes)[1])
            rows = [valuation_row(pair, primes) for pair in pairs]
            assert dual_character(rows, s-1) is None
            weights = witness(rows, s-1)
            assert weights is not None
            verify(n, s, {pairs[i]: w for i, w in weights.items()}, primes)
            assert not all(split_privacy(s, n, pairs, primes))
            counts["positive reconstructions"] += 1
    print("independent split checks", dict(counts))


def coset_controls():
    total = 0
    for p in (41, 97, 113, 193, 641, 769):
        order = (p-1) & -(p-1)
        subgroup = {pow(x, (p-1)//order, p) for x in range(1, p)}
        assert len(subgroup) == order
        remaining = set(range(1, p))
        orbits = []
        while remaining:
            x = min(remaining)
            orbit = {x*u % p for u in subgroup}
            remaining -= orbit
            assert all(sum(pow(j, k, p) for j in orbit) % p == 0
                       for k in range(1, order))
            orbits.append({min(j, p-j) for j in orbit})
        minimum = p
        for mask in range(1, 2**len(orbits)-1):
            selected = set().union(*(o for i, o in enumerate(orbits) if mask >> i & 1))
            runs = sum(j-1 not in selected for j in selected)
            assert 4*runs+2 > order+1
            minimum = min(minimum, runs)
            total += 1
        print("p, order and minimum runs", p, order, minimum)
    print("proper invariant subsets", total)


def mixing_bounds():
    # The two randomizer levels. Bound log L in [27 log2, 28 log2].
    assert 2**27 < (2*M-1)*LO and 2*M*HI+1 < 2**28
    for b, target in ((32, Q(967, 1000)), (3, Q(65, 100))):
        lower = Q(b-1, b)-Q(1, 27*b)-Q(2*(b-1)*28, 2*M-1)
        assert lower > target
        print("randomizer B, lower exponent of support size", b, float(lower))
    # Elementary prime count from the central binomial coefficient.
    assert (2**27-2)*LO - 29 > 2**26
    # Shift moment coefficient with X,Y rounded down.
    assert 2*Q(9, 16)-Q(3, 10) < 1
    assert 2**4*2*12 < 6**4
    assert Q(3, 8)-Q(1, 4)+Q(3, 40) == Q(1, 5)
    assert 3*3 + 18*2 < 100
    assert 35-Q(17, 1000)*(2*M-1) < -5_000_000
    assert 34*28-Q(15, 100)*(2*M-1) < -5_000_000
    assert 1-Q(22, 7)**2/6+1 > Q(1, 3)
    assert Q(1, 18)-Q(1, 2**10) > Q(1, 20)
    # The explicit construction draws two sets at each successful randomized pivot.
    per_set = (2*M-1)//(32*28)-1
    print("minimum number of prime choices per top-level attempt", 2*per_set)


if __name__ == "__main__":
    mixing_bounds()
    certificates()
    coset_controls()
