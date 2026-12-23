"""Degree and orbit checks for the shifted cubic relation, on small prime inputs."""
from collections import Counter
from math import gcd

from flint import ctx, fmpz
from grid_record_minus import trace
from grid_record_neighbor import SHIFTED_P, SHIFTED_S


def raw_substitution(p, s, a):
    d = 1 << p
    coefficient = a*a << (s-p)
    n = coefficient*d*(d-1)**2-1
    residue = (coefficient*d*d*(d*d-1)**2-1) % n
    assert 0 < residue == d*(d+1)**2-1 < n
    return n


def admissible(n):
    # These controls are small primes, so a table of nonzero squares suffices.
    squares = {x*x % n for x in range(1, (n+1)//2)}
    for u in range(n):
        if (u-2) % n in squares and (u+2) % n not in squares and (u+2) % n:
            yield u


def bridge(a, d, n):
    j = int(trace(a, 2*d, n))
    e = int(trace(a, d*d, n))
    return (a*a+j*j+e*e-a*j*e-4) % n == 0


def optimal(a, order, n):
    h = (order+1)//2
    return trace(a, h, n) == trace(a, h-1, n)


def exhaustive(p, s, a):
    n = raw_substitution(p, s, a)
    assert fmpz(n).is_prime()
    d = 1 << p
    m = d-1
    starts, checkpoints = set(), Counter()
    for u in admissible(n):
        v = int(trace(u, a*a, n))
        starts.add(v)
        checkpoint = -int(trace(v, 1 << (s-1), n)) % n
        checkpoints[checkpoint] += 1
    assert len(starts) == m*m << (s-2)
    assert len(checkpoints) == (m*m+1)//2
    assert sum(checkpoints.values()) == (n+1)//4
    exceptional = sum(count for t, count in checkpoints.items() if trace(t, m, n) == 2)
    assert exceptional*m == (n+1)//4
    for t in range(n):
        assert (t in checkpoints) == optimal(t, m*m, n)
        assert (t in starts) == (trace(t, m*m << (s-2), n) == 0)
    assert all(bridge(t, d, n) for t in checkpoints)
    assert not bridge(-2, d, n)
    print("Prime, input traces, starts, checkpoints, exceptional seeds",
          n, sum(checkpoints.values()), len(starts), len(checkpoints), exceptional)


def composite_power_control():
    # P = 2^11 - 1 = 23*89. Construct every order in its square subgroup.
    p, s = 11, 21
    m = (1 << p)-1
    n = raw_substitution(p, s, 1)
    assert m == 23*89 and fmpz(n).is_prime()
    for u in range(3, 100):
        if fmpz(u-2).jacobi(n) == 1 and fmpz(u+2).jacobi(n) == -1:
            t = -int(trace(u, 1 << (s-1), n)) % n
            if all(trace(t, m*m//q, n) != 2 for q in (23, 89)):
                break
    else:
        raise AssertionError("Expected a generator")
    assert trace(t, m*m, n) == 2
    periods = []
    for i in range(3):
        for j in range(3):
            order = 23**i*89**j
            if order == 1:
                continue
            start = int(trace(t, m*m//order, n))
            expected = p*order//gcd(order, m)
            current = start
            for length in range(1, expected+1):
                current = (current*current-2) % n
                if current == start:
                    break
            assert current == start and length == expected
            periods.append((order, length))
    print("Nontrivial orders and periods", sorted(periods))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    exhaustive(3, 5, 1)
    exhaustive(3, 5, 5)
    exhaustive(5, 7, 1)
    composite_power_control()
    p = SHIFTED_P
    assert fmpz(p).is_prime() and SHIFTED_S-p == 498048
    print("Minimum orbit outside the exceptional subgroup", p*(2*p+1))
    print("Depth bounds at checkpoint and after startup", 2*p-1, SHIFTED_S+2*p-2)
