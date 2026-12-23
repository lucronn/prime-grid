"""Exact controls and pricing for the centered cubic trace certificate."""

from collections import Counter
from fractions import Fraction as F
from math import isqrt

from quadratic_line_radius_strip_cubic_proof import constant, log_bounds, replay, ring_power
from structure import primes_through


def sum_trace(a, K, N):
    """Use V_1 = -13/7 and omit the unused neighbor at the last odd digit."""
    # Use the small exact quotient for -13/7 in any unit class at seven.
    multiplier = 13*pow(N, -1, 7) % 7
    left = (multiplier*N-13)//7
    if K > 1:
        right = (left*left-2) % N
        for bit in bin(K)[3:-1]:
            middle = (7*(left+right)**2-2) % N
            if bit == "0":
                left, right = (left*left-2) % N, middle
            else:
                left, right = middle, (right*right-2) % N
        left = (7*(left+right)**2-2) % N
    for _ in range(2):
        left = (left*left-2) % N
    for _ in range(a-1):
        left = left*((left*left-3) % N) % N
    return left


def difference_replay(N):
    """Use V_1 = 13/7 and a binary index with no final tripling chain."""
    index = (N-1)//12
    multiplier = -13*pow(N, -1, 7) % 7
    value = (multiplier*N+13)//7
    if index > 1:
        pair = [value, (value**2-2) % N]
        for position in reversed(range(1, index.bit_length()-1)):
            side = (index >> position) & 1
            middle = (2-7*(pair[1]-pair[0])**2) % N
            pair[side] = (pair[side]**2-2) % N
            pair[1-side] = middle
        value = (2-7*(pair[1]-pair[0])**2) % N
    return (((value**2-2) % N)**2-2) % N


def clear_gap(t, c):
    if c == 0:
        return True
    delta = t*t-c
    if delta < 0:
        return True
    if delta == 0:
        return False
    witness = 1 << ((delta.bit_length()+1)//2)
    for _ in range(29):
        smaller = (witness+delta//witness)//2
        if smaller >= witness:
            break
        witness = smaller
    assert witness == isqrt(delta)
    square = witness*witness
    return square < delta < square+2*witness+1


def controls():
    primes = primes_through(isqrt(3**18))
    counts = Counter()
    examples = {}
    for a in range(1, 7):
        D = 3**a
        for i, N in enumerate(range(constant(D, 7), D**3, 56*D)):
            K = (N-1)//(4*D)
            assert N == 1+4*D*K and N % 7 == 2 and N % 8 == 5
            assert K % 2 == (N-1)//12 % 2 == 1
            result = sum_trace(a, K, N)
            assert result == difference_replay(N) == replay(a, K, N)
            if a <= 4 or i % 257 == 0:
                u, v = ring_power(N)
                assert result == (2*u-v) % N
                counts["ring"] += 1
            prime = True
            for p in primes:
                if p*p > N:
                    break
                if N % p == 0:
                    prime = False
                    break
            c, t = divmod(K+D//2, D)
            t -= D//2
            assert 2*abs(t) < D and K == c*D+t and c >= 0
            delta = t*t-c
            assert delta % 2 and (t != 0 or delta < 0)
            passed = result == N-1
            assert prime == (passed and clear_gap(t, c))
            counts["inputs"] += 1
            counts["target band"] += int(D**3 <= 6*N < 2*D**3)
            counts["primes"] += prime
            counts["extra-three primes"] += prime and K % 3 == 0
            counts["zero remainder"] += t == 0
            counts["negative gap"] += delta < 0
            counts["lower edge"] += 2*t == 1-D
            counts["upper edge"] += 2*t == D-1
            if prime and c == 0:
                counts["zero quotient prime"] += 1
                examples.setdefault("zero quotient", (a, N))
            counts["trace-only composite"] += passed and not prime
    assert all(counts[name] for name in ("zero quotient prime", "zero remainder",
               "extra-three primes", "negative gap", "lower edge", "upper edge"))
    print("Trace controls", dict(counts))
    print("Counterexamples (a, N)", examples)


def planted():
    # Challenge the trace gate with known composite labels of both signs.
    assert not clear_gap(1, 1)
    counts = Counter()
    examples = {}
    tested, passed = set(), set()
    for sign in (-1, 1):
        for a in range(2, 19):
            D = 3**a
            for u in range(1, isqrt(D//12)+2, 2):
                N = (2*D*u+sign)*(6*D*u+sign)
                if N >= D**3 or N % 7 != 2:
                    continue
                counts["inputs"] += 1
                tested.add(N)
                K = (N-1)//(4*D)
                c, t = divmod(K+D//2, D)
                t -= D//2
                assert N % 8 == 5 and (t, c) == (2*sign*u, 3*u*u)
                assert not clear_gap(t, c)
                result = sum_trace(a, K, N)
                assert result == difference_replay(N)
                if result == N-1:
                    passed.add(N)
                    x, y = ring_power(N)
                    assert (2*x-y) % N == result == replay(a, K, N)
                    assert clear_gap(t-sign*D, c+sign)
                    counts["trace passes", sign] += 1
                    if D**3 <= 6*N < 2*D**3:
                        counts["band passes", sign] += 1
                        examples.setdefault(sign, (a, N))
    assert len(examples) == 2
    print("Planted controls, distinct labels and passes", dict(counts), len(tested), len(passed))
    print("Band counterexamples by sign", examples)


def prices():
    a, power = 69_863_443, 209_590_328
    b, full = 221_461_872, 332_192_807
    l2, u2 = log_bounds(F(2))
    l3, u3 = log_bounds(F(3))
    _, u54 = log_bounds(F(5, 4))
    assert 3*a == power+1 and power*l3-u2 > 99_999_999*(3*u2+u54)
    assert (b+1)*u2 < (power-a)*l3 < (power-a)*u3 < (b+2)*l2
    assert (full+1)*u2 < (power-1)*l3 < (power-1)*u3 < (full+2)*l2
    assert a*u3 < 110_730_938*l2
    assert 2*a*u3 < (221_461_873+2)*l2
    assert 2**27 > 110_730_938
    paths = {
        "sum": (2*b+a-1, a-1, 4*b+a-3),
        "reverse": (a+b+1, a+b-2, a+2*b),
        "difference": (2*full, 0, 4*full-2),
    }
    print("Squares, products, linear passes", paths)
    for ratio in (1, F(3, 2), 2):
        seconds = {name: (s+ratio*m)*F(".0066899224")
                   for name, (s, m, _) in paths.items()}
        print("M/S, path days", ratio, {k: round(float(v/86400), 6)
                                       for k, v in seconds.items()})
        for mode in ("reverse", "difference"):
            total = seconds["sum"]+seconds[mode]
            free = 290*86400-total-F(2047*4096, 1000)
            assert free > 0
            print(mode, "two paths in days, seconds per reply and interval",
                  round(float(total/86400), 6), free//23, free//2059)


if __name__ == "__main__":
    controls()
    planted()
    prices()
