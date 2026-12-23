"""Count distinct collision directions and verify the large-prime residual cases."""

from fractions import Fraction
from math import gcd, lcm, sqrt

from flint import fmpz

from principal_coset_grid import clean_exponent, find_relation
from principal_factor_trace import records


def direction_count(width):
    totients = list(range(width + 1))
    for prime in range(2, width + 1):
        if totients[prime] == prime:
            for multiple in range(prime, width + 1, prime):
                totients[multiple] -= totients[multiple] // prime
    return 4 * sum(totients)


def enumerate_directions(width, r):
    directions = set()
    for i in range(width + 1):
        for j in range(-width, width + 1):
            if i or j:
                directions.add(None if not i else j * pow(i, -1, r) % r)
    return directions


def small():
    for w in range(1, 31):
        r = 2 * w * w + 1
        while not fmpz(r).is_prime():
            r += 1
        directions = enumerate_directions(w, r)
        assert len(directions) == direction_count(w)
        if w < 6:
            n = sum(any((a * i + b * j) % r == 0
                        for i in range(w + 1) for j in range(-w, w + 1) if i or j)
                    for a in range(r) for b in range(r))
            assert n == 1 + len(directions) * (r - 1)
    print("Small direction and exhaustive probability checks passed")


def archive():
    w = 2048
    directions = direction_count(w)
    limit = 2*w*(w + 1)
    smooth = lcm(*range(1, w+1))
    sample = mixed = single = 0
    expected = variance = reference = 0
    for p, qs in records().items():
        scale = clean_exponent(p, smooth)
        for q in sorted(qs):
            b = (q-1) // (2*p)
            r = b // gcd(b, scale)
            if r <= limit or not fmpz(r).is_prime():
                continue
            sample += 1
            probability = (1 + directions * (r-1)) / r**2
            expected += probability
            variance += probability * (1 - probability)
            reference += 1 / r
            exponent = 2 * p * scale
            x = pow(3, exponent, q)
            y = pow(5, exponent, q)
            assert pow(x, r, q) == pow(y, r, q) == 1
            single += int(x == 1)
            pair = find_relation(p, q, w, w, scale)
            if pair:
                i, j = pair
                assert pow(x, i, q) * pow(y, j, q) % q == 1
                mixed += 1
                print("Matched p,q,r,i,j", p, q, r, i, j)
    print("Directions, eligible factors, mixed and single hits", directions, sample, mixed, single)
    print("Random-log expectations, standard deviation, single expectation", expected,
          sqrt(variance), reference)


def budget():
    seconds = Fraction("20.38619742728981")
    p = 332_268_407
    slots = 320 * 10**9 * seconds * 8 // p
    pairs = slots * slots // 4
    print("Two lists, ideal slots, pairs, union bound at 2^50",
          slots, pairs, float(Fraction(pairs, 1 << 50)))
    volume = 3 * 5 * 7 * 11 * 13
    assert volume < 2**14
    assert 14 * (2**22 - 1) < p-2
    assert 2 * p * 2**110 > 2**139
    print("Five-base guarantee exceeds 139 bits, count", 2 * p * 2**110)


if __name__ == "__main__":
    small()
    archive()
    budget()
