"""Global and local cubic labels, including complete ternary and direct CRT checks."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, prod

from binomial_bounds import UPPER
from cubic_short_check import SPLIT, labels
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import HI
from structure import primes_through


def ternary():
    counts = Counter()
    constant = (True, True, True)
    short_constant = constant[0] if constant[0] == constant[1] else constant[2]
    strict_constant = sum(constant) == 2
    for t in range(1, 5):
        vectors = list(product(range(3), repeat=t))
        local = []
        for a in vectors:
            for b in vectors:
                bits = [all((y+j*x) % 3 for x, y in zip(a, b)) for j in range(3)]
                local.append(all(a) and sum(bits) == 2)
        assert sum(local) == 3*2**t
        for weights in vectors[1:]:
            codes = [sum(x*y for x, y in zip(weights, v)) % 3 for v in vectors]
            assert Counter(codes) == {i: 3**(t-1) for i in range(3)}
            both = sum(all(v) and x != 0 for v, x in zip(vectors, codes))
            support = sum(w != 0 for w in weights)
            assert 3*both == 2**(t-support+1)*(2**support-(-1)**support)
            joint = Counter()
            for u, v in product(codes, repeat=2):
                bits = [bool(v), bool((v+u) % 3), bool((v+2*u) % 3)]
                accepted = u != 0 and sum(bits) == 2
                assert accepted == (u != 0)
                joint[u, v] += 1
            assert len(joint) == 9 and set(joint.values()) == {3**(2*t-2)}
            counts["weights"] += 1
            counts["pairs"] += len(local)
            counts["local passes"] += sum(local)
            counts["global passes"] += len(local)*2//3
            counts["constant early passes"] += len(local)*short_constant
            counts["constant strict passes"] += len(local)*strict_constant
    print("uniform ternary", dict(counts))


def crt(a, p, b, q):
    return a+p*((b-a)*pow(p, -1, q) % q)


def direct():
    counts = Counter()
    codes = {p: labels(p) for p in SPLIT}
    roots = {}
    for p, row in codes.items():
        cubes = {x**3 % p for x in range(p)}
        assert [v > 0 for v in row] == [x not in cubes for x in range(p)]
        roots[p] = [x for x in range(p) if (x*x+x+1) % p == 0]
        assert len(roots[p]) == 2
        counts["prime residues"] += p
        counts["prime units"] += p-1
        # Every lift has identical local code and exponent three kills that code.
        counts["cube residues"] += p**3
        counts["cube nonunits"] += p*p
        counts["cube local only"] += p*p*sum(x > 0 for x in row)
        assert all(3*x % 3 == 0 for x in row[1:])
        if p <= 31:
            actual = sum(pow(x, (p-1)//3, p) not in (0, 1) for x in range(p**3))
            assert actual == p*p*sum(x > 0 for x in row)
            counts["literal cube residues"] += p**3
    hist = Counter()
    for p, q in combinations(SPLIT, 2):
        n = p*q
        orientations = [crt(x, p, y, q) for x, y in product(roots[p], roots[q])]
        assert all((r*r+r+1) % n == 0 for r in orientations)
        for x, y in combinations(orientations, 2):
            factor = gcd(n, x-y)
            if (x+y+1) % n == 0:
                assert factor == 1
                counts["opposite roots"] += 1
            else:
                assert factor in (p, q)
                counts["factor from roots"] += 1
        phi = (p-1)*(q-1)
        for sign in (1, -1):
            current = Counter()
            for c in range(n):
                u = codes[p][c % p]
                v = codes[q][c % q]
                if u < 0 or v < 0:
                    current["nonunit"] += 1
                else:
                    current[u*v != 0, (u+sign*v) % 3 != 0] += 1
            assert current["nonunit"] == n-phi
            assert [current[key] for key in product((False, True), repeat=2)] == [
                phi//9*m for m in (1, 4, 2, 2)]
            hist.update(current)
    print("roots and prime powers", dict(counts))
    print("two orientations (local, global)", dict(hist))


def rational_progressions():
    cells = defaultdict(dict)
    for p in primes_through(65535):
        if p % 24 != 7 or p <= 7:
            continue
        bits = tuple(int(pow(a, (p-1)//3, p) != 1) for a in (2, 5, 7))
        cells[p % 840].setdefault(bits, p)
    diverse = max(cells, key=lambda r: len(cells[r]))
    assert len(cells[diverse]) == 8
    print("progression cells, complete, example", len(cells),
          sum(len(v) == 8 for v in cells.values()), diverse, sorted(cells[diverse].items()))


def shifts():
    primes = [p for p in primes_through(127) if p > 20][:21]
    assert len(primes) == 21 and pow(2, N_BITS, 9) == 5
    offset = 0
    period = 1
    for i, p in enumerate(primes):
        offset = crt(offset, period, -pow(2, -N_BITS, p)-i, p)
        period *= p
    assert period == prod(primes) and period < 2**147
    for t in range(22):
        u = offset+t*period
        if all((1+(u+i)*pow(2, N_BITS, p*p)) % (p*p) for i, p in enumerate(primes)):
            break
    else:
        raise AssertionError("all 22 shifts forbidden")
    for i, p in enumerate(primes):
        for j in range(21):
            residue = (1+(u+j)*pow(2, N_BITS, p*p)) % (p*p)
            assert residue and (residue % p == 0) == (i == j)
    assert (BOUND+u+20).bit_length() <= 154
    print("CRT tag", u, "period bits, t, max base bits", period.bit_length(), t,
          (BOUND+u+20).bit_length())
    exceptional = set()
    for shift in range(29):
        for odd in range(1, 647, 2):
            k = (odd**3 << shift)-1
            if k > BOUND:
                break
            if k % 3 == 1:
                exceptional.add(k)
    assert 647**3 > BOUND+1
    print("raw k+1 exceptions, pooled upper scenario",
          len(exceptional), float(len(exceptional)*UPPER))


def nonunits():
    # All distinct factors are 1 mod 6 when a global orientation exists.
    number = SUPPLY*(N_BITS+28)//28
    assert BOUND+6*number < BOUND*2**21
    reciprocal_sum = Q(1, BOUND)+21*HI/6
    assert 21*reciprocal_sum < 52
    print("uniform expected total affected by 21 raw bases, upper", float(21*reciprocal_sum))


if __name__ == "__main__":
    ternary()
    direct()
    rational_progressions()
    shifts()
    nonunits()
