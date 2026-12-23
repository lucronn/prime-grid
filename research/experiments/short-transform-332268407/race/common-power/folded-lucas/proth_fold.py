"""A compressed product of centered signs over intervals, tested on whole prime fields."""
from collections import Counter
from math import isqrt

from proth_walk import reference
from proth_unit import direct_sign

DIVISORS = (4, 6, 8, 12, 16, 24)


def prefix(count, a, modulus):
    """Parity of sum(floor(a*x/modulus), 1<=x<=count), coprime a and modulus."""
    result = 0
    while count:
        whole, a = divmod(a, modulus)
        result ^= whole & ((count*(count+1)) >> 1)
        if not a:
            break
        height = count*a//modulus
        result ^= count & height
        count, a, modulus = height, modulus, a
    return result & 1


def inversions(a, modulus):
    """Inversions of the multiplication permutation on 1..modulus-1."""
    if a == 1:
        return 0
    previous = inversions(modulus % a, a)
    return ((a-1)*(modulus-1)*(a+modulus-1)-4*modulus*previous)//(4*a)


def small():
    counts = inv = 0
    for p in (5, 7, 13, 17, 41, 97):
        for z in range(1, p):
            for size in range(p):
                assert (-1)**prefix(size, 2*z, p) == direct_sign(z, p, range(1, size+1))
                counts += 1
            perm = [j*z % p for j in range(1, p)]
            naive = sum(a > b for i, a in enumerate(perm) for b in perm[i+1:])
            assert naive == inversions(z, p) == inversions(pow(z, -1, p), p)
            inv += 1
    return counts, inv


def best_alignment(p):
    assert p % 24 == 17 and all(p % d for d in range(2, isqrt(p)+1))
    tables = [Counter(), Counter()]
    seen = [Counter(), Counter()]
    for z in range(1, p):
        # The parity of the whole half-interval supplies the first coset bit.
        side = prefix(p//2, 2*z, p)
        bits = sum(prefix(p//d, 2*z, p) << i for i, d in enumerate(DIVISORS))
        inv = inversions(z, p)
        assert side == (inv & 1)
        address = bits + (((inv >> 1) & 3) << len(DIVISORS))
        tables[side][address] += reference(p, 1, z)
        seen[side][address] += 1
    half = (p-1)//2
    for index in range(2):
        assert sum(seen[index].values()) == half and sum(tables[index].values()) == 0
    scores = []
    for width in (6, 8):
        results = []
        for table in tables:
            reduced = Counter()
            for key, bias in table.items():
                reduced[key % (1 << width)] += bias
            results.append((half+sum(map(abs, reduced.values())))//2)
        scores.append(results)
    return half, scores


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    print("prefix and inversion checks", small())
    for p in (45569, 80897, 120833, 176129):
        size, scores = best_alignment(p)
        print(p, size, scores, [round(100*max(row)/size, 4) for row in scores])
