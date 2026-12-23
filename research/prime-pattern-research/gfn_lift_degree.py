"""Joint comparison-prime support and minimum queries for rotated binomials."""

from collections import Counter
from functools import cache
from math import lcm

from gfn_rotated_signs import leaves
from prime_prefix_character import binary_rank, legendre_bit
from structure import strong_prime_check


def powers(low, high):
    while low <= high:
        yield low
        low *= 2


@cache
def vector(index, size):
    return sum(1 << ((leaf-1)//2) for leaf in leaves(index, size))


def transformed(t, a, n, k):
    """Measure failure of invariance on the cosets modulo Ak, up to inversion."""
    size = a*n
    moved = t*pow(1+a, k, size) % size
    return vector(t, size) ^ vector(moved, size)


def reduced(t, b, a):
    if t % 2 or b % 2:
        return 1 << ((t-1)*a+b)
    return reduced(t//2, b//2, a) ^ reduced(t//2, (b+a)//2, a)


def onset(a, n, k):
    return (n+a)//(a+1) if k == 1 else max(1, n//(a*k))


def minimum(a, n, k, d):
    if d < onset(a, n, k):
        return None
    width = 1 << (d.bit_length()-1)
    return max(1, (n//k)//width)


def panel(a, n, k, counts):
    size = a*n
    differences = [transformed(t, a, n, k) for t in range(1, size//2, 2)]
    assert binary_rank(differences) == a*(n-k)//4
    counts["panels"] += 1
    counts["leaf differences"] += len(differences)
    threshold = onset(a, n, k)
    columns = []
    for t in range(1, threshold+1):
        for b in range(a):
            if t % 2 or b % 2:
                columns.append(transformed(t+b*n, a, n, k))
        rank = binary_rank(columns)
        assert (rank < len(columns)) == (t == threshold)
        counts["degree prefixes"] += 1
    counts["first deficiency"] += len(columns)-rank

    rotations = []
    indices = set()
    for t in powers(1, n//a):
        period = n//t
        stride = period//a
        rotations.extend(transformed(t+b*n, a, n, k) for b in range(a))
        indices.update(range(stride, period+1, stride))
        assert binary_rank(rotations) == sum(i > k for i in indices)
        counts["dyadic menus"] += 1

    if k > 1:
        c = n//k
        for width in powers(threshold, c):
            number = minimum(a, n, k, width)
            assert number == c//width <= a
            combined = 0
            for b in range(0, a, a//number):
                combined ^= vector(width+b*n, size)
            assert combined == vector(c, size)
            assert transformed(c, a, n, k) == 0
            counts["compressed products"] += 1


def exhaustive(a, n, k, counts):
    entries = []
    for d in range(1, min(18//a, n//2)+1):
        entries.extend((transformed(d+b*n, a, n, k), reduced(d, b, a)) for b in range(a))
        formal = observation = previous = 0
        best = len(entries)+1
        for i in range(1, 1 << len(entries)):
            chosen = i ^ (i >> 1)
            value, mask = entries[(chosen ^ previous).bit_length()-1]
            observation ^= value
            formal ^= mask
            if formal and not observation:
                best = min(best, chosen.bit_count())
            previous = chosen
        measured = None if best > len(entries) else best
        assert measured == minimum(a, n, k, d)
        counts["brute menus"] += 1
        counts["impossible"] += measured is None
        counts["subsets"] += (1 << len(entries))-1


def ranks():
    counts = Counter()
    for a in powers(4, 64):
        for n in powers(a, 512):
            for k in powers(1, n):
                panel(a, n, k, counts)
                if k > 1 and a <= 16 and n <= 32:
                    exhaustive(a, n, k, counts)
            vector.cache_clear()
    print("Rank and subset checks", dict(counts))


def comparison():
    modulus = lcm(64, 3, 5, 7)
    first = next(i for i in range(33, modulus, 64)
                 if i % 3 == i % 5 == 2 and i % 7 == 1)
    counts = Counter()
    failures = tested = kept = 0
    for p in range(first, 1 << 30, modulus):
        if not strong_prime_check(p) or pow(3, (p-1)//7, p) == 1:
            continue
        x = pow(3, (p-1)//32, p)
        assert pow(x, 16, p) == p-1
        signs = [None]+[legendre_bit(1-pow(x, t, p), p) for t in range(1, 32)]
        word = tuple(signs[i] for i in range(1, 16, 2))
        folds = []
        for e in (1, 3):
            for i in (0, 1):
                r = e+8*i
                assert signs[2*r] == signs[r] ^ signs[r+16]
                folds.append(signs[2*r])
        for t in range(1, 32):
            u = t
            while u % 2 == 0:
                u //= 2
            width = t//u
            result = corrected = 0
            for i in range(width):
                index = u+i*(32//width)
                result ^= signs[min(index, 32-index)]
                corrected ^= int(index > 16)
            assert result ^ corrected == signs[t]
            failures += result != signs[t]
            tested += 1
        counts[tuple(folds), word] += 1
        kept += 1
        if kept == 4096:
            break
    classes = Counter(f for f, _ in counts)
    print("Progression, step, last prime, retained", first, modulus, p, kept)
    print("Words, fold classes, completions, multiplicities, signs, bad inversions",
          len(counts), len(classes), set(classes.values()), min(counts.values()),
          max(counts.values()), tested, failures)
    assert kept == 4096 and len(counts) == len({w for _, w in counts}) == 256
    assert len(classes) == 16 and set(classes.values()) == {16}
    assert failures


if __name__ == "__main__":
    ranks()
    comparison()
