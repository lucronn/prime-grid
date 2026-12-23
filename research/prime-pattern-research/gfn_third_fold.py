"""Parity vectors of coprime residue classes on reduced generalized Fermat inputs."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd, prod

from flint import fmpz, fmpz_poly, nmod_poly


def residue_word(d, target, length):
    modulus = 2*length
    end = target*pow(d, -1, modulus) % modulus
    result = 0
    for j in range(1, end+1):
        result ^= 1 << (j*d % length)
    return result


def support_word(nodes, words, modulus):
    divisors = [1]
    for q in nodes:
        divisors += [q*d % modulus for d in divisors]
    total = 0
    for d in divisors:
        total ^= words[d]
    return total


def predicted(nus, deltas, vector, full):
    if len(nus) > 2:
        return 0
    a, b = nus
    x, y = deltas
    return ((a*y ^ b*x)*vector) ^ ((a*b)*full)


def six_classes(j):
    length = 6*j
    modulus = 2*length
    target = 1+4*j
    full = (1 << length)-1
    indices = (0, 1, 3, 4, 6, 7, 9, 10)
    group = [1+i*j for i in indices]
    words = {d: residue_word(d, target, length) for d in group}
    for i in indices[:4]:
        assert words[1+i*j] ^ words[1+(i+6)*j] == full
    vector = full
    for i in indices[:4]:
        vector ^= words[1+i*j]
    assert vector & 2
    prime = words[1] ^ words[target]
    assert prime == (1 << (4*j+1))-2
    totals = Counter()
    for number in (2, 3):
        for classes in combinations_with_replacement(indices, number):
            nodes = [1+i*j for i in classes]
            value = support_word(nodes, words, modulus)
            expected = predicted([i % 2 for i in classes], [i % 3 for i in classes], vector, full)
            assert value == expected
            for multiplicities in product(range(1, 5), repeat=number):
                if prod(d**e for d, e in zip(nodes, multiplicities, strict=True)) % modulus != target:
                    continue
                exception = number == 2 and any(i % 2 and not e % 2
                                                 for i, e in zip(classes, multiplicities, strict=True))
                assert bool(value & 2) == exception
                assert value in (0, vector, full ^ vector)
                totals["formal"] += 1
                totals["exceptions"] += exception
    # All sets of distinct support classes. Keep all attainable powers of each class.
    reachable = [({1}, ())]
    for q in group:
        reachable += [({r*pow(q, e, modulus) % modulus for r in residues for e in range(1, 5)},
                       nodes+(q,)) for residues, nodes in reachable]
    for residues, nodes in reachable:
        if len(nodes) >= 3:
            assert support_word(nodes, words, modulus) == 0
        totals["distinct_target"] += target in residues
    assert support_word([1+7*j, 1+9*j], words, modulus) == full ^ vector
    assert support_word([1+9*j, 1+10*j], words, modulus) == vector
    print("J, exceptional mask weight, checks", j, vector.bit_count(), dict(totals))
    return vector


def weighted_check(j, h, lift, values):
    """Evaluate actual first differences at the identity for short supports."""
    directions = []
    for z, delta in product(range(2*h), (0, 1)):
        quotient = (lift(z, delta)-1)//j
        weight = (quotient & -quotient) if quotient % (2*h) else 2*h
        directions.append((z, delta, weight))
    checked = 0
    for size in ((2, 3) if h <= 8 else (2,)):
        for support in combinations_with_replacement(directions, size):
            total = sum(w for _, _, w in support)
            if total <= h or any(delta and total-w < h for _, delta, w in support):
                continue
            points = [(0, 0)]
            for z, delta, _ in support:
                points += [((i+z) % (2*h), bit ^ delta) for i, bit in points]
            word = 0
            for i, bit in points:
                word ^= values[bit][i]
            assert word == 0
            checked += 1
    return checked


def difference_test(j, h):
    # CRT coordinates: dyadic order 2h and binary orientation modulo three.
    length = 3*j*h
    modulus = 2*length

    def lift(u, v):
        dyadic = pow(1+j, u, 2*j*h)
        return next(d for d in range(dyadic, modulus, 2*j*h) if d % 3 == 1+v)

    target = lift(0, 1)
    values = [[residue_word(lift(u, v), target, length) for u in range(2*h)]
              for v in range(2)]
    full = (1 << length)-1
    for row in values:
        assert all(row[i] ^ row[i+h] == full for i in range(h))

    def advance(row):
        return [a ^ b for a, b in zip(row, row[1:]+row[:1], strict=True)]

    # Two differences in the second direction always vanish. For zero
    # or one, take the remaining difference steps in the first direction.
    mixed = [a ^ b for a, b in zip(*values, strict=True)]
    for _ in range(h-1):
        mixed = advance(mixed)
    assert len(set(mixed)) == 1 and not any(advance(mixed))
    if h > 1:
        patterned = 0
        for c in range(length):
            a = c if c % 2 else target-c
            bit = (1+a//(3*j)+a*(1+j)//(3*j)) % 2
            patterned |= bit << c
        assert mixed[0] == patterned
        block = (1 << (3*j))-1
        assert (patterned & block)*(full//block) == patterned
        assert patterned & 2 and not patterned & 8
    for row in values:
        for _ in range(h):
            row = advance(row)
        assert set(row) == {full} and not any(advance(row))
    print("Order h difference weights", j, h, length, mixed[0].bit_count())
    return weighted_check(j, h, lift, values)


def literal():
    x = nmod_poly([0, 1], 2)
    psi = x*x+x+1
    counts = Counter()
    for level, bases in ((2, range(8, 257, 8)), (8, [2, 4])):
        j = 2*level
        length = 6*j
        vector = six_classes(j)
        full = (1 << length)-1
        for b in bases:
            if b % 3 == 0:
                continue
            n = b**level+1
            assert n % (12*j) == 1+4*j
            factors = [(int(q), e) for q, e in fmpz(n).factor()]
            prime = bool(fmpz(n).is_prime())
            assert prime == (len(factors) == 1)
            mask = 0
            for t in range(1, n):
                if gcd(t, n) == 1:
                    mask ^= 1 << (t % length)
            if prime:
                expected = (1 << (4*j+1))-2
            else:
                expected = predicted([(q-1)//j % 2 for q, _ in factors],
                                     [int(q % 3 == 2) for q, _ in factors], vector, full)
            assert mask == expected
            half = bool(mask & 2)
            if half and not prime:
                counts["false_positive"] += 1
                print("Actual half-class exception", b, n, factors)
            if n == 1025:
                assert half and not prime
            folded = (mask ^ (mask >> (3*j))) & ((1 << (3*j))-1)
            codeword = ((1 << (3*j))-1) ^ ((1 << (j+1))-2)
            assert folded == (codeword if prime else 0)
            phi = nmod_poly([int(c) % 2 for c in fmpz_poly.cyclotomic(n)], 2)
            order = 0 if any(q % 3 == 1 for q, _ in factors) else 1 << (len(factors)-1)
            ratio = nmod_poly([1]*(j+1), 2)
            assert phi % psi**j == pow(ratio, order, psi**j)
            assert bool(phi.derivative() % psi) == prime
            counts["inputs"] += 1
            counts["primes"] += prime
            counts["positions"] += n-1
    print("Direct counts", dict(counts))


def run():
    literal()
    for j in (64, 256):
        six_classes(j)
    grids = product((4, 16, 64), (1, 2, 4, 8, 16, 32))
    print("Zero weighted words", sum(difference_test(j, h) for j, h in grids))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable parity controls")
    run()
