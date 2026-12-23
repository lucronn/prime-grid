"""Checks at roots of unity, including synthetic erasures and power-of-two lifts."""

from collections import Counter
from itertools import combinations
from math import gcd

from gmpy2 import jacobi

from gfn_cm_trace import fields, orbit, squares
from structure import primes_through


def erasures(m):
    p = m*m+1
    values = orbit(m)
    table, _ = squares(p)
    z_values = values[1::2]
    full = (1 << len(z_values))-1
    masks = []
    erased = set()
    for i, a in enumerate(values):
        zero = 1 << (i//2) if i % 2 else 0
        minus = sum(1 << j for j, z in enumerate(z_values)
                    if z != a and not table[(z-a) % p])
        masks.append((minus, zero))
    for j in range(m//4):
        erased.add((1 << j) | (1 << (m//2-1-j)))
        assert z_values[j]*z_values[-1-j] % p == 1
    # Only words with at most two minority signs can change to constant.
    allowed = Counter()
    for pair in erased:
        allowed[pair] += 1
        allowed[pair & -pair] += 1
        allowed[pair ^ (pair & -pair)] += 1
    tally = Counter(fields=1)
    for i, j in combinations(range(m), 2):
        negative, hole = masks[i]
        other, hole2 = masks[j]
        regular = full ^ (hole | hole2)
        minus = (negative ^ other) & regular
        plus = regular ^ minus
        assert regular.bit_count() > 2
        group = "same" if (i-j) % 2 == 0 else "mixed"
        tally["pairs"] += 1
        tally["deletions"] += len(erased)
        if not minus or not plus:
            tally[group+"_constant"] += 1
        else:
            tally[group+"_new"] += allowed[minus]+allowed[plus]
    # Direct recurrence for every normalized pair, independent of erasures.
    for start in (0, 1):
        for offset in range(1, m):
            if start == 0 and offset % 2:
                continue
            a = values[start]
            b = values[(start-offset) % m]
            v = values[offset]
            inverse_a = pow(a, -1, p)
            assert table[a*b % p]
            for z in z_values:
                u = z*inverse_a % p
                assert (z-a)*(z-b) % p == a*b*(1-u)*(1-v*u) % p
                tally["recurrence"] += 1
    return tally


def powers():
    count = 0
    for b in range(2, 97, 2):
        for exponent in (4, 8, 16, 32, 64, 128):
            p = b**exponent+1
            assert jacobi(1-b, p) == jacobi(2, b-1)
            assert jacobi(1+b, p) == jacobi(2, b+1)
            if b % 4 == 2:
                assert jacobi(1-b, p)*jacobi(1+b, p) == -1
            residue = 1
            for j in range(1, 2*exponent):
                residue = residue*b % p
                value = jacobi(1-residue, p)
                assert value in (-1, 1)
                if b % 8 == 0:
                    assert value == 1
                elif b % 8 == 4:
                    assert value == (-1)**j
                elif j % 2 == 0:
                    assert value == (-1)**(j//2)
                count += 1
    return count


def factors(b):
    common = 0
    support = []
    for q in primes_through(b):
        e = 0
        while b % q == 0:
            e += 1
            b //= q
        if e:
            common = gcd(common, e)
            support.append(q)
    return support, common == 1


def lifted_roots():
    hits = []
    for exponent in (4, 8, 16):
        for b in range(8, 257, 8):
            qs, primitive = factors(b)
            if not primitive:
                continue
            p = b**exponent+1
            # A full order p−1 establishes primality without external labels.
            witness = next((g for g in range(2, 65)
                            if pow(g, p-1, p) == 1
                            and all(gcd(pow(g, (p-1)//q, p)-1, p) == 1 for q in qs)), None)
            if witness is None:
                continue
            top = (b & -b).bit_length()-1
            ceiling = min(16, top*(exponent//2)-2)
            start = (2*exponent).bit_length()-1
            for k in range(start, ceiling+1):
                step = pow(witness, (p-1) >> k, p)
                assert pow(step, 1 << (k-1), p) == p-1
                if any(pow(1-pow(step, j, p), (p-1)//2, p) == p-1
                       for j in range(1, 1 << k, 2)):
                    assert k > start
                    hits.append((b, exponent, witness, k))
                    break
            else:
                raise AssertionError((b, exponent, "no negative sign within cap"))
    return hits


def run():
    counts = sum((erasures(m) for m in fields(400) if m % 16 == 0), Counter())
    print("Artificial inverse-pair erasures", dict(counts))
    print("Power signs", powers())
    examples = lifted_roots()
    print("Certified lifts", len(examples), examples)
    assert counts["same_new"] == 0
    assert len(examples) == 12


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable internal character checks")
    run()
