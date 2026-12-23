"""Exact dyadic rank tags and endpoint strip controls for a near-dyadic step."""

from collections import Counter
from fractions import Fraction
from math import isqrt


M, J = 2048, 2016
DELTA = M-J
SIZE = 8


def norm_count(n):
    return sum(isqrt(n-2*y*y)**2 == n-2*y*y for y in range(1, isqrt(n//2)+1))


def rank_tag(a, b, first, phase, stats):
    unit = J & -J
    q = (a-first+phase)//M
    p = b//M
    left = (q+(a-first)//unit) % 2
    right = (p-((-b)//unit)) % 2
    rank = (a+b-first)//J
    assert 0 <= phase-rank*DELTA < M
    assert q+p+(left ^ right) == rank
    stats["missing tag"] += q+p != rank
    stats["two floors"] += q+p+(left ^ ((p+b//unit) % 2)) != rank
    stats["low-tag pairs"] += 1
    return q+p, left ^ right


def fence(a, b, label, phase, stats):
    q, u = divmod(a-label-1+phase, M)
    p, v = divmod(b-phase, M)
    broad = q+p >= -1
    correction = q+p == -1 and u < DELTA and v < DELTA
    assert (broad ^ correction) == (a+b >= label)
    stats["missed strip"] += correction
    stats["one residue"] += (q+p == -1 and u < DELTA) != correction
    assert (u < DELTA and v < DELTA) == correction
    bad_q = (a-label+phase)//M
    stats["off by one"] += ((bad_q+p >= -1) ^ correction) != (a+b >= label)
    return broad ^ correction


def centered(a, b, label, length, phase, m, stats):
    n = (length+1)*DELTA-m
    q, u = divmod(a-label+m-DELTA-1+phase, M)
    p, v = divmod(b-phase, M)
    broad = -1 <= q+p <= length-2
    low = q+p == -1 and u < m and v < m
    high = q+p == length-2 and u >= M-n and v >= M-n
    seen = broad ^ low ^ high
    expected = label <= a+b < label+length*J
    if m == 0 or n == 0:
        stats["missing inside"] += seen != expected
    else:
        assert seen == expected
    if m == 0 and q+p == -2 and min(u, v) >= M-DELTA:
        seen ^= True
    if n == 0 and q+p == length-1 and max(u, v) < DELTA:
        seen ^= True
    assert seen == expected
    stats["missed low"] += low
    stats["missed high"] += high
    stats["centered"] += 1
    return seen


def check_start(first, stats):
    top = first+(SIZE-1)*J
    labels = [first+i*J for i in range(SIZE)]
    assert all((n-17)//J == n//M and n % 72 == 17 for n in labels)
    counts = [norm_count(n) for n in labels]
    pairs = [(x*x, 2*y*y) for x in range(1, isqrt(top)+1)
             for y in range(1, isqrt(top//2)+1) if (x*x+2*y*y-first) % J == 0]
    tags = []
    for a, b in pairs:
        rank = (a+b-first)//J
        tags.append(rank_tag(a, b, first, 9*M//16, stats))
        if 0 <= M//2-rank*DELTA < M:
            rank_tag(a, b, first, M//2, stats)
        label = a+b+J
        # Across all M phases the upper test admits this exterior point
        # exactly DELTA times. Check before aggregating distinct witnesses.
        if stats["phase sweeps"] < 8:
            hits = sum((a-label-1+h)//M+(b-h)//M >= -1 for h in range(M))
            assert hits == DELTA
            stats["phase sweeps"] += 1
    for length in range(1, SIZE+1):
        a, b = pairs[0]
        for m in range(DELTA, length*DELTA+1):
            centered(a, b, first, length, M//2, m, stats)
            stats["integral split checks"] += 1
    for start in range(SIZE):
        for end in range(start+1, SIZE+1):
            expected = sum(counts[start:end])
            length = end-start
            seen = sum((start <= q < end) ^ (bit and q in (start-1, end-1))
                       for q, bit in tags)
            assert seen == expected
            for phase in (0, M//2, M//2+1, 17, 32, M-1):
                first_cut = first+start*J
                last_cut = first+end*J
                total = sum(fence(a, b, first_cut, phase, stats)
                            ^ fence(a, b, last_cut, phase, stats) for a, b in pairs)
                assert total == expected
                for m in {0, DELTA, (length+1)*DELTA//2, length*DELTA, (length+1)*DELTA}:
                    assert sum(centered(a, b, first_cut, length, phase, m, stats)
                               for a, b in pairs) == expected
                stats["interval phase"] += 1


def physical():
    # One 64-bit shift shared across all possible fences, including empty paths.
    risk = Fraction(38, 2**50)*16*(325199+1)
    assert risk < Fraction(294086, 10**12)
    print("risk", float(risk), "conservative net", float(Fraction(500000294086, 10**12)-risk))
    assert 6*2**19 < 2**43
    assert 2063689+4+100 < 166096404
    assert 166096404+2-173058884 < -100
    # Check the summed strip bounds without instantiating a full-width integer.
    assert 38*3 < 2**7 and 2**48*2**11*18 < 2**64


def outside():
    for label in range(17, 1000, 72):
        n = label+63*J
        for y in range(1, isqrt(n//2)+1):
            b = 2*y*y
            a = n-b
            if isqrt(a)**2 == a:
                h = b % M
                assert (a-label-1+h) % M < DELTA and (b-h) % M < DELTA
                print("exterior", label, isqrt(a), y, h)
                return
    raise AssertionError("missing counterexample outside clip")


if __name__ == "__main__":
    totals = Counter()
    for base in (4, 20):
        stats = Counter()
        for e in range(7*DELTA+1, M//4):
            if (base*M+e) % 72 == 17:
                check_start(base*M+e, stats)
        print(base, dict(stats))
        totals.update(stats)
    for key in ("missed low", "missed high", "missing tag", "two floors", "one residue",
                "off by one", "missed strip", "missing inside"):
        assert totals[key] > 0, key
    outside()
    physical()
