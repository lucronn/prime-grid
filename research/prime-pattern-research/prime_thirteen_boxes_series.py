"""Certify which six of eight marks give the most complete covers at every length."""
from collections import Counter
from itertools import combinations
from math import ceil, floor, log
from fractions import Fraction

GAPS = list(combinations(range(1, 7), 2))
TRIPLETS = (3, 4)
CHALLENGER = (1, 6)
BASE_LENGTH = 63
SCALE = 10**10


def brute(rows, length):
    """A direct sumset test, keeping even choices with redundant translates."""
    extent = max(rows)
    choices = length-extent
    seen = Counter()
    for mask in range(1 << choices):
        hits = Counter(i+j for i in range(choices) if mask >> i & 1 for j in rows)
        if len(hits) == length:
            seen[mask.bit_count(), max(hits.values())] += 1
    return seen


def advance(mask, v):
    # Bit zero describes the most recent decision before the next one.
    # Selecting the next shift always covers the next site. Skipping it
    # requires coverage from a selected shift one through seven sites back.
    return [v[(2*s+1) & 127] + (v[(2*s) & 127] if 2*s & mask else 0) for s in range(128)]


def profile(gaps):
    rows = set(range(8))-set(gaps)
    mask = sum(1 << r for r in rows)
    # With no free choices left, the next seven sites must already be covered.
    v = [int(all((s << j) & mask for j in range(1, 8))) for s in range(128)]
    counts = {}
    for n in range(8, BASE_LENGTH+1):
        v = advance(mask, v)
        counts[n] = v[0]
        if n <= 16:
            assert counts[n] == brute(rows, n).total()
    assert min(v) > 0
    ratios = [Fraction(SCALE*a,b) for a,b in zip(advance(mask,v), v, strict=True)]
    return counts, floor(min(ratios)), ceil(max(ratios))


def certificate():
    results = {g:profile(g) for g in GAPS}
    a, low_a, high_a = results.pop(TRIPLETS)
    b, low_b, high_b = results.pop(CHALLENGER)
    for n in range(11, BASE_LENGTH+1):
        assert a[n] > max(b[n], max(c[n] for c,_,_ in results.values()))
    print("Triplets and best alternative through 16")
    for n in range(11, 17):
        print(n, a[n], max(b[n], max(c[n] for c,_,_ in results.values())))
    print("Counts at 13", sorted([(TRIPLETS,a[13]), (CHALLENGER,b[13])] +
                                 [(g,c[13]) for g,(c,_,_) in results.items()]))
    other_max = max(high for _,_,high in results.values())
    assert other_max < low_a <= high_a < low_b
    x, y = a[BASE_LENGTH], b[BASE_LENGTH]
    print("Base length and counts", BASE_LENGTH, x, y)
    print("Scaled ratio bounds", SCALE, low_a, high_a, low_b, high_b, other_max)
    # Logs locate a possible crossing. The certificate uses integer powers only.
    k = ceil(log(x/y)/log(low_b/high_a))
    assert x*low_a**(k-1) > y*high_b**(k-1)
    assert x*high_a**k < y*low_b**k
    print("First strict win for gaps", CHALLENGER, BASE_LENGTH+k)
    assert BASE_LENGTH+k == 17841


def triplets():
    counts = [1, 1, 2]
    for gap in range(3, 13):
        counts.append(sum(counts[-3:]))
        rows = {0,1,2,gap,gap+1,gap+2}
        observed = brute(rows, 2*gap+3)
        assert observed.total() == counts[-1]
        print("Triplet separation, height, covers", gap, 2*gap+3, counts[-1])
    assert [g for g in range(3, 13) if counts[g] == 2*g+3] == [5]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    certificate()
    triplets()
