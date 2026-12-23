"""Recover pairs from the first and second high words of the gcd counts."""

from collections import Counter
from hashlib import sha256
from math import comb, isqrt
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareydouble import FIRST, N, SIZE, mask


SAMPLES = 16384
K = 1 << 64
LAST = FIRST+6*(SIZE-1)


def multiply(u, v):
    a, b = u
    c, d = v
    return a*c-b*d, a*d+b*c


def split_prime(p):
    """Cornacchia descent at one split prime."""
    root = int(fmpz(p-1).sqrtmod(p))
    u, a = p, min(root, p-root)
    while a*a > p:
        u, a = a, u % a
    b = isqrt(p-a*a)
    assert a*a+b*b == p
    return a, b


def partitions(total):
    """All positive representations by two squares, up to signs and order."""
    assert total % 24 == 2
    forms = [(1, 1)]
    scale = 1
    for prime, count in fmpz(total//2).factor():
        p = int(prime)
        if p % 4 == 3:
            assert count % 2 == 0
            scale *= p**(count//2)
            continue
        powers = [(1, 0)]
        factor = split_prime(p)
        for _ in range(count):
            powers.append(multiply(powers[-1], factor))
        choices = []
        for (a, b), (c, d) in zip(powers, reversed(powers), strict=True):
            choices.append(multiply((a, b), (c, -d)))
        forms = [multiply(x, y) for x in forms for y in choices]
    solutions = {tuple(sorted((abs(a)*scale, abs(b)*scale))) for a, b in forms}
    assert 2*len(solutions)-int(isqrt(total//2)**2 == total//2) == len(forms)
    assert all(a*a+b*b == total for a, b in solutions)
    return solutions


def decode_first(first):
    assert first % 29 == 0
    total = first//29
    if not total:
        return []
    if total % 24 == 1:
        s = isqrt(total)
        assert s*s == total and FIRST <= s <= LAST and (s-FIRST) % 6 == 0
        return [((s-FIRST)//6,)]
    return sorted(((a-FIRST)//6, (b-FIRST)//6)
                  for a, b in partitions(total)
                  if FIRST <= a < b <= LAST and (a-FIRST) % 6 == (b-FIRST) % 6 == 0)


def decode_two(first, second):
    """At most two hits. second is the sum of squares of h, modulo 2^64."""
    if first % (24*29) != 2*29:
        return decode_first(first)
    square_sum = first//29
    square_product = ((first*first-second) % K)//2
    square_product = square_product*pow(29**2, -1, K//2) % (K//2)
    # Lift the four odd square roots of (s*t)^2 modulo 2^63.
    roots = [1, 3, 5, 7]
    for bit in range(3, 63):
        step = 1 << bit
        roots = [x for r in roots if (r*r-square_product) % (2*step) == 0
                 for x in (r, r+step)]
    assert len(roots) == 4
    product = min(roots)
    total = isqrt(square_sum+2*product)
    gap = isqrt(square_sum-2*product)
    a, b = (total-gap)//2, (total+gap)//2
    assert a*b == product and a*a+b*b == square_sum
    assert FIRST <= a < b <= LAST and (a-FIRST) % 6 == (b-FIRST) % 6 == 0
    return [((a-FIRST)//6, (b-FIRST)//6)]


def check_small():
    for x in range(1, 241, 6):
        for y in range(x, 241, 6):
            total = x*x+y*y
            literal = set()
            for a in range(1, isqrt(total//2)+1):
                b = isqrt(total-a*a)
                if a*a+b*b == total:
                    literal.add((a, b))
            assert literal == partitions(total)
    assert decode_two(0, 0) == []
    for i in (0, SIZE-1):
        h = 29*(FIRST+6*i)**2
        assert decode_two(h, h*h % K) == [(i,)]
    assert 2*29*LAST**2 < K and LAST*LAST < 1 << 58
    print("Exhaustive representation tests", 820)


def experiment(live):
    rng = Random(2026121793)
    raw, counts, ranks = Counter(), Counter(), Counter()
    digest = sha256()

    def draw():
        while True:
            i = rng.randrange(SIZE)
            if live[i]:
                return i

    for _ in range(SAMPLES):
        i, j = draw(), draw()
        while i == j:
            j = draw()
        pair = tuple(sorted((i, j)))
        a, b = (29*(FIRST+6*x)**2 for x in pair)
        options = decode_first(a+b)
        candidates = [(s, t) for s, t in options if live[s] and live[t]]
        rank = candidates.index(pair)+1
        assert decode_two(a+b, (a*a+b*b) % K) == [pair]
        raw[len(options)] += 1
        counts[len(candidates)] += 1
        ranks[rank] += 1
        for v in (*pair, len(options), len(candidates), rank):
            digest.update(v.to_bytes(4, "little"))
    print("Raw, screened, original rank", sorted(raw.items()), sorted(counts.items()),
          sorted(ranks.items()))
    failures = {j: sum(c for rank, c in ranks.items() if rank > j) for j in (1, 2, 6, 12)}
    print("Miss counts, digest", failures, digest.hexdigest())
    return failures[2]


def projections(misses):
    # At a miss probability of 1/50, sum exact integer binomial numerators.
    denominator = 50**SAMPLES
    term = 49**SAMPLES
    numerator = term
    for i in range(misses):
        term = term*(SAMPLES-i)//((i+1)*49)
        numerator += term
    print("Tail at 2% misses", (arb(numerator)/denominator).str(10),
          "criterion", 100000*numerator < denominator)
    for mean in ("1.5", "1.78825", "2.2"):
        p = arb(mean)/N
        q = 1-p
        hits = [comb(N, j)*p**j*q**(N-j) for j in range(1, 5)]
        print("Mean, two guesses at 2% loss, two moments, four tags", mean,
              (hits[0]+hits[1]*49/50).str(14), sum(hits[:2]).str(14), sum(hits).str(14))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    check_small()
    live = mask()
    prepared = process_time()
    failed = experiment(live)
    projections(failed)
    print("CPU preparation, experiment", prepared-start, process_time()-prepared)
