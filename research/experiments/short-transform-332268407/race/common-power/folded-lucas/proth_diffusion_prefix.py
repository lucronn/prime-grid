"""Bounds from the leading bits of the unrestricted Catalan digits."""

from collections import Counter
from time import process_time

from flint import ctx

from proth_diffusion_bands import blocks, monomials, radix_rows, weights
from proth_diffusion_slope import direct


def classify(d, e):
    """Return the exact parity 0 or 1, or None for an unresolved pair."""
    gap = d-e
    if gap < 0 or e < 1 or d > 3*e:
        return 0
    if gap < 2:
        return None
    known = 0
    # c*M is the strict next power of two above x. Then c <= gap <= 2*c.
    c = 1
    while c <= gap:
        if gap in (2*c-1, 2*c) and d >= 3*c:
            if d > 3*c:
                return None
            known ^= 1
        r = 1
        while 2*r <= c:
            if 2*c-2*r <= gap <= 2*c-r and d > 3*c+r:
                if e > c+3*r:
                    return None
                if e == c+3*r and gap == 2*c-2*r+1:
                    known ^= 1
            r *= 2
        c *= 2
    return known


def counts(height):
    """All formal pairs at once, grouped by intervals of consecutive gaps."""
    unresolved = 2*height-1
    singles = 0
    c = 1
    while 3*c <= height:
        terminals = 1 if c == 1 else 2
        unresolved += terminals*(height-3*c)
        singles += terminals
        r = 1
        while 2*r <= c:
            first = int(2*r == c)  # The preceding terminal covers gap c.
            last = min(r-1, height-3*c-r-1)
            if r >= 2 and height >= 3*c+r+1:
                singles += 1
            if last >= first:
                count = last-first+1
                unresolved += count*(height-3*c-r)-count*(first+last)//2
            r *= 2
        c *= 2
    # The allowed gaps at fixed d are 0 through floor(2*d/3).
    q, rem = divmod(height, 3)
    total = 3*q*(q+1)+rem*(2*q+1)+int(rem == 2)
    return Counter({0: total-unresolved-singles, 1: singles, None: unresolved})


def offsets():
    """Reduce the two inequalities to offsets independent of the base."""
    hits = []
    for s in range(1, 8):
        sigma = s & -s
        if (sigma.bit_length()-1) % 2:
            continue
        # At the minimum e, the second digit forces g=s-1 and A=2P+s-2.
        if (s+2) & ~(2*s+1):
            continue
        y, z = 8-3*s-sigma, 8-s-sigma
        if not y & z:
            hits.append((s, y, z))
    assert hits == [(7, -14, 0)]
    print("Offsets at the lower e boundary", hits)


def check_paths(base, height):
    """Enumerate all digit sequences without reducing multiplicities."""
    limit = height*base//3

    def tails(x, cap):
        if x == 0:
            yield 0
            return
        subset = (2*x+1) ^ (1 << x.bit_length())
        digit = subset
        while True:
            if digit <= x and (x-digit) % 2 == 0:
                child = (x-digit)//2
                if digit+4*child <= cap:
                    for a in tails(child, (cap-digit)//4):
                        yield digit+4*a
            if not digit:
                break
            digit = (digit-1) & subset

    hits = Counter()
    paths = 0
    for x in range(1, limit+1):
        for a in tails(x, (height*base+x)//4):
            paths += 1
            pair = blocks(x, a, base)
            if pair and pair[0] <= height:
                hits[pair] += 1
    print("Direct paths, M, H", paths, base, height)
    return hits


def check_rows(b, height):
    base = 1 << (b-1)
    assert height < 3*base
    limit = height*base//3
    rows = radix_rows(limit)
    hits = Counter()
    for x in range(1, limit+1):
        for a in monomials(rows(x)):
            if 4*a-x > height*base:
                break
            pair = blocks(x, a, base)
            if pair and pair[0] <= height:
                hits[pair] += 1

    expected = check_paths(base, height) if b == 6 else None
    classes = Counter()
    absent = 0
    for d, e in weights(height):
        result = classify(d, e)
        classes[result] += 1
        if result is not None:
            assert hits[d, e] == result
            if expected is not None:
                assert expected[d, e] == result
        elif hits[d, e] == 0:
            absent += 1
        if expected is not None:
            assert hits[d, e] % 2 == expected[d, e] % 2
    assert classes == counts(height)
    print("m, H, classes, missing among unresolved", b+3, height, classes, absent)
    return hits


def target(hits, m):
    selected = [(d, e) for (d, e), row in weights(29).items()
                if sum(row >> i & 1 for i in (5, 21, 29)) % 2]
    result = Counter(classify(d, e) for d, e in selected)
    assert result == {0: 31, 1: 3, None: 63}
    constants = [(d, e) for d, e in selected if classify(d, e) == 1]
    assert constants == [(3, 1), (12, 5), (29, 20)]
    unknown = [(d, e) for d, e in selected if classify(d, e) is None]
    bit = (1+sum(hits[key] for key in unknown)) % 2
    assert bit == len(direct(1+(29 << m))) % 2
    print("m, occupied among 63, bit", m, sum(bool(hits[key]) for key in unknown), bit)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    offsets()
    for b, height in ((6, 90), (8, 65), (10, 29)):
        target(check_rows(b, height), b+3)
    for height in (29, 201326591):
        print("H, aggregate counts", height, counts(height))
    print("CPU seconds", round(process_time()-start, 4))


