"""Certify a region of vanishing *weighted* carry sums at the full grid depth."""
from collections import defaultdict
from time import process_time

from flint import ctx
from grid_code_carries import ONE, bits, blocks, sections
from grid_code_inverse import cyclic, digit_polys, project, weights
from grid_igusa_witt import artin_hasse, bits as set_bits, splitting
from grid_translate_family import E


def reciprocal(m, a, b):
    """Extract [Z^m X^a Y^b] 1/H with binary polynomial sections."""
    poly = ONE
    for i in range(max(m, a, b).bit_length()):
        index = 4*((m >> i) & 1) + 2*((a >> i) & 1) + ((b >> i) & 1)
        poly = sections(poly)[index]
    return bits(poly)


def independent(m, b):
    """Direct polynomial recurrence, with Y powers packed in each entry."""
    mask = (1 << (b+1))-1
    older = [0]*(b+4)
    current = [1] + [0]*(b+3)
    for _ in range(m):
        out = [0]*(b+4)
        for i in range(b+1):
            out[i] = ((current[i] << 1) ^ current[i-1] ^ (current[i-1] << 1)
                      ^ (current[i-1] << 2) ^ (current[i-2] << 1)
                      ^ (older[i-1] << 3) ^ (older[i-3] << 1)) & mask
        older, current = current, out
    return current


def window(m, b, q, verify=False):
    """Return an inclusive safe combined deficit, or -1 when the test fails."""
    assert q > 1 and q & (q-1) == 0 and b % q == 0 and m >= b >= 2*q
    depth, rem = divmod(m, q)
    width = b//q
    for s in range(3):
        if verify:
            row = independent(depth-s, width)
        for u in range(min(2*s+1, width)+1):
            for v in range(min(2*s+1, width)+1):
                if abs(u-v) > s+1:
                    continue
                bit = reciprocal(depth-s, width-u, width-v)
                if verify:
                    assert bit == ((row[width-u] >> (width-v)) & 1)
                if bit and abs(u-v) <= s:
                    return -1
    # At exact equality only an extremal carry path can contribute. It
    # cancels by Frobenius when the depth has a nonzero low part.
    return max(-1, q-rem-2-int(rem == 0))


def paths(cap):
    """Transitions labeled by the mask bits and the two exact losses in degree."""
    g = splitting(artin_hasse())
    table = {}
    for source in range(cap+1):
        choices = []
        for dest in range(cap+1):
            for x in range(2):
                k = 2*dest+x-source
                if k < 0:
                    continue
                for degree in set_bits(g[k]):
                    cost = degree-k+dest
                    if cost <= cap:
                        choices.append((dest, x, cost))
        table[source] = choices
    out = defaultdict(list)
    for carry in range(2):
        for r in range(cap+1):
            for s in range(cap+1-r):
                for u, x, left in table[r]:
                    for v, y, right in table[s]:
                        if left+right <= cap:
                            total = carry+x+y
                            out[(carry,r,s), total % 2].append(
                                ((total//2,u,v), x, y, left, right))
    return out


def direct(m, cap, steps):
    """Trace the transfer at D=2m+1, without determinants or the coarse test."""
    stride = 2*m+2
    result = defaultdict(int)
    for start, bit in steps:
        if bit != 0:
            continue
        reserved = start[1]+start[2]
        current = {(start, 0, 0): 1}
        for i in range(2*m+1):
            following = defaultdict(int)
            for (state, a, b), poly in current.items():
                for dest, x, y, left, right in steps[state, i % 2]:
                    if i == 2*m:
                        if dest != start or a+b+left+right > cap:
                            continue
                    elif a+b+left+right+reserved > cap:
                        continue
                    following[dest, a+left, b+right] ^= poly << (x*stride+y)
            current = {key: value for key, value in following.items() if value}
            if not current:
                break
        for (state, left, right), poly in current.items():
            assert state == start
            result[left, right] ^= poly
    return result


def literal(m, cap, steps):
    """Compare with binary multiplication of actual lifted filters at small D."""
    d = 2*m+1
    n = (1 << d)-1
    target = (n-1)//3
    k = m.bit_length()-1
    b = 1 << k
    digits = list(digit_polys(weights(d, k+1), n))
    left = project(digits, 0, k, n)
    right = 1 + digits[k]
    observed = defaultdict(int)
    for x in range(n):
        y = (target-x) % n
        if int(left[x]) & int(right[y]):
            observed[x.bit_count(), y.bit_count()] ^= 1
    assert sum(observed.values()) % 2 == int(cyclic(left, right, n)[target])
    # The highest layer of each mask is all ones. The next layer depends
    # on runs. Compare explicit masks against these two leading layers.
    corner = blocks(m, k)
    assert tuple(observed[i,j] for j in (b,b-1) for i in (b-1,b-2)) == corner
    terms = direct(m, cap, steps)
    for a in range(b):
        for c in range(b+1):
            if b-1-a + b-c > cap:
                continue
            start = a*(d+1)+c
            possible = any(poly >> start & 1 for (l,r), poly in terms.items()
                           if l <= b-1-a and r <= b-c)
            assert possible or not observed[a,c]
    return sum(observed.values()) % 2, sum(corner) % 2


def tests():
    steps = paths(4)
    small = [(m, *literal(m, 4, steps)) for m in range(4, 9)]
    print("Small m, full bit, top two layers on each side", small)
    checks = 0
    for m, b, q in [(88,64,8), (96,64,8), (104,64,8), (112,64,8), (317,256,4)]:
        limit = min(4, window(m, b, q, True))
        assert limit == (1 if m == 317 else 4)
        actual = direct(m, limit, steps if limit == 4 else paths(limit))
        for i in range(limit+1):
            for j in range(limit+1-i):
                shift = (b-1-i)*(2*m+2) + b-j
                for left in range(i+1):
                    for right in range(j+1):
                        assert (actual.get((left, right), 0) >> shift) & 1 == 0
                        checks += 1
        assert actual and any(actual.values())
    print("Independent weighted zero checks", checks)


def prize():
    m = (E-3)//2
    b = 1 << 27
    q = 1 << 21
    limit = window(m, b, q, True)
    assert limit == 1_675_739
    assert m % q + limit + 2 == q
    for s in range(3):
        hits = [(i, j) for i in range(2*s+2) for j in range(2*s+2)
                if abs(i-j) <= s+1 and reciprocal(m//q-s, b//q-i, b//q-j)]
        assert all(abs(i-j) == s+1 for i, j in hits)
        print("Coarse shift and boundary hits", s, hits)
    total = (limit+1)*(limit+2)//2
    assert total == 1_404_053_111_670
    print("Depth, width, coarse scale, inclusive deficit, pairs", m, b, q, limit, total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    tests()
    prize()
    print("CPU seconds", round(process_time()-start, 3))
