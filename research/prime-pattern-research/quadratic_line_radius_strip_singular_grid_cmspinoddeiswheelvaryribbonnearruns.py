"""Exact affine runs for independent, almost-full-period prime-search blocks."""

from collections import Counter
from functools import cache
from math import gcd, isqrt
from random import Random

from structure import primes_through


def period():
    witnesses = primes_through(53)
    for d in range(1, 4096, 2):
        q = (1 << 204)-d*(1 << 103)+1
        if any(q % p == 0 for p in witnesses):
            continue
        for base in witnesses:
            if pow(base, (q-1)//2, q) == q-1:
                assert (d, base) == (125, 5)
                assert q-1 == ((1 << 101)-d) << 103 and (1 << 206) > q
                result = q**10
                assert 0 < (1 << 2040)-result < 1 << 1950
                print("Proth", d, base, q, "discarded bits", ((1 << 2040)-result).bit_length())
                return result
    raise AssertionError("No witness in the trial list")


def centered(x, mod):
    rem = x % mod
    return rem if 2*rem <= mod else rem-mod


def ceil_root(x):
    return isqrt(x-1)+1 if x else 0


def direction(n, c, mod):
    best = None
    for h in range(1, isqrt(2*(n-1))+1):
        delta = centered(h*c, mod)
        score = h*mod+(n-1)*abs(delta)
        item = score, h, delta
        if best is None or item < best:
            best = item
    score, h, delta = best
    assert score**2 <= 2*(n-1)*mod**2
    assert gcd(h, (h*c-delta)//mod) == 1 and 2*h*abs(delta) <= mod
    return h, delta


def segments(n, a, c, mod):
    if n <= 2:
        yield 0, 1, a, (a+c) % mod-a, n
        return
    h, delta = direction(n, c, mod)
    for start in range(h):
        i, u = start, (a+start*c) % mod
        while i < n:
            length = 1+(n-1-i)//h
            if delta > 0:
                length = min(length, 1+(mod-1-u)//delta)
            elif delta < 0:
                length = min(length, 1+u//(-delta))
            yield i, h, u, delta, length
            i += h*length
            u = (u+delta*length) % mod


def fixed_oracle(row, mod):
    n = len(row)
    return min(h+sum(row[i+h]-row[i] != step for i in range(n-h))
               for h in range(1, n+1)
               for step in ((row[h % n]-row[0]) % mod, (row[h % n]-row[0]) % mod-mod))


def toy():
    info = Counter()
    for mod, least in ((7, 7), (11, 11), (13, 13), (17, 17), (49, 7)):
        for n in range(1, min(7, least)+1):
            for c in range(mod):
                for a in range(mod):
                    row = [(a+i*c) % mod for i in range(n)]
                    pieces = list(segments(n, a, c, mod))
                    assert len(pieces) <= max(1, ceil_root(2*(n-1)))
                    oracle = fixed_oracle(row, mod)
                    assert oracle <= len(pieces)
                    info["above optimum"] += len(pieces) > oracle
                    actual = {}
                    for i, h, u, delta, length in pieces:
                        info["positive" if delta > 0 else "negative" if delta < 0 else "zero"] += 1
                        for j in range(length):
                            assert i+j*h not in actual
                            actual[i+j*h] = u+j*delta
                        for power in (1, 3):
                            seed, multiplier = pow(3, power*i, 257), pow(3, power*h, 257)
                            for j in range(length):
                                assert seed == pow(3, power*(i+j*h), 257)
                                seed = seed*multiplier % 257
                    assert actual == dict(enumerate(row))
                    info["unsplit errors"] += len(pieces) > pieces[0][1]
                    info["rows"] += 1
        assert len({least*c % mod for c in range(mod)}) < mod
    assert info["unsplit errors"] and info["above optimum"]
    print("progressions", dict(info))


def double_wrap():
    mod, low, n = 64, 8, 8
    scale = 2
    info = Counter()
    for c in range(mod):
        h = next(h for h in range(1, scale**2+1) if
                 scale*abs(centered(h*c, mod)) <= mod and
                 scale*abs(centered(h*c, low)) <= low)
        big, small = centered(h*c, mod), centered(h*c, low)
        assert (big-small) % low == 0
        for a in range(mod):
            count = h
            for i in range(n-h):
                value = (a+i*c) % mod
                if 0 <= value+big < mod and 0 <= value % low+small < low:
                    assert (a+(i+h)*c) % mod//low == value//low+(big-small)//low
                else:
                    count += 1
                    info["breaks"] += 1
            assert count <= 3*h+2*(n-h)/scale
            info["seeds"] += 1
    print("double wrap", dict(info))


def cover(row):
    n = len(row)
    lines = set()
    for i in range(n):
        for j in range(i):
            bits = sum(1 << k for k in range(n)
                       if (i-j)*(row[k]-row[j]) == (k-j)*(row[i]-row[j]))
            if bits.bit_count() >= 3:
                lines.add(bits)

    @cache
    def optimal(mask):
        best = (mask.bit_count()+1)//2
        for line in lines:
            if (line & mask).bit_count() >= 3:
                best = min(best, 1+optimal(mask & ~line))
        return best

    result = optimal((1 << n)-1)
    optimal.cache_clear()
    return result


def cover_checks():
    counts = Counter()
    for n in (13, 17):
        for mod in (17, 49):
            for c in range(mod):
                h, delta = direction(n, c, mod)
                score = h*mod+(n-1)*abs(delta)
                for a in (0, mod//2):
                    row = [(a+i*c) % mod for i in range(n)]
                    optimum = cover(row)
                    generated = len(list(segments(n, a, c, mod)))
                    assert (optimum+2)*mod >= score or (optimum+2)**2 >= n-1
                    assert optimum <= generated <= (score+mod-1)//mod
                    counts[generated-optimum] += 1
    print("extra lines above arbitrary cover", dict(counts))


def median(n, mod):
    span = n-1
    cap = isqrt(span-1)
    phi = list(range(cap+1))
    for p in range(2, cap+1):
        if phi[p] == p:
            for i in range(p, cap+1, p):
                phi[i] -= phi[i]//p
    scale = 1 << 64
    assert cap*(cap+1)*scale < mod
    total = weighted = 0
    left = right = None
    for h in range(1, cap+1):
        fraction = scale*phi[h]//h
        total += fraction
        weighted += h*fraction
        area = h*total-weighted
        # The grid costs less than one unit at this precision. Each floor costs <1.
        if 4*(area+h*h)+2*span < span*scale:
            left = h-1
        if 4*area-2*span > span*scale:
            right = h
            break
    assert left and right and right-left <= 4
    print("block and certified median interval", n, left, right)


def physical(mod):
    rng = Random(20261219)
    for blocks, total in ((2, (1 << 26)-1), (64, 49536594)):
        for n in (total//blocks, total//blocks+1):
            median(n, mod)
        budget = pieces = 0
        for j in range(blocks):
            n = total//blocks+int(j < total % blocks)
            a, c = rng.randrange(mod), rng.randrange(mod)
            bound = ceil_root(2*(n-1))
            length = count = 0
            for i, h, u, delta, size in segments(n, a, c, mod):
                assert u == (a+i*c) % mod
                assert u+(size-1)*delta == (a+(i+(size-1)*h)*c) % mod
                length += size
                count += 1
            assert length == n and count <= bound
            budget += bound
            pieces += count
        print("blocks, total, segments, cap", blocks, total, pieces, budget)


if __name__ == "__main__":
    physical(period())
    toy()
    double_wrap()
    cover_checks()
