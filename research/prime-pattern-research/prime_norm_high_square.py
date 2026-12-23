"""Linear certificates for high words of quadratics in the remaining index."""

from collections import Counter
from fractions import Fraction as F
from itertools import accumulate, product
from math import gcd

from flint import fmpz

from prime_cube_compact import LOG_LO


def value(poly, x):
    a, b, c = poly
    return (a*x+b)*x+c


def strip(poly, origin, size):
    a, b, _ = poly
    tangent = 2*a*origin+b
    error = a*(size-1)**2
    return tangent, value(poly, origin), min(0, error), max(0, error)


def collision_and_intervals(poly, H, stats):
    a, b, _ = poly
    N = 1 << H
    hist = [0]*N
    for x in range(N):
        hist[value(poly, x) % N] += 1
    expected = 0
    for d in range(N):
        divisor = gcd(2*a*d, N)
        if d*(a*d+b) % divisor == 0:
            expected += divisor
    assert expected == sum(z*z for z in hist)
    stats["histograms"] += 1
    if not a:
        return
    content = gcd(a, b, N)
    if content == N:
        stats["constant residues"] += 1
        return
    a_power = gcd(a, N)
    assert expected <= N*(1+H*a_power)
    sums = list(accumulate(hist+hist, initial=0))
    reduced = N//content
    if (a//content) % 2 == 0:
        assert max(hist) <= content
        stats["permutations"] += 1
    elif (b//content) % 2:
        assert max(hist) <= 2*content
        stats["two branches"] += 1
    else:
        stats["translated squares"] += 1
    for power in range(H+1):
        width = 1 << power
        cap = 8*width + 13*content*(1 << (reduced.bit_length()//2))
        for start in (0, N-width, N-1, N//3):
            count = sums[start+width]-sums[start]
            assert count <= cap and count*count <= width*expected
            stats["intervals"] += 1
            stats["strict caps"] += cap < N
            stats["above uniform"] += count > width


def check_blocks(poly, N, size, stats):
    n = N+N//3+1
    for start in range(0, n, size):
        length = min(size, n-start)
        slope, offset, lower, upper = strip(poly, start, length)
        for t in range(length):
            true, rem = divmod(value(poly, start+t), N)
            line = slope*t+offset
            left = (line+lower)//N
            right = (line+upper)//N
            assert left <= true <= right
            if left == right:
                assert line//N == true
                stats["certified"] += 1
            else:
                assert min(rem, N-rem) <= upper-lower
                stats["discarded"] += 1
            stats["lost upward"] += true > line//N
            stats["lost downward"] += true < line//N
        stats["partial blocks"] += length < size


def small():
    stats = Counter()
    for H, a, b, c in product(range(3, 10), range(-8, 9), range(-6, 7), (0, 1, -13)):
        poly = a, b, c
        collision_and_intervals(poly, H, stats)
        for s in sorted({1, H//3}):
            if abs(a)*(2**s-1)**2 < 2**H:
                check_blocks(poly, 2**H, 2**s, stats)
    assert all(stats[key] for key in ("lost upward", "lost downward", "above uniform",
                                      "strict caps", "partial blocks", "translated squares"))
    print("quadratics", dict(stats))


def score(y, z):
    p, q = y % 7, z % 5
    return 1+2*p+q if p <= 4 and q >= 2 else 0


def weighted():
    N, size, n = 4096, 8, 5003
    polys = ((5, -19, 1), (-7, 30, -13))
    direct = [score(*(value(poly, x)//N for poly in polys)) for x in range(n)]
    prime = [int(fmpz(31+24**2*x).is_prime()) for x in range(n)]
    kept, lost, stats = {}, {}, Counter()
    for start in range(0, n, size):
        length = min(n-start, size)
        strips = [strip(poly, start, length) for poly in polys]
        for x in range(start, start+length):
            coords = []
            for slope, intercept, lo, hi in strips:
                lower = slope*(x-start)+intercept+lo
                y, rem = divmod(lower, N)
                if rem+hi-lo >= N:
                    break
                assert N*y <= lower and lower+hi-lo < N*(y+1)
                coords.append(y)
            if len(coords) == 2:
                p = coords[0]-7*(coords[0]//7)
                q = coords[1]-5*(coords[1]//5)
                weight = sum(p <= 4 and q >= 2 and 2*p+q >= level for level in range(13))
                assert weight == direct[x]
                kept[x] = weight
            else:
                lost[x] = direct[x]
        stats["blocks"] += 1
    assert kept.keys().isdisjoint(lost) and len(kept)+len(lost) == n
    for name, cells in (("kept", kept), ("lost", lost)):
        stats[name] = len(cells)
        stats[name+" weight"] = sum(cells.values())
        stats[name+" prime"] = sum(weight*prime[x] for x, weight in cells.items())
    assert stats["kept weight"]+stats["lost weight"] == sum(direct)
    assert stats["kept prime"]+stats["lost prime"] == sum(w*p for w, p in zip(direct, prime))
    assert stats["lost prime"] > 0 and stats["lost weight"] <= 13*len(lost)
    print("weighted", dict(stats))


def physical():
    H, block = 114094290, 48000000
    rank, leaf_bits, concentration = 45000, 1000000, 7000000
    rank_bits = rank.bit_length()
    charge = rank_bits+leaf_bits+concentration
    absolute = block-1-leaf_bits-concentration-(800+4+12+4*rank_bits)*rank
    assert absolute == 399999
    # log2 of interval size is bounded by 2*s+T+2. Each residue occurs at most twice.
    first = 1000000
    assert 1+H <= 2**27
    energy_loss = (H-(2*block+first+2)-first-27)//2-1
    second = 10000000
    # Divide by N and allow a factor two for both the sum and the partial turn.
    interval_loss = min(H-(2*block+second+2)-3, (H-second)//2-4)-2
    for kind, loss in (("collision", energy_loss), ("interval", interval_loss)):
        slack = loss-charge
        assert slack >= 24 and absolute >= 24
        cap = 69/(800*LOG_LO)+F(1, 2**12)+F(2, 2**24)
        assert cap < F(1, 8)
        print(kind, "per-feature bits, weighted slack, line slack, upper",
              loss, slack, absolute, float(cap))


if __name__ == "__main__":
    small()
    weighted()
    physical()
