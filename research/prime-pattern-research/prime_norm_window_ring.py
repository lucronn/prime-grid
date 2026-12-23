"""A normalized Gaussian ring, exact neighboring counts and two tail bounds."""

from collections import Counter
from functools import lru_cache
from math import isqrt
from random import Random

from flint import arb, ctx, fmpz

from pell import floor_sum
from prime_norm_window_heat import Row, count_signed, select, word
from prime_norm_window_turns import H, constant, positive, proof, trial


def ceil_div(n, d):
    return -(-n//d)


def band_counts(m, span, stats, omit_center=True):
    """Enumerate an octant by rational tangent strips, including axis and ties."""
    result = Counter()
    stop = isqrt((m+span)//2)+1
    block = int(fmpz(m).root(6))

    def emit(x, y):
        stats["tested points"] += 1
        if y < x:
            return
        n = x*x+y*y
        if abs(n-m) > span or (omit_center and n == m):
            return
        result[n] += 1 if n == 0 else 4 if x == 0 or x == y else 8
        stats["emitted points"] += 1

    if m < 64 or 2*span > m:
        for x in range(stop):
            lo = isqrt(max(0, m-span-x*x-1))+1
            for y in range(max(x, 0 if m-span <= x*x else lo), isqrt(m+span-x*x)+1):
                emit(x, y)
        return result

    root = isqrt(m)
    for start in range(0, stop, block):
        length = min(block, stop-start)
        stats["blocks"] += 1
        a = isqrt(block**4*(m-start**2))
        modulus = a*block**2
        intercept = a*a
        slope = -start*block**4
        margin = ceil_div((2*span+4*block**2)*modulus, root)+8*a

        def prefix(size):
            stats["floor sums"] += 2
            upper = floor_sum(size, modulus, slope, intercept+margin)
            lower = floor_sum(size, modulus, slope, intercept-margin-1)
            return upper-lower

        stack = [(0, length, 0, prefix(length))]
        while stack:
            left, right, before, after = stack.pop()
            if before == after:
                stats["empty nodes"] += 1
                continue
            if right-left == 1:
                center = intercept+slope*left
                low = ceil_div(center-margin, modulus)
                high = (center+margin)//modulus
                assert high-low+1 == after-before
                for y in range(low, high+1):
                    emit(start+left, y)
            else:
                mid = (left+right)//2
                cut = prefix(mid)
                stack.append((left, mid, before, cut))
                stack.append((mid, right, cut, after))
    return result


def annulus_controls():
    stats = Counter()
    rng = Random(61092)
    hist = count_signed(185000)
    for m in (1, 5, 63, 64, 65, 81, 125, 4096, 65536, *[rng.randrange(64, 120000) for _ in range(60)]):
        for span in (0, 1, int(fmpz(m).root(3)), min(m//2, 2*isqrt(m))):
            expected = Counter({n: hist[n] for n in range(m-span, m+span+1) if hist[n]})
            assert band_counts(m, span, stats, False) == expected
            stats["panels"] += 1
    for exponent in (15, 20, 25, 30):
        m = (1 << exponent)+13
        span = int(fmpz(m).root(3))
        exact = Counter()
        for x in range(isqrt((m+span)//2)+1):
            lo = isqrt(m-span-x*x-1)+1
            for y in range(max(x, lo), isqrt(m+span-x*x)+1):
                exact[x*x+y*y] += 4 if x == 0 or x == y else 8
        assert band_counts(m, span, stats, False) == exact
        stats["larger comparisons"] += 1
    print("annulus", dict(stats))


def bessel_scale(z):
    return z.bessel_i(0, scaled=True)


def limits(m):
    value = arb(m)
    a = 1/value.root(3)
    span = int((8*(a*m*value.log()).sqrt()).ceil().unique_fmpz())
    dual = int((8*value.log()/a).ceil().unique_fmpz())
    return a, span, dual


def ring(m, stats, short=False):
    a, span, cutoff = limits(m)
    if short:
        span = max(1, span//64)
        cutoff = max(1, cutoff//64)
    pi = arb.pi()
    delta = bessel_scale(2*pi*m/a)
    assert delta > (a/m).sqrt()/16
    spatial = arb(0)
    naive = arb(0)
    root = arb(m).sqrt()
    nearby = band_counts(m, span, stats)
    assert m not in nearby
    for n, multiplicity in nearby.items():
        other = arb(n).sqrt()
        distance = (n-m)/(root+other)
        h = (-pi*distance**2/a).exp()*bessel_scale(2*pi*root*other/a)/delta
        spatial += multiplicity*h
        if n:
            naive += multiplicity*(arb(m)/n).sqrt().sqrt()*(-pi*distance**2/a).exp()
    shells = count_signed(cutoff)
    dual = arb(1)
    leading = arb(1)
    for k, multiplicity in enumerate(shells[1:], 1):
        if not multiplicity:
            continue
        z = 2*pi*arb(k*m).sqrt()
        weight = multiplicity*(-pi*a*k).exp()
        dual += weight*z.bessel_j(0)
        leading += weight*(2/(pi*z)).sqrt()*(z-pi/4).cos()
    result = a/delta*dual-spatial
    if short:
        return result
    stats["neighbor indices"] += 2*span
    stats["occupied neighbors"] += len(nearby)
    stats["dual indices"] += cutoff+1
    stats["occupied shells"] += sum(n != 0 for n in shells)
    stats["lost zero"] += int(abs(result-a/delta-8*positive(m, 4)) > arb(1)/2)
    stats["leading near"] += int(abs(2*pi*(a*m).sqrt()*leading-naive-result) < arb(1)/4)
    assert m >= 64
    tail = arb(m)**-7
    total = result+arb(0, tail)
    assert total.rad() < arb(1)/8
    integer = total.unique_fmpz()
    assert integer is not None
    return int(integer)


def recover():
    stats = Counter()
    direct_stats = Counter()
    depth = 4
    first = constant(3**depth, 7)
    step = 56*3**depth

    @lru_cache(None)
    def read(n):
        value = ring(n, stats)
        assert value == 8*positive(n, 4)
        assert value == band_counts(n, 0, direct_stats, False)[n]
        stats["sites"] += 1
        return value//8

    for m in (69, 77, 85, 93, 101, 117, 125, 1005, 4093, 5005):
        count = read(m)
        stats["short wrong"] += int(abs(ring(m, Counter(), True)-8*count) > arb(1)/2)

    rng = Random(7282)
    for _ in range(72):
        rows = [Row(first+step*rng.randrange(1, 15), step*rng.randrange(1, 4), d)
                for d in (3, 2, 1)]
        labels = word(rows, 6)
        packed = sum(weight*read(n) for n, weight in labels)
        expected = sum(weight*positive(n, 4) for n, weight in labels)
        assert packed == expected
        indices = []
        for row in rows:
            index = count = total = 0
            for j in range(row.width):
                hits = positive(row.start+j*row.step, 4)
                total += hits
                if hits % 2:
                    index ^= j+1
                    count += 1
            assert total < 64
            indices.append((count % 2, index))
        chosen = next((i for i, (odd, _) in enumerate(indices) if odd), 2)
        slot = indices[chosen][1]
        row = rows[chosen]
        i, n = select(rows, packed, 6)
        assert i == chosen and n == (row.start+(slot-1)*row.step if slot else None)
        stats["row "+str(i+1)] += 1
        if n:
            verified = proof(n, depth)
            assert verified == trial(n)
            stats["prime" if verified else "reject"] += 1
        else:
            stats["empty"] += 1
    assert stats["short wrong"] and stats["lost zero"]
    print("selection", dict(stats))
    print("zero width direct control", dict(direct_stats))


def physical():
    assert H == 332192840
    # Count both sides of the annulus plus the spectral range and origin.
    log_bound = arb(H)*arb(2).log()
    per_label = (16*log_bound.sqrt()+8*log_bound+4)*arb(2)**(arb(H)/3)
    positions = 2**23-3
    exponent = int((per_label*positions).log_base(2).ceil().unique_fmpz())
    assert exponent < 110_731_010
    print("all-position index ceiling exponent", exponent)


if __name__ == "__main__":
    with ctx.workprec(112):
        annulus_controls()
        recover()
        physical()
