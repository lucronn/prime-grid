"""Recover individual unary lifts and enumerate the scaled collision table."""

from collections import Counter, defaultdict
from math import gcd, isqrt


def horizontal(x):
    return 2*x*x+x


def vertical(v):
    return 9*v*v-2*v


def valuation(n):
    return (n & -n).bit_length()-1


def horizontal_inverse(word, s):
    x = 0
    for bit in range(s+7):
        if (horizontal(x) ^ word) >> bit & 1:
            x += 1 << bit
    if x >= 1 << (s+6):
        x -= 1 << (s+7)
    return x


def vertical_inverse(word, s):
    square = 9*word+1
    e = valuation(square)//2
    assert e <= s-9 and valuation(square) == 2*e
    odd = square >> (2*e)
    assert odd % 8 == 1
    root = 1
    for bit in range(3, s-e+9):
        if (root*root ^ odd) >> bit & 1:
            root += 1 << (bit-1)
    scale = 1 << s
    modulus = 256*scale
    bound = isqrt(9*3644*scale*scale)
    positive = root << e
    choices = (positive, -positive, modulus-positive, positive-modulus)
    found = [(u+1)//9 for u in choices if abs(u) <= bound and (u+1) % 9 == 0]
    assert len(found) == 1
    return found[0]


def counterexamples(s, stats):
    scale = 1 << s
    period = scale*scale
    x = -40*scale+scale//256
    left, right = horizontal(x), horizontal(x+64*scale)
    assert max(left, right) < 3644*period
    assert (right-left) % (64*scale) == 0
    assert (right//period-left//period) % 4 == 1
    stats["short horizontal"] += 1
    for e in range(s-8):
        u = 64*scale-9*(scale//256+(1 << e))
        other = 128*scale-u
        assert valuation(u) == valuation(other) == e
        assert (u+1) % 9 == (other+1) % 9 == 0
        assert (64*scale-u+1) % 9
        left, right = (vertical((a+1)//9) for a in (u, other))
        assert right < 3644*period and right//period-left//period == 1
        assert valuation(right-left) == s+e+8
        stats["short vertical"] += 1


def sampled_vertical(s, stats):
    scale = 1 << s
    bound = isqrt(9*3644*scale*scale)
    for e in range(s-8):
        first = next(w for w in range(1, 18, 2) if ((w << e)+1) % 9 == 0)
        origin, step = first << e, 18 << e
        for pivot in (-bound, -54*scale, 0, 64*scale, 128*scale, bound):
            k = (pivot-origin)//step
            for offset in range(-2, 4):
                u = origin+(k+offset)*step
                if abs(u) <= bound:
                    v = (u+1)//9
                    word = vertical(v) % (1 << (s+e+9))
                    assert vertical_inverse(word, s) == v
                    stats["sampled vertical"] += 1


def scaled_table():
    divisor = 9*256**2
    bound = isqrt(3644*divisor)
    table = defaultdict(list)
    for j in range(-bound, bound+1):
        if j % 9 == 4:
            block, key = divmod(j*j, divisor)
            table[key].append(block)
    assert sum(map(len, table.values())) <= 10_400
    return table


def channels(blocks, order):
    mask = 0
    for block in blocks:
        mask ^= 1 << (block % order)
    return mask


def collision_checks(stats):
    s = 9
    scale, period = 1 << s, 1 << (2*s)
    seen = set()
    for x in range(-43*scale, 43*scale+1):
        value = horizontal(x)
        if value >= 3644*period:
            continue
        word = value % (128*scale)
        assert word not in seen
        seen.add(word)
        recovered = horizontal_inverse(word, s)
        assert recovered == x and horizontal(recovered)//period == value//period
        stats["horizontal"] += 1
    regular = {}
    direct = defaultdict(list)
    for v in range(-21*scale, 21*scale+1):
        value = vertical(v)
        if value >= 3644*period:
            continue
        block, residue = divmod(value, period)
        direct[residue].append(block)
        e = valuation(9*v-1)
        if e <= s-9:
            word = value % (1 << (s+e+9))
            recovered = vertical_inverse(word, s)
            assert recovered == v
            assert residue not in regular
            regular[residue] = vertical(recovered)//period
            stats["regular vertical"] += 1
    table = scaled_table()
    buckets = {(key*(scale//256)**2-1)//9: blocks for key, blocks in table.items()}
    assert not (buckets.keys() & regular.keys())
    assert direct.keys() == buckets.keys() | regular.keys()
    sizes, patterns = Counter(), Counter()
    for residue, values in direct.items():
        if residue in regular:
            assert values == [regular[residue]]
            continue
        assert sorted(values) == sorted(buckets[residue])
        sizes[len(values)] += 1
        masks = tuple(channels(values, order) for order in (1, 2, 4))
        assert all(channels(buckets[residue], order) == m for order, m in zip((1, 2, 4), masks))
        one, two, four = masks
        assert one == two.bit_count() % 2 == four.bit_count() % 2
        assert two == (four & 3) ^ (four >> 2)
        patterns[masks] += 1
        stats["first visible 2P"] += not one and bool(two)
        stats["first visible 4P"] += not two and bool(four)
        stats["invisible 4P"] += not four
        for label, mask in zip(("P terms", "2P terms", "4P terms"), masks):
            stats[label] += mask.bit_count()
    print("scaled j count, buckets, nonsingletons",
          sum(map(len, table.values())), len(table), len(table)-sizes[1])
    print("bucket sizes", dict(sorted(sizes.items())))
    print("channel patterns", dict(sorted(patterns.items())))
    return direct


def probe_checks(direct, stats):
    scale = 512
    period = scale*scale
    horizontal_support = {horizontal(x) % period for x in range(-43*scale, 43*scale+1)
                          if horizontal(x) < 3644*period}
    vertical_support = {r for r, blocks in direct.items() if len(blocks) % 2}
    for op, starts in ((horizontal, (0, 24, 32, 40)), (vertical, (0, 12, 16, 19))):
        for depth in range(6):
            reference = None
            for tag, start in enumerate(starts):
                band = range(start*scale//32, (start+2)*scale//32)
                assert all(op(i)//period == tag for i in band)
                histogram = Counter(op(i) % (1 << depth) for i in band)
                if reference is None:
                    reference = histogram
                assert histogram == reference
                stats["balanced bands"] += 1
    supports = (horizontal_support, vertical_support)
    for source in supports:
        for target in supports:
            for sign in (-1, 1):
                for shift in (0, 1, 2, 3, 17, 2400, 128*scale, period-1):
                    overlap = sum((sign*r+shift) % period in target for r in source)
                    if source is target and sign == 1 and shift == 0:
                        assert overlap == len(source)
                    else:
                        assert overlap < min(len(source), len(target))
                        stats["nontrivial probes"] += 1
    for x in range(-43*scale, 43*scale+1):
        value = horizontal(x)
        if value < 3644*period:
            expanded = 9*value+1
            assert expanded == horizontal(-3*x-1)
            expected = expanded < 3644*period
            assert (expanded % period in horizontal_support) == expected
            stats["wrong horizontal offset"] += (9*value % period in horizontal_support) != expected
            stats["horizontal dilation"] += 1


def vertical_dilation(stats):
    scale = 1 << 15
    period = scale*scale
    samples = []
    requested = set()
    for e in range(3):
        first = next(w for w in range(1, 18, 2) if ((w << e)+1) % 9 == 0)
        for k in range(-10, 11):
            u = (first << e)+k*9*scale
            assert valuation(u) == e
            v = (u+1)//9
            value = vertical(v)
            expanded = 289*value+32
            assert expanded == vertical(2-17*v)
            requested.update((expanded % period, (expanded-32) % period))
            samples.append(expanded)
    parity = Counter()
    for v in range(-21*scale, 21*scale+1):
        value = vertical(v)
        if value < 3644*period and value % period in requested:
            parity[value % period] ^= 1
    for expanded in samples:
        expected = expanded < 3644*period
        assert parity[expanded % period] == expected
        stats["wrong vertical offset"] += parity[(expanded-32) % period] != expected
        stats["vertical dilation"] += 1


def conic_checks(stats):
    for p in (5, 7, 11, 13):
        symbol = 1 if pow(-8, (p-1)//2, p) == 1 else -1
        for modulus in (p, p*p):
            counts = Counter((x*x+8*u*u) % modulus
                             for x in range(modulus) for u in range(modulus))
            expected = (modulus//p)*(p-symbol)
            for target in range(modulus):
                if target % p:
                    assert counts[target] == expected
                    stats["unit conics"] += 1
            assert counts[0] != expected
            stats["nonunit control"] += 1

    odd, dyadic, k = 35, 16, 3
    for start in (0, 7, 35 << k):
        counts = Counter()
        for v in range(start, start+(odd << k)):
            if (9*v-1) % (1 << k) == 0:
                for x in range(-91, dyadic*odd-91):
                    counts[(horizontal(x)+vertical(v)) % (dyadic*odd)] += 1
        for t in range(dyadic*odd):
            if gcd(72*t+17, odd) == 1:
                assert counts[t] == (5+1)*(7+1)
                stats["combined wheel"] += 1
    assert 87*42*11*128 < 1 << 23
    assert 56*4*32768 < 1 << 23
    assert 166_096_395 % 6 == 3


def tail_row(t, s, k):
    period = 1 << (2*s)
    modulus = 128 << s
    assert 2*k >= s+7
    word = (t+pow(9, -1, modulus)) % modulus
    x = horizontal_inverse(word, s)
    quotient, remainder = divmod(9*(t-horizontal(x))+1, 1 << (2*k))
    if remainder or horizontal(x) >= 3644*period:
        return 0
    mask = 0
    for d in range(4):
        value = quotient+d*9*(period >> (2*k))
        if value >= 0:
            root = isqrt(value)
            if root*root == value:
                assert (root << k) % 9 in (1, 8)
                mask |= 1 << d
    return mask


def selected_rank_checks(stats):
    s = 27
    period = 1 << (2*s)
    for k in ((s+7)//2, s-8):
        bound = isqrt(9*3644*period) >> k
        tail = [((j << k)**2-1)//9 for j in range(-bound, bound+1) if (j << k) % 9 == 8]
        for d in range(4):
            if k == s-8:
                j = 16384-9*(1, 2, 1, -3)[d]
            else:
                j = 7+18*128*d
            assert (j << k) % 9 == 8
            b = ((j << k)**2-1)//9
            start = (3640+d)*period-b
            x = (isqrt(1+8*start)-1)//4+1
            for perturbation in (0, 1):
                t = horizontal(x)+b-d*period+perturbation
                assert 3640*period <= t < 3641*period
                expected = 0
                for shift in range(4):
                    target = t+shift*period
                    for other in tail:
                        if other <= target:
                            disc = 1+8*(target-other)
                            if isqrt(disc)**2 == disc:
                                expected ^= 1 << shift
                got = tail_row(t, s, k)
                assert got == expected
                stats["tail bits"] += 4
                stats["empty tails"] += got == 0
                stats["multiple translates"] += got.bit_count() > 1
    assert stats["empty tails"] and stats["multiple translates"]


if __name__ == "__main__":
    stats = Counter()
    for s in (9, 15, 21, 27):
        counterexamples(s, stats)
        if s > 9:
            sampled_vertical(s, stats)
    direct = collision_checks(stats)
    probe_checks(direct, stats)
    vertical_dilation(stats)
    conic_checks(stats)
    selected_rank_checks(stats)
    print(dict(stats))
    assert stats["first visible 2P"] and stats["first visible 4P"]
    assert stats["wrong horizontal offset"] and stats["wrong vertical offset"]
