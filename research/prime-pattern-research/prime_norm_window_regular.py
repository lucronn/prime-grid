"""Exact rotation of the even norm window, joint support costs and alias checks."""

from collections import Counter
from decimal import Decimal as D
from itertools import combinations, product
from math import isqrt, log2
from random import Random
from time import perf_counter, process_time

import numpy as np

from prime_norm_window_load import K_BITS, R, b, f
from prime_norm_window_origins import insert, interval, set_bits
from prime_norm_window_overlap import power, section_product
from prime_norm_window_translates import primes_through
from prime_norm_window_zero import FALSE, PAIR, RATE, selection, xor_sum


def first(w):
    return 36*w*w + 21*w


def pentagonal(h):
    return h*(3*h+1)//2


def terms(form, limit):
    bound = isqrt(limit)+1
    return [(j, form(j)) for j in range(-bound, bound+1) if form(j) < limit]


def rotate(x, v):
    w, h = (x-3*v)//2, 2*x+3*v
    signed = 6*h+1
    z = ((signed if signed % 4 == 1 else -signed)-1)//4
    return w, z


def orient(z):
    unsigned = 4*z+1
    assert unsigned % 3
    return unsigned if unsigned % 3 == 1 else -unsigned


def inverse(w, z):
    h = (orient(z)-1)//6
    assert (h-4*w) % 9 == 0
    v = (h-4*w)//9
    return 2*w+3*v, v


def coordinates():
    limit = 32768
    stats = Counter()
    physical = {(left+right, x, v) for x, left in terms(f, limit+1)
                for v, right in terms(b, limit+1)
                if (left+right) % 2 == 0 and left+right <= limit}
    levels = Counter(site[0] for site in physical)
    stats["empty"] = 1+limit//2-len(levels)
    stats["multiple"] = sum(count > 1 for count in levels.values())
    cap = 27*limit//2
    rotated = set()
    for w, left in terms(first, cap+1):
        for z, right in terms(f, cap+1):
            total = left+right
            if total > cap:
                continue
            if total % 27:
                stats["unmatched"] += 1
                continue
            x, v = inverse(w, z)
            assert rotate(x, v) == (w, z)
            t = 2*(total//27)
            assert t == f(x)+b(v)
            rotated.add((t, x, v))
            stats["wrong carry"] += left//27+right//27 != t//2
            stats["minus" if orient(z) != 4*z+1 else "plus"] += 1
    assert rotated == physical
    projected = set()
    for w, left in terms(lambda j: first(j)//3, cap//3+1):
        for h, right in terms(pentagonal, cap//3+1):
            s = left+right
            assert (s % 9 == 0) == ((h-4*w) % 9 == 0)
            if s > cap//3 or s % 9:
                continue
            v = (h-4*w)//9
            projected.add((2*(s//9), 2*w+3*v, v))
    assert projected == physical
    pivots = {}
    for c in range(9):
        allowed = [d for d in range(27) if (first(c)+f(d)) % 27 == 0]
        assert len(allowed) == 2
        assert insert(pivots, sum(1 << d for d in allowed))
        assert {orient(d) == 4*d+1 for d in allowed} == {True, False}
        for bits in range(1, 10):
            width = 1 << bits
            for d in allowed:
                left = {(first(9*i+c)//27) % width for i in range(width)}
                right = {(f(27*i+d)//27) % width for i in range(width)}
                assert len(left) == len(right) == width
                stats["permutations"] += 2
    assert all(stats[key] for key in ("empty", "multiple", "plus", "minus", "wrong carry"))
    print("rotation", len(physical), len(pivots), dict(stats))


def deletion():
    stats = Counter()
    for ell in range(44):
        for odd in (1, 3, 5, 7, 11):
            # Choose q of the specified valuation congruent to -1 modulo 9.
            q = (odd + 2*((-pow(2, -ell, 9)-odd)*5 % 9)) << ell
            assert (q+1) % 9 == 0
            v = (q+1)//9
            # Solve f(x)+b(v) = -2/9 mod 2^48 so N = 1 mod 2^51.
            x = 0
            for j in range(48):
                x += ((9*(f(x)+b(v))+2) >> j & 1) << j
            assert (72*(f(x)+b(v))+16) % 2**51 == 0
            w, z = rotate(x, v)
            assert inverse(w, z) == (x, v)
            h = 2*x+3*v
            for a in (1, 2, 3, 20, 38, 39, 43):
                omit = not (q % (1 << a))
                assert omit == ((3*h+1) % (1 << a) == 0)
                assert omit == (orient(z) != 4*z+1 and z % (1 << (a-1)) == 0)
                stats["tests"] += 1
                stats["omitted"] += omit
                stats["wrong sign"] += omit != ((3*h-1) % (1 << a) == 0)
    print("deletion", dict(stats))


def matched_rows(cap, modulus, odd, target, sigma, omit=0):
    inv = pow(27*odd, -1, modulus)
    left, right = [0]*9, [0]*9
    for w, value in terms(first, 27*cap):
        left[w % 9] ^= power((-1 + inv*(27*target-value)-sigma) % modulus)
    classes = {-first(c) % 27: c for c in range(9)}
    for z, value in terms(f, 27*cap):
        if value % 27 not in classes:
            continue
        if omit and orient(z) != 4*z+1 and z % (1 << (omit-1)) == 0:
            continue
        right[classes[value % 27]] ^= power((sigma-inv*value) % modulus)
    return list(zip(left, right))


def coefficient(rows, order, width=1):
    return xor_sum(section_product(left, right, order, width) for left, right in rows)


def guarded_bands():
    stats = Counter()
    for width in (4, 8, 16):
        period, odd, n = 256*width, 25, 4
        target = period//2
        while (144*(target+period)+17) % 25 != 5:
            target += 1
        inv = pow(27*odd, -1, period)
        order = period-1-(n-1)*width
        xs, vs = terms(f, 2*period), terms(b, 2*period)
        physical = []
        for x, left in xs:
            for v, right in vs:
                if (left+right) % 2:
                    continue
                offset = (left+right)//2-target
                assert not (-width*odd < offset-period <= (n-1)*width*odd
                            and (offset-period) % odd == 0)
                if -width*odd < offset <= (n-1)*width*odd and offset % odd == 0:
                    w, z = rotate(x, v)
                    physical.append((w, z, offset//odd))
        cells = {}
        for w, z, index in physical:
            key = (w % width, z % width)
            u, v = 24*w+7, 4*z+1
            for old_u, old_v, old_index in cells.setdefault(key, []):
                du, dv = u-old_u, v-old_v
                assert du % (24*width) == dv % (4*width) == 0
                assert du*(2*old_u+du)+2*dv*(2*old_v+dv) == 432*odd*(index-old_index)
                stats["lines"] += 1
                stats["axis"] += du*dv == 0
            cells[key].append((u, v, index))
        for sigma in range(width):
            for omit in (0, 2, 3):
                rows = matched_rows(period, period, odd, target, sigma, omit)
                direct = coefficient(rows, order, width)
                predicted = 0
                for w, z, index in physical:
                    if omit and orient(z) != 4*z+1 and z % (1 << (omit-1)) == 0:
                        continue
                    s = (sigma-inv*f(z)) % width
                    predicted ^= interval(s, -index % width)
                assert direct == predicted
                exact = sum(index % width == 0 for w, z, index in physical
                            if not omit or orient(z) == 4*z+1 or z % (1 << (omit-1)))
                assert direct.bit_count() % 2 == exact % 2
                stats["sections"] += width
                stats["odd"] += direct.bit_count()
    print("guarded", dict(stats))


def wide_rows(scale, cap, modulus, odd, start, period, selector):
    """Make the wider single product with all desired translates on its left."""
    inv = pow(scale*odd, -1, modulus)
    form = first if scale == 27 else lambda w: first(w)//3
    other = f if scale == 27 else pentagonal
    left = xor_sum(power((-1+inv*(scale*(start+d*period)-u)) % modulus)
                   for _, u in terms(form, scale*cap) for d in selector)
    right = xor_sum(power((-inv*v) % modulus) for _, v in terms(other, scale*cap))
    return [(left, right)]


def tags():
    stats = Counter()
    for odd in (1, 3, 5, 7):
        period, width, n = 64, 2, 4
        stride = odd*width
        cap = 4*period
        sites = Counter((u+v)//2 for _, u in terms(f, 2*cap) for _, v in terms(b, 2*cap)
                        if (u+v) % 2 == 0)
        lifted = Counter()
        for x, u in terms(f, 4*cap):
            for v, value in terms(b, 4*cap):
                total = u+value
                if total % 2 or total >= 4*cap:
                    continue
                w, z = rotate(x, v)
                if max(first(w), f(z)) < 27*cap:
                    lifted[total//2] += 1
        assert all(sites[j] == lifted[j] for j in range(cap))
        for target in (1, 7, 15, 20):
            assert target+(n-1)*stride < period
            # At this small width explicitly debit all aliases in the narrow ring.
            order = period-1-(n-1)*width
            rows = matched_rows(cap, cap, odd, target, 0)
            tag_orders = [order, order+width, order+2*width, order+period, order+2*period]
            narrow = sum(coefficient(rows, j) << i for i, j in enumerate(tag_orders))
            truth = folded = old_clips = 0
            for d in range(4):
                for rank in range(n):
                    label = target+d*period+rank*stride
                    word = 1 | ((4*n-1) ^ (rank+n*(d*odd % 4))) << 1
                    if sites[label] % 2:
                        truth ^= word
                    if (lifted[label]+lifted[label+cap]) % 2:
                        folded ^= word
                    if (sites[label]+sites[label+cap]) % 2:
                        old_clips ^= word
                    stats["endpoints"] += rank in (0, n-1) and bool(sites[label])
            assert narrow == folded
            stats["aliases"] += narrow != truth
            stats["different clips"] += narrow != old_clips
            for scale, mult in ((9, 128), (27, 256)):
                modulus = mult*period
                order = modulus-1-(n-1)*width
                all_rows = wide_rows(scale, cap, modulus, odd, target, period, range(4))
                wide = coefficient(all_rows, order)
                for bit in range(2):
                    wide |= coefficient(all_rows, order+(width << bit)) << (1+bit)
                    selected = [d for d in range(4) if not ((odd*d % 4) >> bit & 1)]
                    subrows = wide_rows(scale, cap, modulus, odd, target, period, selected)
                    wide |= coefficient(subrows, order) << (3+bit)
                assert wide == truth
                stats["wide bits"] += 5
    assert stats["endpoints"] and stats["aliases"] and stats["different clips"]
    print("tags", dict(stats))


def subspace_unions(words, dimension):
    """Enumerate binary reduced row echelon bases and OR their support masks."""
    for leading in combinations(range(len(words)), dimension):
        rows = []
        for pivot in leading:
            choices = [words[pivot]]
            for index in range(pivot+1, len(words)):
                if index not in leading:
                    choices += [entry ^ words[index] for entry in choices]
            rows.append(choices)
        for basis in product(*rows):
            union = 0
            for support in basis:
                union |= support
            yield union


def joint_costs():
    stats = Counter()
    width = 1024
    sums = [0]
    for j in range(width):
        sums.append(sums[-1]+(width >> j.bit_count()))
    for b1 in range(width//2+1):
        for a1 in range(b1+1):
            assert 2*sums[a1+b1] <= sums[a1]+2*sums[b1]
            stats["induction"] += 1
    for bits in range(1, 8):
        size = 1 << bits
        words = [0]*size
        removed = [0]*bits
        column = 0
        for s in range(size):
            for w in range(size):
                if w & ~s:
                    continue
                for j in set_bits(interval(s, s-w)):
                    words[j] |= 1 << column
                for g in range(1, bits+1):
                    if (s+1) % (1 << g) == 0:
                        removed[g-1] |= 1 << column
                column += 1
        assert column == 3**bits
        for g in range(1, bits+1):
            lost = removed[g-1]
            assert lost.bit_count() == 2**g * 3**(bits-g)
            union = 0
            for d in range(1, size+1):
                j = d-1
                index = ((j << g) % size) | ((2**g-1) ^ (j >> (bits-g)))
                union |= words[index]
                minimum = sums[d]*size//width
                assert union.bit_count() == minimum
                assert (union & lost).bit_count() == min(minimum, lost.bit_count())
                stats["sharp"] += 1
        if bits > 3:
            continue
        for d in range(1, size+1):
            best = [2*column]*(bits+1)
            for union in subspace_unions(words, d):
                total = 2*union.bit_count()
                best[0] = min(best[0], total)
                for g, lost in enumerate(removed, 1):
                    best[g] = min(best[g], total-(union & lost).bit_count())
                stats["subspaces"] += 1
            minimum = sums[d]*size//width
            assert best[0] == 2*minimum
            assert best[1:] == [2*minimum-min(minimum, u.bit_count()) for u in removed]
            stats["overcount"] += best[0] < 2*d*size
    print("joint costs", dict(stats))


def basis_costs():
    stats = Counter()
    for bits in range(1, 5):
        size = 1 << bits
        points = [(s, w) for s in range(size) for w in range(size) if not w & ~s]
        words = [sum(1 << i for i, (s, w) in enumerate(points) if not (w & ~j or j & ~s))
                 for j in range(size)]
        encoded = [0]
        for word in words:
            encoded += [value ^ word for value in encoded]
        for g in range(1, bits+1):
            removed = sum(1 << i for i, (s, w) in enumerate(points) if (s+1) % 2**g == 0)
            bounds = [2*size - (size >> (g-(j % 2**g).bit_count())) for j in range(size)]
            best = [0]
            for bound in bounds:
                best += [max(x, bound) for x in best]
            costs = []
            for key, mask in enumerate(encoded[1:], 1):
                weight = 2*mask.bit_count()-(mask & removed).bit_count()
                assert weight >= best[key]
                costs.append((weight, key))
            pivots = {}
            profile = [cost for cost, key in sorted(costs) if insert(pivots, key)]
            assert profile == sorted(bounds)
            assert sum(profile) == 2*size**2 - 3**g * 4**(bits-g)
            stats["probes"] += len(costs)
            stats["ranks"] += size
    print("basis costs", dict(stats))


def boundary_corrections():
    # P is a small dyadic unit. Move the central bin close to the origin.
    stats = Counter()
    for unit in (4, 8, 16):
        central = 128*unit
        clip = central+14*unit
        left = [u for _, u in terms(lambda w: first(w)//3, clip)]
        right = [v for _, v in terms(pentagonal, clip)]
        plain = Counter(u+v for u in left for v in right)
        main = Counter((u+v) % central for u in left for v in right)
        low = Counter((u+v) % (32*unit) for u in left if u < 15*unit
                      for v in right if v < 15*unit)
        rev_left = [clip-1-u for u in left if clip-1-u < 28*unit]
        rev_right = [clip-1-v for v in right if clip-1-v < 28*unit]
        high = Counter((u+v) % (64*unit) for u in rev_left for v in rev_right)
        short = Counter((u+v) % (32*unit) for u in rev_left for v in rev_right)
        for delta in range(1, 14*unit):
            target = 28*unit-2-delta
            assert main[delta] == plain[central+delta]+low[delta]+high[target]
            stats["sums"] += 1
            stats["low necessary"] += low[delta] % 2
            stats["high necessary"] += high[target] % 2
            stats["short wrap"] += (high[target]-short[target]) % 2
    assert stats["low necessary"] and stats["high necessary"] and stats["short wrap"]
    print("boundary corrections", dict(stats))


def shifted_clips():
    stats = Counter()
    for unit, multiple in ((256, 16), (1024, 16), (1024, 64)):
        central = multiple*unit
        assert central % 3 == 1
        shifts = [9*(3-d)*unit//2 for d in range(4)]
        for delta in range(1, unit//4, 2):
            if (central+delta) % 9:
                continue
            ranks = [central+delta+18*i for i in range(4)]
            top = ranks[-1]+shifts[0]
            reverse_cap = top-central+54
            assert 2*reverse_cap-(top-central) < 16*unit
            left = terms(lambda j: first(j)//3, top+1)
            right = terms(pentagonal, top+1)
            for cut in (0, 3):
                active = [v for h, v in right if not cut or (3*h+1) % 2**cut]
                right_mod = Counter(v % central for v in active)
                right_rev = Counter((top-v) % (16*unit) for v in active if top-v <= reverse_cap)
                exact = set(active)
                assert len(active) == len(exact)
                for rank in ranks:
                    target = rank+shifts[0]
                    rev = 2*top-target-central
                    parts = []
                    for shift in shifts:
                        ordinary = sum(target-shift-u in exact for _, u in left)
                        folded = sum(right_mod[(target-shift-u) % central] for _, u in left
                                     if shift+u <= top)
                        high = sum(right_rev[(rev-top+shift+u) % (16*unit)] for _, u in left
                                   if 0 <= top-shift-u <= reverse_cap)
                        low = sum(target-shift-central-u in exact for _, u in left)
                        fixed = sum(first(w)+2 == target-shift-central for w, _ in left) if not cut else 0
                        assert low % 2 == fixed % 2
                        assert ordinary+low+high == folded
                        stats["fixed"] += fixed
                        stats["lower"] += low
                        stats["upper"] += high
                        parts.append((ordinary, folded, high, fixed))
                    for mask in range(1, 16):
                        direct, circular, upper, diagonal = (
                            sum(parts[d][j] for d in set_bits(mask)) % 2 for j in range(4))
                        assert direct == circular ^ upper ^ diagonal
                        stats["queries"] += 1
                        stats["missed upper"] += upper
                        stats["missed fixed"] += diagonal
    assert stats["missed upper"] and stats["missed fixed"]
    print("shift then clip", dict(stats))


def multiply(left, right):
    result = 0
    while right:
        if right & 1:
            result ^= left
        left <<= 1
        if left >> 19:
            left ^= 0x80027
        right >>= 1
    return result


def evaluate(coefficients, point):
    value = 0
    for coefficient in reversed(coefficients):
        value = multiply(value, point) ^ coefficient
    return value


def compact_hash():
    # Since 19 is prime, Frobenius closure and no linear factor suffice.
    root = 2
    for _ in range(19):
        root = multiply(root, root)
    assert root == 2 and 0x80027.bit_count() % 2
    rng = Random(269)
    matrix = [rng.getrandbits(19) for _ in range(5)]
    shifts = [xor_sum(matrix[i] for i in set_bits(h)) for h in range(32)]
    coefficients = [rng.getrandbits(19) for _ in range(142)]
    inputs = rng.sample(range(2**19), 142)
    values = [evaluate(coefficients, x) for x in inputs]
    determinant = 1
    for i, x in enumerate(inputs):
        for y in inputs[:i]:
            determinant = multiply(determinant, x ^ y)
    assert determinant
    # An independent divided-difference interpolation recovers every image.
    differences = values.copy()
    for level in range(1, len(inputs)):
        for j in range(len(inputs)-1, level-1, -1):
            divisor = inputs[j] ^ inputs[j-level]
            inverse = divisor
            for _ in range(17):
                inverse = multiply(multiply(inverse, inverse), divisor)
            inverse = multiply(inverse, inverse)
            assert multiply(divisor, inverse) == 1
            differences[j] = multiply(differences[j] ^ differences[j-1], inverse)
    for x, value in zip(inputs, values):
        newton = 0
        for j in range(len(inputs)-1, -1, -1):
            newton = multiply(newton, x ^ inputs[j]) ^ differences[j]
        assert newton == value
    stats = Counter()
    for mixed, value in zip(inputs, values):
        for hi in range(32):
            lo = mixed ^ shifts[hi]
            bucket = hi ^ (value & 31)
            recovered = bucket ^ (value & 31)
            assert recovered == hi and mixed ^ shifts[recovered] == lo
            stats["round trips"] += 1
            stats["raw tag errors"] += lo != mixed
    for hi in range(1, 8):
        for lo in range(8):
            hits = sum(xor_sum(cols[i] for i in set_bits(hi)) == lo
                       for cols in product(range(8), repeat=3))
            assert hits == 64
            stats["collision laws"] += 1
    risk = D(141)*128*(D(".0175691")+D(1)/8)/2**20
    net = D(".51365045")-risk
    assert net > D(".51119")
    queries = 32+8*19
    extra = (19*(142+5)+8*96*5+7)//8
    print("hash", dict(stats), "debit, net, queries, bytes, seconds/bit",
          float(risk), float(net), queries, extra, float(D("546392.8838216")/queries))


def binary_mask(seed, check):
    rng = Random(seed)
    size = 2**19
    mixed = np.arange(size, dtype=np.uint32)
    columns = [rng.getrandbits(19) for _ in range(5)]
    shifts = np.array([xor_sum(columns[i] for i in set_bits(j)) for j in range(32)],
                      dtype=np.uint32)
    allowed = np.bitwise_count(mixed) <= 7
    count = int(allowed.sum())
    table = np.zeros(size, dtype=np.uint8)
    table[allowed] = np.frombuffer(rng.randbytes(count), dtype=np.uint8) & 31
    if check:
        coefficients = table.copy()
    for bit in range(19):
        halves = table.reshape(-1, 2, 1 << bit)
        halves[:, 1] ^= halves[:, 0]
    if check:
        for point in rng.sample(range(size), 64):
            active = (mixed & point) == mixed
            assert table[point] == np.bitwise_xor.reduce(coefficients[active])
    checksum = 0
    selected = set(rng.sample(range(32), 8))
    for bucket in range(32):
        hi = table ^ bucket
        entries = (hi.astype(np.uint32) << 19) | (mixed ^ shifts[hi])
        checksum += int(entries.sum(dtype=np.uint64))
        if check:
            recovered = (entries & (size-1)) ^ shifts[entries >> 19]
            assert np.array_equal(recovered, mixed)
            assert np.all((entries >> 19) ^ table[recovered] == bucket)
        if bucket in selected:
            for bit in range(19):
                chosen = entries.reshape(-1, 2, 1 << bit)[:, 1]
                assert chosen.size == size//2
                checksum += int(chosen.sum(dtype=np.uint64))
    return count, checksum


def mask_pilot():
    checked = 0
    for bits in range(1, 5):
        size = 1 << bits
        for degree in range(bits):
            evaluations = [sum(1 << m for m in range(size)
                               if m & ~x == 0 and m.bit_count() <= degree)
                           for x in range(size)]
            syndromes = [0]
            for vector in evaluations:
                syndromes += [s ^ vector for s in syndromes]
            distance = min(j.bit_count() for j in range(1, 1 << size) if not syndromes[j])
            assert distance == 2**(degree+1)
            checked += len(syndromes)-1
    count, _ = binary_mask(269, True)
    print("binary masks", checked, "subset tests,", count, "coefficient bytes")
    for seed in (270, 271, 272):
        start, cpu = perf_counter(), process_time()
        result = binary_mask(seed, False)
        print("mask pilot", seed, result, "wall, cpu", perf_counter()-start, process_time()-cpu)


def reflection():
    stats = Counter()
    limit = 40000
    for w, left in terms(lambda j: first(j)//3, limit):
        for h, right in terms(pentagonal, limit):
            s = left+right
            if s >= limit or (16*s+17) % 3 != 1:
                continue
            q = h-4*w-1
            assert q % 3 == 0
            other_w, other_h = w+q//3, h-2*q//3
            assert first(other_w)//3+pentagonal(other_h) == s
            assert other_h-4*other_w-1 == -q
            assert (other_h == h) == (s == first(w)+2 and h == 4*w+1)
            stats["points"] += 1
            stats["fixed"] += other_h == h
            stats["lost at clip"] += max(first(other_w)//3, pentagonal(other_h)) >= limit//2 > max(left, right)
    assert stats["lost at clip"] and stats["fixed"]
    print("reflection", dict(stats))


def aliases():
    guards = [p for p in primes_through(165229) if p > 4096 and p % 8 in (5, 7)]
    assert len(guards) == 7284
    for multiple in (8, 16, 32):
        used = set()
        required = []
        raw = 0
        for j in range(-32769, 32825):
            if not any((j-9*d) % (2*multiple) == 0 and j != 9*d for d in range(4)):
                continue
            raw += 1
            if j <= 26 and (2+2*j) % 3 == 1:
                continue
            required.append(j)
        if multiple == 8:
            assert len(required) > len(guards)
        else:
            available = list(reversed(guards))
            for j in required:
                skipped = []
                p = available.pop()
                while any((j-9*d) % p == 0 for d in range(4)):
                    skipped.append(p)
                    p = available.pop()
                available.extend(skipped)
                assert len(skipped) <= 4 and p not in used
                used.add(p)
                square = p*p
                shift = 8*pow(2, 2*R-18, square)
                base = (p-j*shift) % square
                assert (base+j*shift) % square == p
                assert all((base+9*d*shift) % p for d in range(4))
        print("period", multiple, "raw, cancelled, required, assigned",
              raw, raw-len(required), len(required), len(used))


def estimates():
    h = K_BITS-1
    mu = 4*32768*RATE
    net, _ = selection(mu, PAIR, 56, 6, FALSE)
    seconds = (D(31557600)-75*86400-4*56*4700-D(".0010003")*7340032
               -1-D("2444125.938668")-D("2555016.357668"))
    assert seconds > 19018314
    mean = 24*4*32768*.9999847023904
    for cutoff in (20, 38, 39):
        g = cutoff-1
        print("cutoff", cutoff, "net by union", float(net-D(7340032)/2**cutoff),
              "incidence, union savings", .5*.75**g, .5*(2/3)**g)
    print("full", float(net), float(seconds), "log2 load",
          log2(mean)+h*log2(1.5), log2(mean)+h)
    print("ratios to best singular", .5/(9/40), (2/3)/(16/39))


if __name__ == "__main__":
    coordinates()
    deletion()
    guarded_bands()
    tags()
    joint_costs()
    basis_costs()
    boundary_corrections()
    shifted_clips()
    compact_hash()
    mask_pilot()
    reflection()
    aliases()
    estimates()
