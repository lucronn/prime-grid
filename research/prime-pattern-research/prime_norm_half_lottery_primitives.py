"""Exact orbit differences, six horizontal masks and an inverse floor reader."""

from collections import Counter
from functools import reduce
from itertools import islice
from operator import xor
from statistics import median
from time import process_time_ns

import numpy as np

from pell import floor_sum
from prime_norm_half_lottery_boundary import pack, six
from prime_norm_half_lottery_corners import (
    concatenated, floor_parity, moment_rows, raw, shared_calibration, transform, weighted,
)
from prime_norm_half_lottery_doubling import low_roots
from prime_norm_half_lottery_lifts import rotation, simple
from prime_norm_half_lottery_pool import binary_rank
from prime_norm_half_lottery_sections import inside, reflect, terminal_bit
from prime_norm_half_lottery_sines import prescribed
from prime_norm_half_lottery_toggles import direct
from prime_norm_half_lottery_unpaired import conic, graph


def moments(z):
    return pack((z+1) & j == j for j in range(2, 6))


MAIN = tuple(moments(z) for z in range(8))
MASKS = tuple(tuple(six(MAIN[z], MAIN[(z+cut) % 8] if odd else None)
                    for z in range(8)) for odd in range(2) for cut in range(2))


def horizontal(n, r, cut):
    return MASKS[2*(r % 2)+cut][(-n+2*r+4) % 8]


def weight(x, y, size):
    if size//2 <= y < 8*size-size//2:
        return 0
    n, r = divmod(x-1, size)
    return horizontal(n, r, int(r < (size-2)//3))


def origin(q):
    y = simple(56, 21, 2, 0, q)
    return -(4*y+1)*pow(3, -1, q) % q, y


def advance(x, y, q, reciprocal):
    return ((-47*x-16*y-11)*reciprocal % q,
            (12*x-47*y-17)*reciprocal % q)


def orbit(q):
    x, y = origin(q)
    reciprocal = pow(49, -1, q)
    for _ in range(q):
        yield x, y
        x, y = advance(x, y, q, reciprocal)
    assert (x, y) == origin(q)


def interval_checks(values, expected, stats):
    """Literal reflected words, high folding, binary differences and endpoints."""
    q = len(values)
    assert reduce(xor, values) == expected
    folded = values
    for k in range(1, (q.bit_length()-1)//2+1):
        t = 1 << k
        n = q//t
        folded = bytearray(a ^ b for a, b in zip(folded, folded[n:]))
        joint = bytearray(x ^ folded[(1-i) % n] for i, x in enumerate(folded))
        psi = bytearray(n)
        for i in range(1, n):
            psi[i] = psi[i-1] ^ joint[i]
        assert psi[-1] == joint[0] and psi[1:] == psi[:0:-1]
        differences = joint
        for level in range(k-1):
            step = 1 << level
            differences = bytearray(x ^ differences[i-step] for i, x in enumerate(differences))
        result = 0
        used = bytearray(n)
        for i in range(0, n, t):
            words = [i]
            for level in reversed(range(k)):
                words += [((1 << level)-s) % n for s in words]
            literal = omitted = 0
            for s in words:
                assert not used[s]
                used[s] = 1
                omitted ^= values[s]
                for index in range(s, q, n):
                    literal ^= values[index]
            through = reduce(xor, (joint[i-a] for a in range(t//2)))
            assert literal == through == differences[i] == psi[i] ^ psi[i-t//2]
            stats["children"] += 1
            stats["omitted aliases"] += omitted != literal
            result ^= literal
        assert all(used)
        assert result == expected == psi[0] ^ psi[n//2]
        stats["words"] += n
        stats["lifts"] += q
        stats["endpoints"] += 1
        stats["lower alone fails"] += psi[0] != result


def orbit_tests():
    single, packed = Counter(), Counter()
    for j in range(6, 17, 2):
        q = 1 << j
        points = list(orbit(q))
        roots = graph(q)
        bits = bytearray(q)
        for i, (x, y) in enumerate(points):
            assert x == -roots[y] % q
            assert reflect(x, y, -1, q) == points[-i]
            assert reflect(x, y, 1, q) == points[(1-i) % q]
            bits[i] = inside(x, y, q)
        expected = direct(j-1, prescribed(j-1), Counter())[0][0]
        interval_checks(bits, expected, single)
        if j >= 8:
            assert terminal_bit(1 << (j//2-1), False) == expected
    print("first orbit", dict(single))

    for h in range(5, 16, 2):
        size = 1 << h
        q = 8*size
        target = prescribed(h)
        direct_bits = pack(direct(h, target, Counter())[0])
        roots = [low_roots(size, e, np.array([target]))[1][0] for e in range(2)]
        bits = bytearray(q)
        parity = [0]*4
        for i, (x, y) in enumerate(orbit(q)):
            bits[i] = weight(x, y, size)
            if size//2 <= y < q-size//2:
                assert bits[i] == 0
                continue
            index = (y+size//2) % q
            z, other = ((int(root[index])+size//2) % q for root in roots)
            assert z == (-x+size*(1-2*y)) % q
            main = MAIN[z//size]
            both = main ^ MAIN[other//size] if y % 2 else 0
            assert bits[i] == main | ((both & 3) << 4)
            n, r = divmod(x-1, size)
            parity[y % 4] ^= n % 2
            no_shear = MASKS[2*(y % 2)+int(r < (size-2)//3)][(-x % q)//size]
            packed["missing shear"] += no_shear != bits[i]
            packed["missing cut"] += horizontal(n, r, 0) != bits[i]
            packed["rows"] += 1
        assert parity == [1, 0, 0, 0]
        interval_checks(bits, direct_bits, packed)
    print("six orbit", dict(packed))


def inverse_rows(m, verify=None):
    """Traverse the limiting graph and recenter each horizontal residue once."""
    size = 2*m*m
    q = 8*size
    stride = 2*m
    for v, y in rotation(-pow(3, -1, q), stride):
        x = -v % q
        a = (-(12*x+1)*pow(16*y+3, -1, 8*m)+4*m) % (8*m)
        start, r = divmod(x-1, stride)
        b = ((y+size//2)//stride-a*start) % (8*m)
        if verify is not None:
            for i in range(m):
                xx = 1+r+stride*i
                yy = (y+stride*a*(i-start)) % q
                assert conic(-xx, yy) % q == 0
                d = (yy+size//2)//size % 8
                assert (a*i+b)//m % 8 == d
                assert conic(-xx+size*(1+4*r)*d, yy-d*size) % q == 0
                verify["lifts"] += 1
                verify["missing curvature"] += (a*i+b-4*m*(i-start))//m % 8 != d
        yield r, a, b


def inverse_six(h, stats=None, verify=None):
    m = 1 << (h//2)
    left = (2*m*m-2)//3
    value = 16
    for r, a, b in inverse_rows(m, verify):
        u, v, w, z, _, _ = concatenated(m, -a, b+(m-1)*a, None, stats)
        value ^= u | (v << 1) | (w << 2) | (z << 3)
        if r % 2:
            value ^= (u << 2) | (v << 3)
            first = (left-r+2*m-1)//(2*m)
            start = b+a*first
            value ^= floor_parity(m-first, m, a, start, stats) << 4
            value ^= floor_parity(m-first, 2*m, a, start, stats) << 5
    return value


def reference(h, stats=None):
    return pack(shared_calibration(h, prescribed(h), Counter() if stats is None else stats))


def inverse_tests():
    checks = Counter()
    ranks = []
    for h in range(5, 24, 2):
        old, new = Counter(), Counter()
        expected = reference(h, old)
        value = inverse_six(h, new, checks if h <= 15 else None)
        assert expected == value, (h, expected, value)
        assert new["calls"] == 10*(1 << (h//2))
        if h <= 15:
            assert value == pack(direct(h, prescribed(h), Counter())[0])
        ranks.append(value | 64)
        print("inverse", h, f"{value:06b}"[::-1], "rank", binary_rank(ranks),
              "calls", new["calls"], "divisions", old["divisions"], new["divisions"])
    print("inverse controls", dict(checks))


def negative_prefix():
    checks = Counter()
    for h in range(5, 16, 2):
        size = 1 << h
        roots = [0]*(4*size)
        for y in range(4*size):
            roots[(24*y*y+9*y) % (4*size)] = y
        total = 0
        for t in range((size+1)//3):
            x = -2*t
            y = roots[(-18*x*x-3*x-1) % (4*size)]
            d = (y+size//2)//size % 4
            total ^= d
            checks["inputs"] += 1
        expected = pack(direct(h, prescribed(h), Counter())[0]) >> 4
        assert total ^ ((total & 1) << 1) == expected
        checks["omitted last"] += d != 0
    print("negative prefix", dict(checks))


def paired_inputs(m, verify=None):
    """Two horizontal rows, with a second full period only on odd rows."""
    n = 2*m
    size = n*m
    q = 8*size
    gap = m//2
    left = (size-2)//3
    points = rotation(-pow(3, -1, q), n)
    for v, y in islice(points, gap):
        x = -v % q
        a = -(12*x+1)*pow(16*y+3, -1, 16*n) % (16*n)
        # The second Taylor coefficient is 2/(16*y+3)^3 modulo 64.
        bend = 2*pow(16*(y % 2)+3, -3, 32) % 64
        other_y = (y+a*gap+bend*gap*gap) % q
        other_a = (a+bend*m) % (8*n)
        odd = (x-1) % 2
        offsets, shifts = [], []
        for xx, yy, slope in ((x, y, a), (x+gap, other_y, other_a)):
            origin_index, r = divmod(xx-1, m)
            assert slope % n == a % n
            starts = [0]
            if odd:
                starts.append((left-r+m-1)//m-n)
            for start in starts:
                delta = start-origin_index
                b = ((yy+size//2)//m+slope*delta+3*n*(delta % 8)**2) % (8*n)
                corrected = (slope+6*n*(delta % 8)) % (8*n)
                offsets.append(b)
                shifts.append(corrected//n)
                if verify is None:
                    continue
                verify["shifted" if start else "main"] += 1
                for i in range(n):
                    t = r+m*(i+start)
                    root = simple(24, 9, 18*(t+1)**2+3*(t+1)+1, t % 2, q)
                    d = (root+size//2)//size % 8
                    assert ((corrected*i+b)//n+3*i*i) % 8 == d
                    if start:
                        assert (t < 0) == (t % size >= left)
                    verify["period terms"] += 1
        yield a % n, offsets, shifts


def paired_six(h, stats=None, verify=None):
    m = 1 << (h//2)
    stats = Counter() if stats is None else stats
    value = 16
    for slope, offsets, shifts in paired_inputs(m, verify):
        states = moment_rows(2*m, slope, offsets, stats, shifts)
        if len(states) == 2:
            value ^= pack(weighted(states[0] ^ states[1], 0))
        else:
            main = pack(weighted(states[0] ^ states[2], 0))
            shifted = pack(weighted(states[1] ^ states[3], 0))
            value ^= main ^ ((main & 3) << 2) ^ (((main ^ shifted) & 3) << 4)
    return value


def paired_tests():
    verify = Counter()
    for h in range(5, 24, 2):
        old, new = Counter(), Counter()
        expected = reference(h, old)
        result = paired_six(h, new, verify if h <= 15 else None)
        assert result == expected, (h, result, expected)
        assert new["slopes"] == old["slopes"] == 1 << (h//2-1)
        print("paired", h, "levels", new["levels"], "divisions", old["divisions"], new["divisions"])
    print("paired controls", dict(verify))


def endpoints_only(h, single):
    """No stored orbit or prefix table. Evaluate the two endpoint difference."""
    size = 1 << h
    q = (2 if single else 8)*size
    x, y = origin(q)
    reciprocal = pow(49, -1, q)
    value = 0
    for _ in range(q//4):
        x, y = advance(x, y, q, reciprocal)
        u, v = reflect(x, y, 1, q)
        for xx, yy in ((x, y), (u, v)):
            if single:
                value ^= inside(xx, yy, q) ^ inside(xx ^ size, yy ^ size, q)
            else:
                value ^= weight(xx, yy, size) ^ weight(xx ^ (4*size), yy ^ (4*size), size)
    return value


def timings():
    for h, single in ((15, True), (13, False), (23, False)):
        expected = reference(h)
        if single:
            expected &= 1
            methods = [(terminal_bit, (1 << (h//2), False))]
        else:
            methods = [(reference, (h,)), (inverse_six, (h,)), (paired_six, (h,))]
        if h <= 15:
            methods.append((endpoints_only, (h, single)))
        for method, args in methods:
            times = []
            transform.cache_clear()
            raw.cache_clear()
            for _ in range(4):
                start = process_time_ns()
                assert method(*args) == expected
                times.append(round((process_time_ns()-start)/1e6, 4))
            print("CPU ms", h, method.__name__, "cold", times[0],
                  "median", median(times[1:]), "warm", times[1:])



def witness():
    """Two actual paths on the half graph; test hits at the full modulus."""
    q = 1024
    n = q//2
    paths = ((190, 189), (148, 179))
    sums, labels, raw_sums = [], [], []
    for point in paths:
        ends = []
        value = plain = 0
        for i in range(3):
            x, y = point
            assert conic(-x, y) % n == 0
            if i != 1:
                ends.append((x % 2, y % 2, x//64, y//64))
            if i == 2:
                break
            for u, v in (point, reflect(x, y, 1, n)):
                hit = inside(u, v, q) and conic(-u, v) % q == 0
                value ^= hit
                if (u, v) == point:
                    plain ^= hit
            point = advance(x, y, n, pow(49, -1, n))
        sums.append(value)
        raw_sums.append(plain)
        labels.append(ends)
    assert labels[0] == labels[1] and sums == [1, 0] and raw_sums == [1, 1]
    print("witness", labels[0], "joint", sums, "no reflection", raw_sums)


def ideal_mask(x, y, unit, low_r, single):
    x %= unit
    y %= unit
    if single:
        return int(x < unit//4 and y < unit//4)
    if unit//16 <= y < 15*unit//16:
        return 0
    n, rem = divmod(8*x, unit)
    return horizontal(n, low_r, int(3*rem < unit))


def mixed_jumps():
    """Take two sides of each central jump in an exact common denominator."""
    checks = Counter()
    for t in (1, 2, 4, 8, 16, 32, 64):
        unit = 7*3*4096*t
        alias = unit//t
        step = unit//7
        y = alias//128
        for single in (False, True):
            edges = (0, 6) if single else tuple(3*i+e for i in range(8) for e in (0, 1))
            for slope in range(1, t+1, 2):
                jumps = []
                for r in range(1 if single else 4):
                    for edge in edges:
                        jump = mixed = 0
                        for delta in (-alias//4096, alias//4096):
                            x = edge*(unit//24)+delta
                            jump ^= ideal_mask(x, y, unit, r, single)
                            for u, v in ((0, 0), (1, 1), (1, -1), (2, 0)):
                                for i in range(t):
                                    mixed ^= ideal_mask(x+u*step+i*alias, y+v*step+i*slope*alias,
                                                        unit, r, single)
                        assert jump == mixed
                        jumps.append(jump)
                        checks["mixed jumps"] += 1
                assert binary_rank(jumps) == (1 if single else 6)
                checks["rank tests"] += 1
    print("ideal masks", dict(checks))


def move_numerator(x, y, sign):
    return -47*x-sign*16*y, sign*12*x-47*y


def rectangle_checks():
    count = 0
    for ell in range(1, 13):
        for sign in (1, -1):
            z = pow(2*4**(ell-1), -1, 7)
            x, y = 7*49**(ell-1)*z, 0
            for i in range(ell):
                assert x % 7 == y % 7 == 0
                x, y = move_numerator(x, y, sign)
                assert x % 7 == y % 7 == 0
                if i < ell-1:
                    x, y = x//49, y//49
            assert x % 49 == 7 and y % 49 == -7*sign % 49
            if sign == 1:
                assert (x+8*y) % 343 == (6*x-y) % 343 == 0
            count += 1
    print("central vectors", count)
    for j in (110_730_998, 166_096_016, 110_731_000, 166_096_018):
        bits = j//20
        p = j//256
        radius_bits = (11*j+99)//100
        strip_margin = radius_bits-bits-2*p-bits-130
        # log2 J <= a + 2 log2(odd part of B) + 16.
        # Main/error ratio decreases with a and with the odd part.
        sample_margin = j//2-2*radius_bits-(3*bits+1)//2-4*bits-110
        assert min(strip_margin, sample_margin) > 0
        assert j-2*radius_bits-5*bits-40 > j//2+60
        print("physical", j, "strip margin", strip_margin, "sample margin", sample_margin)


def quotient_source(t, u):
    """Return v(t) through the two additional quotient bits and its derivative."""
    x = -2*t
    y = simple(24, 9, 18*x*x+3*x+1, 1, 32*u)
    return (y-1)//2, (12*x+1)*pow(16*y+3, -1, 16*u) % (16*u)


def pair_floors(count, scale, a, b):
    low = floor_sum(count, scale, a, b) % 2
    high = floor_sum(count, 2*scale, a, b) % 2
    return low | (high << 1)


def split_prefix(h, stats):
    m = 1 << (h//2)
    u = m*m
    k = (2*u+1)//3
    full = tail = old = 0
    for r in range(m):
        v, slope = quotient_source(r, u)
        a = slope % (16*m)
        for parity in (0, 1):
            b = v//m+a*parity+12*m*parity
            count = (k-r-m*parity+2*m-1)//(2*m)
            full ^= pair_floors(m//2, 4*m, 2*a, b+2*m)
            full ^= pair_floors(m//2, 4*m, 2*a, b+5*m)
            tail ^= pair_floors(count, 4*m, 2*a, b)
            old ^= pair_floors(count, m, 2*a, b+m//2)
            stats["row halves"] += 1
    return old, full, tail


def explicit_prefix(h, stats):
    u = 1 << (h-1)
    k = (2*u+1)//3
    full = tail = old = result = shifted = 0
    for t in range(u):
        v, slope = quotient_source(t, u)
        z = v//u
        assert slope % 16 == (11+8*t) % 16
        full ^= ((z+2)//4 ^ (z+5)//4) % 4
        if t < k:
            old ^= (v+u//2)//u % 4
            tail ^= (z//4) % 4
        for delta in range(2+int(t < k)):
            value = quotient_source(t+delta*u, u)[0]
            assert value == (v+delta*u*slope) % (16*u)
            result ^= (value+2*u)//(4*u) % 4
            shifted ^= (value+10*u)//(4*u) % 4
            stats["translated"] += 1
    assert result == full ^ tail ^ 2
    assert result ^ shifted == 2
    return old, full, tail


def prefix_bits(h):
    corrections = reference(h) >> 4
    return corrections ^ ((corrections & 1) << 1)


def recurrence_tests():
    stats = Counter()
    groups = [{}, {}]
    old = prefix_bits(5)
    for h in range(5, 24, 2):
        trial, full, tail = split_prefix(h, stats)
        if h <= 15:
            assert (trial, full, tail) == explicit_prefix(h, stats)
        result = prefix_bits(h+2)
        assert trial == old and result == full ^ tail ^ 2
        stats["dropping tail"] += tail != 0
        for index, key in enumerate((old, (old, full))):
            start, value = groups[index].setdefault(key, (h, result))
            if value != result and not stats["collision", index]:
                print("first collision", key, "depths", start, h, "outputs", value, result)
                stats["collision", index] += 1
        print("prefix", h, "old/full/tail/new", old, full, tail, result)
        old = result
    print("prefix controls", dict(stats))


def translated_starts():
    checked = 0
    for h in (5, 7):
        u = 1 << (h-1)
        large = u*4**4
        values = np.array([quotient_source(t, large)[0] for t in range((2*large+1)//3)])
        residues = values[:u] // u % 8
        initial = prefix_bits(h)
        for k in range(1, 5):
            outputs = set()
            for b in range(1 << (2*k-1)):
                moved = values+8*u*b
                assert np.array_equal(residues, moved[:u] // u % 8)
                word = 0
                for i in range(k+1):
                    width = u*4**i
                    prefix = moved[:(2*width+1)//3]
                    digit = int(np.bitwise_xor.reduce((prefix+width//2)//width)) % 4
                    if not i:
                        assert digit == initial
                    else:
                        word |= digit << (2*i-2)
                outputs.add(word)
                checked += 1
            assert len(outputs) == 2**(2*k-1)
            assert len({word % 2 for word in outputs}) == 1
    print("translated start histories", checked)


if __name__ == "__main__":
    orbit_tests()
    witness()
    mixed_jumps()
    rectangle_checks()
    inverse_tests()
    negative_prefix()
    paired_tests()
    timings()
    recurrence_tests()
    translated_starts()
