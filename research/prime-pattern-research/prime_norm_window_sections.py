"""Exact short controls for Lucas runs on the two signed CRT coordinates."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod

from prime_norm_prefix import H
from prime_norm_window_crt import (
    centered, clip, cyclic_words, digit, direct, hasse, horizontal, local, nearest, vertical, windows,
)
from prime_norm_window_endpoints import tag


def toggle(terms, value):
    if value in terms:
        terms.remove(value)
    else:
        terms.add(value)


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            bit = row.bit_length()-1
            if bit not in pivots:
                pivots[bit] = row
                break
            row ^= pivots[bit]
    return len(pivots)


def relative_digit(p, modulus, grid, i, t):
    inv = pow(modulus//p, -1, p)
    x, y = i*inv % p, t*inv % p
    low = centered(-grid*x, p)
    high = centered(x-grid*y, p)
    numerator = (low+grid*high)*(modulus//p)
    assert (numerator-modulus*digit(p, modulus, grid, i, t)) % (grid*grid) == 0
    return numerator


def rational_product(primes, energy, grid):
    modulus = prod(primes)
    table = Counter({0: 1})
    for p in primes:
        block = [relative_digit(p, modulus, grid, i, t) for i, t in local(p, energy)]
        update = Counter()
        for u, count in table.items():
            for v in block:
                update[u+v] += count
        table = update
    return table


def section(table, denominator, width, target):
    """Cartier section of a Laurent sum in (1+z)^(1/denominator)."""
    inverse = pow(denominator, -1, width)
    output = Counter()
    for numerator, count in table.items():
        low = numerator*inverse % width
        if low & target == target:
            output[(numerator-low*denominator)//width] += count
    return output


def project(table, modulus, period):
    inverse = pow(modulus, -1, period)
    return {word for word, count in folded(table, period, inverse).items() if count % 2}


def folded(table, period, scale=1):
    counts = Counter()
    for numerator, count in table.items():
        counts[numerator*scale % period] += count
    return counts


def explicit_section(word, width, target, length):
    return sum(((word >> (target+width*i)) & 1) << i for i in range(length))


def section_tests():
    stats = Counter()
    for primes in ((5,), (5, 7), (5, 7, 11), (7, 11, 13)):
        modulus = prod(primes)
        for grid in (8, 16, 32):
            period = grid*grid
            for e in (0, 1, 2, 4, 7, 10, 11, 18):
                exact, factors = cyclic_words(primes, e, grid)
                rational = rational_product(primes, e, grid)
                assert folded(rational, period, pow(modulus, -1, period)) == exact
                stats["tuples"] += sum(rational.values())
                for half in (2, 4):
                    offset = -grid*(half//2)-half
                    target = grid*(grid-half)+grid-2*half
                    shifted = {r+modulus*offset: c for r, c in rational.items()}
                    expanded = hasse([w+offset for w, c in exact.items() if c % 2], period)
                    current = shifted
                    for depth in range(1, period.bit_length()):
                        width = 1 << depth
                        tail = period//width
                        current = section(current, modulus, 2, (target >> (depth-1)) & 1)
                        bulk = section(shifted, modulus, width, target % width)
                        assert bulk == current
                        a = hasse(project(bulk, modulus, tail), tail)
                        b = explicit_section(expanded, width, target % width, tail)
                        assert a == b
                        stats["sections"] += 1
                        stats["negative"] += any(r < 0 for r in bulk)
                        if width == grid:
                            unique = {r % modulus for r, c in bulk.items() if c % 2}
                            finite = project(bulk, modulus, tail)
                            stats["shorter"] += len(finite) < len(unique)
                            no_carry = Counter()
                            for r, c in shifted.items():
                                low = r*pow(modulus, -1, width) % width
                                if low >= width-2*half:
                                    no_carry[r//width] += c
                            stats["carry"] += project(no_carry, modulus, tail) != finite
                            early = section(rational, modulus, width, target % width)
                            moved = {r+modulus*(offset//grid): c for r, c in early.items()}
                            stats["shift"] += project(moved, modulus, tail) != finite
                    wanted = sum(c for w, c in exact.items() if clip(w, grid, half))
                    assert sum(current.values()) == wanted
                    assert (expanded >> target) & 1 == wanted % 2
                    isolated = prod(sum(clip(d, grid, half) for d in f) % 2 for f in factors)
                    stats["isolated"] += isolated != wanted % 2
                    stats["reads"] += 1
                    stats["odd"] += wanted % 2
    assert all(stats[k] for k in ("isolated", "shift", "carry", "shorter", "odd"))
    print("binary sections", dict(stats))


def centered_conic(modulus, energy, half):
    for i, t in local(modulus, energy):
        i = centered(i, modulus)
        t = centered(t, modulus)
        if abs(i) < half//2 and abs(t) <= half//4:
            yield i, t


def aligned():
    stats = Counter()
    for half in (16, 32, 64, 128):
        modulus = half*half-1
        for e in range(half*half//3-4, half*half//3+13):
            left = list(centered_conic(half+1, e, half))
            right = list(centered_conic(half-1, e, half))
            expected = direct(e)
            if e >= horizontal(-half//2):
                stats["past endpoint"] += set(left) & set(right) != expected
                continue
            assert set(left) & set(right) == expected
            assert all(0 <= horizontal(i)+vertical(t) < modulus for i, t in left+right)
            a = [(i+half*t) % (half*half) for i, t in left]
            b = [(-i-half*t) % (half*half) for i, t in right]
            low = Counter()
            hits = 0
            for x, y in product(a, b):
                w = (x+y-1) % (half*half)
                if w % half == half-1:
                    low[w//half] += 1
                hits += w == half*half-1
            assert hits == len(expected)
            assert low[half-1] == hits
            odd = {x for x, c in low.items() if c % 2}
            series = hasse(odd, half)
            assert (series >> (half-1)) == hits % 2
            if hits % 2:
                assert len(odd)*series.bit_count() >= half
                stats["marked"] += 1
            large = set(local(half+1, e))
            small = set(local(half-1, e))
            recovered = set()
            for i, t in large:
                u = i-(half+1)*(i > half//2)
                v = t-(half+1)*(t > half//2)
                if abs(v) > half//4:
                    continue
                shifted = ((i-2*(i > half//2)) % (half-1),
                           (t-2*(t > half//2)) % (half-1))
                if shifted in small:
                    recovered.add((u, v))
            assert recovered == expected
            uncut = {(centered(i, half+1), centered(t, half+1)) for i, t in large}
            uncut = {(i, t) for i, t in uncut if (i % (half-1), t % (half-1)) in small}
            stats["unclipped"] += uncut != expected
            stats["wrong sign"] += sum((x-y) % (half*half) == 0
                                       for x, y in product(a, b)) != hits
            stats["short period"] += sum((x+y) % (half*half//4) == 0
                                         for x, y in product(a, b)) != hits
            assert sum((x+y) % (half*half) == 0 for x, y in product(b, a)) == hits
            stats["sites"] += hits
            stats["middle pairs"] += sum(low.values())
            stats["panels"] += 1
    assert stats["unclipped"] and stats["short period"] and stats["wrong sign"]
    print("aligned", dict(stats))


def rational_rows():
    stats = Counter()
    for size, primes in ((16, (5, 13)), (32, (5, 7, 11)), (64, (5, 13, 17))):
        modulus = prod(primes)
        half = 32
        grid = size*half
        inverse = pow(modulus, -1, grid)
        radius = (2*half+len(primes))*modulus//(2*grid)
        for step in (1, 3, 10):
            grouped = defaultdict(int)
            residue_tags = defaultdict(int)
            t_slots = defaultdict(set)
            joint = 0
            for j in range(8):
                energy = size*size//12+step*j
                if gcd(96*energy+31, modulus) != 1:
                    continue
                left = set()
                exponents = set()
                tags = tag(j)
                offset = -grid*(half//2)-half
                shifted = {r+offset*modulus: c
                           for r, c in rational_product(primes, energy, grid).items()}
                formal = section(shifted, modulus, grid, grid-2*half)
                assert all(count == 1 for count in formal.values())
                vertical_energies = defaultdict(list)
                for t in range(modulus):
                    vertical_energies[vertical(t) % modulus].append(t)
                for i in range(-radius, radius+1):
                    for t in vertical_energies[(energy-horizontal(i)) % modulus]:
                        numerator = sum(relative_digit(p, modulus, grid, i, t)
                                        for p in primes)+offset*modulus
                        low = numerator*inverse % grid
                        if low < grid-2*half:
                            continue
                        q = (numerator-low*modulus)//grid
                        assert (q+grid*t) % modulus == 0
                        assert t not in left
                        left.add(t)
                        exponents.add(q)
                        t_slots[t].add((i, j))
                        grouped[q] ^= tags
                        residue_tags[q % modulus] ^= tags
                        stats["primitive"] += gcd(q, modulus) == 1
                assert exponents == set(formal)
                joint ^= tags if sum(section(formal, modulus, grid, grid-half).values()) % 2 else 0
                stats["unique"] += len(formal)
                stats["slots"] += 1
            readout = 0
            for q, value in grouped.items():
                if q*inverse % grid >= grid-half:
                    readout ^= value
            assert readout == joint
            for entries in t_slots.values():
                for (i, j), (other, k) in product(entries, repeat=2):
                    if j != k:
                        difference = (i-other)*(3*(i+other)+1)-2*(j-k)*step
                        assert difference % (2*modulus) == 0
                        if 7*step+horizontal(radius) < modulus:
                            assert difference == 0
                            stats["overlap"] += 1
                        else:
                            stats["wrap"] += difference != 0
            # Evaluate the coordinate matrix at X=1. Tags have distinct bits for j<8.
            live = [q for q, value in residue_tags.items() if value]
            common = gcd(modulus, *live)
            degree = modulus//common
            stabilizer = sum(all(a*q % modulus == 0 for q in live) for a in range(modulus))
            assert degree*stabilizer == modulus
            stats["full degree"] += degree == modulus
            parts = primes[0], modulus//primes[0]
            rows = Counter(a % parts[0] for a in live)
            cols = Counter(a % parts[1] for a in live)
            binary = [0]*parts[0]
            for a in live:
                binary[a % parts[0]] |= 1 << (a % parts[1])
            if live:
                assert rank(binary)*max(rows.values())*max(cols.values()) >= len(live)
            stats["ranks"] += 1
    assert stats["overlap"] and stats["full degree"]
    print("rational aggregates", dict(stats))


def primitive_masks():
    stats = Counter()
    for primes in ((5,), (5, 7), (5, 11), (5, 7, 11)):
        modulus = prod(primes)
        weights = Counter(vertical(t) % modulus for t in range(modulus) if gcd(t, modulus) == 1)
        totals = Counter()
        for i in range(modulus):
            for value, count in weights.items():
                totals[(value+horizontal(i)) % modulus] += count
        for e in range(modulus):
            if gcd(96*e+31, modulus) == 1:
                assert totals[e] >= modulus*prod((Q(p-1, p)**5 for p in primes))
                stats["units"] += 1
        for length in (3, 7, 18, 42):
            for start in (-11, 0, 5):
                error = 0
                for e in range(modulus):
                    value = sum(weights[(e-horizontal(i)) % modulus]
                                for i in range(start, start+length))
                    error += (modulus*value-length*totals[e])**2
                assert error <= modulus**3*length*6**len(primes)
                stats["variance"] += 1
        for x in (0, 1, 4):
            for step in (1, 2, 13):
                for length in (9, 30, 120):
                    sums = []
                    for j in range(length):
                        e = x+j*step
                        roots = prod(1+pow_character(p, e) for p in primes)
                        sums.append(roots)
                    assert sum(sums[:modulus]) == modulus or length < modulus
                    for mask in range(1, 1 << len(primes)):
                        selected = [p for i, p in enumerate(primes) if mask >> i & 1]
                        q = prod(selected)
                        subtotal = sum(prod(pow_character(p, x+j*step) for p in selected)
                                       for j in range(length))
                        assert subtotal**2 <= q*(1+q.bit_length())**2
                        stats["short characters"] += 1
    print("primitive masks", dict(stats))


def pow_character(p, e):
    value = pow((32*e+9) % p, (p-1)//2, p)
    return -1 if value == p-1 else value


def period_tests():
    stats = Counter()
    for p in (5, 7, 9, 11, 13, 17, 19, 23, 25, 27, 29, 31, 49):
        length = p.bit_length()
        for r in range(1, p):
            initial = (r << length)//p
            for distance in range(1, 13):
                shifted = (r << distance) % p
                block = (shifted << length)//p
                assert (initial == block) == (r == shifted)
                assert (initial+block == 2**length-1) == (r+shifted == p)
                stats["fraction blocks"] += 1
                stats["short mistakes"] += (initial//2 == block//2) != (r == shifted)
            size = 2**(length+7)
            for x in (0, 1, p//2, p-1):
                value = nearest(size*r-x, p)
                assert (value >> (length-1)) == (size*r//p >> (length-1))
                stats["guards"] += 1
    for k in range(4, 10):
        half = 2**k
        period = half*half-1
        assert pow(2, 2*k, period) == 1
        assert all(pow(2, j, period) != 1 for j in range(1, 2*k))
        exps = Counter((i+half*j) % period for i in range(half) for j in range(half))
        assert exps[0] == 2 and all(exps[i] == 1 for i in range(1, period))
        assert sum(exps.values()) % 2 == 0
        stats["inverse windows"] += 1
        for t in range(-half, half):
            updated = (-half*t-3*(half+1)*pow(16, -1, period)) % period
            assert (vertical(updated)-vertical(t)) % period == 0
            stats["reflected"] += 1
            stats["clip changed"] += (abs(t) <= half//4) != (abs(centered(updated, period)) <= half//4)
    assert stats["clip changed"] and stats["short mistakes"]
    print("period controls", dict(stats))


def costs():
    m = H//2-18
    h = 12_660_000
    assert (m-1) % 6 == 3
    assert pow(2, m-1, 49) == 22
    assert all(any((y-d) % 7 in (1, 3, 4, 6) for d in range(3)) for y in range(7))
    weight_fail = H-36+38+23+Q("2.585")*h-(H//2+400+48_397_900)-(m-2)
    assert weight_fail < -15_000_000
    assert m-22-2*(h+23)-6-36 > 140_000_000
    assert 2*23+2+4096*29+H//12+h < 41_000_000
    assert Q(6**4*4**4*3**4*2**12, 2**5*3**3*5**2*7*11*13) < Q(17, 2)**4
    assert 245000000*28 < 83000**2 and 2**35 < 431**4
    assert 35+Q("8.5")*431*83000 < 305000000
    assert 30+Q("8.5")*182*83000 < 128500000
    assert 2**30 < 182**4
    assert 30+Q("8.5")*182*83000+h+34 < H-38-190000000
    assert 2**31 < 216**4 and 2**30*30 < 180000**2
    assert 31+Q("8.5")*216*180000 < H-38
    print("physical rank exponents", int(weight_fail), m-22-2*(h+23)-6-36,
          "aligned run", 2*(m-1), "two-basis bound", (m-1)//2)



def rectangle_tests():
    stats = Counter()
    for primes in ((5, 7), (5, 11), (7, 13), (5, 7, 11)):
        modulus = prod(primes)
        for fixed in (1, primes[0]):
            denominator = modulus//fixed
            for lift in (1, 8, 32):
                inverse = pow(lift, -1, denominator)
                def f(i):
                    return horizontal(fixed*i+2) % denominator
                def g(t):
                    return vertical((fixed*t-3)*inverse) % denominator
                all_x = Counter(f(i) for i in range(denominator))
                all_y = Counter(g(t) for t in range(denominator))
                sizes = Counter()
                for a, count in all_x.items():
                    for b, multiplicity in all_y.items():
                        sizes[(a+b) % denominator] += count*multiplicity
                for m, n in ((3, 5), (5, 14), (6, 21), (18, 31)):
                    if m >= denominator:
                        continue
                    x_values = Counter(f(i) for i in range(m))
                    collision = sum(c*c for c in x_values.values())
                    counts = Counter((f(i)+g(t)) % denominator for i in range(m)
                                     for t in range(n))
                    variance = sum((counts[e]*denominator**2-m*n*sizes[e])**2
                                   for e in range(denominator))
                    scale = 3**(len(primes)-int(fixed != 1))
                    bound = 2*(collision*(1+denominator.bit_length())**2*denominator**2
                               +m*scale*n*n)
                    assert variance <= bound*denominator**3
                    stats["rectangles"] += 1
                    stats["colliding"] += collision > m
                    stats["nonconstant"] += variance != 0
    for grid in (4, 8, 16):
        for word in range(1 << grid):
            degree = hasse([i for i in range(grid) if word >> i & 1], grid)
            order = (degree & -degree).bit_length()-1 if degree else grid
            for q in (1, 2, grid//2):
                if grid-order > q:
                    continue
                assert all((word >> j & 1) == (word >> (j % q) & 1) for j in range(grid))
                if word >> (grid-1):
                    assert sum((word >> j & 1) for j in range(q-1, grid, q)) == grid//q
                    stats["full progression"] += 1
    print("finite rectangles", dict(stats))


def position_bounds():
    h = 12_660_000
    m = H//2-18
    ratio = 12*prod(Q(p-1, p)**2 for p in (7, 13, 19, 31, 37))
    assert ratio < Q("6.1")
    assert Q("2.25")*Q(".25")*Q(".27")*ratio < Q(".91")
    moment = 2*prod(range(1, 41))*(h/(2*(Q(".122")*2**17)**2))**40
    assert moment < Q(1, 2**53)
    assert moment*2*32*100*ratio < Q(1, 2**36)
    j_bits = m+17-24_000_000
    mass_loss = H-36-(H//2+400)-48_397_929+10
    failure = mass_loss+(m+78)-2*(j_bits-50_000)
    assert failure+6700 < -290_000
    assert Q("1.585")*h+2*(33-24_000_000) < 0
    assert 80*(24+2*28)+23+26+2*18+8 < 6700
    assert 11+14+8+2*28+116_000_000+9_000_000+40_000_000-m < -1_096_000
    assert 1680*24**2 < 2**20
    assert 20+Q("1.585")*9_000_000-20_000_000 < -5_700_000
    threshold = 2**16
    assert Q(prod(range(1, 600, 2))*750000**300, threshold**600) < Q(1, 2**970)
    print("finite rank log loss", failure+6700, "conic density", float(ratio))



def half_height():
    stats = Counter()
    for half in (16, 32, 64, 128, 256):
        period = half*half//2
        for e in range(half*half//3-6, half*half//3+17):
            if e >= min(horizontal(-half//2), vertical(half//4)):
                continue
            expected = direct(e)
            blocks = []
            for q in (half-1, half+1):
                words = [(i+half*t) % period for i, t in centered_conic(q, e, half)
                         if t < half//4]
                assert len(words) == len(set(words))
                blocks.append(words)
            a, b = blocks
            assert len(set(a) & set(b)) == len(expected)
            middle = set()
            coarse = 0
            for x, y in product(a, b):
                coarse += (x-y) % (period//2) == 0
                w = (x-y-1) % period
                if w % half == half-1:
                    toggle(middle, w//half)
            output = hasse(middle, half//2)
            assert output >> (half//2-1) == len(expected) % 2
            if len(expected) % 2:
                assert len(middle)*output.bit_count() >= half//2
                stats["odd"] += 1
            stats["quarter errors"] += coarse != len(expected)
            stats["sites"] += len(expected)
            stats["panels"] += 1
    for y in range(7):
        roots = [i for i in range(7) if (4*(6*i+1)**2+3*y*y-3) % 7 == 0]
        assert bool(roots) == (y in (1, 3, 4, 6))
        for step in range(1, 7):
            if all((y+step*j) % 7 in (0, 2, 5) for j in range(3)):
                assert step not in (1, 6)
                stats["bad steps"] += 1
    assert stats["bad steps"] and not stats["quarter errors"]
    print("half height", dict(stats))


def block_checks():
    stats = Counter()
    for first, second in ((5, 7), (7, 5), (11, 13), (13, 11), (35, 13), (5, 77)):
        modulus = first*second
        for e in (0, 1, 4, 9, 13, 23):
            for size in (8, 16, 32, 64, 128):
                half = 8
                grid = size*half
                table = {}
                for i, t in local(first, e):
                    code = digit(first, modulus, grid, i, t)
                    table[i, t] = code
                keys = Counter()
                for i, t in local(second, e):
                    c = digit(second, modulus, grid, i, t)
                    r = nearest(-first*c, grid) % first
                    s = nearest(-first*c, grid*grid) % first
                    keys[r, s] += 1
                    pair = second*r % first, second*s % first
                    ok = (horizontal(second*r)+vertical(second*s)-e) % first == 0
                    assert ok == (pair in table)
                    actual = [key for key, d in table.items() if clip(c+d, grid, half)]
                    predicted = [pair] if ok and clip(c+table[pair], grid, half) else []
                    if grid > first*(2*half+3):
                        assert actual == predicted
                        stats["certified keys"] += 1
                    else:
                        stats["coarse failures"] += actual != predicted
                    stats["hits"] += len(actual)
                max_load = (1+int(Q(second, first)+Q(2*second, grid)))**2
                assert max(keys.values(), default=0) <= max_load
                stats["tables"] += 1
    assert stats["coarse failures"]
    print("block lookup", dict(stats))



def folded_lifts():
    stats = Counter()
    turns = Counter()
    examples = {}
    for half in (32, 64, 128, 256, 512):
        modulus = half*half-1
        for e in range(half*half//3-8, half*half//3+17):
            plus, minus = [[(i, t) for i, t in centered_conic(q, e, half)
                            if t < half//4] for q in (half+1, half-1)]
            actual = len(direct(e))
            for first, second in ((1, 4), (1, 8), (2, 2), (2, 4), (4, 2)):
                radix = half//first
                height = half//second
                buckets = defaultdict(list)
                for i, t in minus:
                    buckets[i % radix, t % height].append((i, t))
                count = 0
                for i, t in plus:
                    for j, u in buckets[i % radix, t % height]:
                        x = Q(i-j, half)
                        y = Q(t-u, half)
                        middle_i = i-(half+1)*x/2
                        middle_t = t-(half+1)*y/2
                        turn = ((3*middle_i+1)*middle_i/2+(8*middle_t+3)*middle_t-e)/modulus
                        predicted = ((6*i+1)*x/4-3*x*x/8
                                     +(16*t+3)*y/2-2*y*y)
                        if (turn-predicted).denominator != 1:
                            assert half == 32 and first == 4
                            assert (turn-predicted+3*x*x*half/4).denominator == 1
                        if i != j or t != u:
                            turns[first, second, str(x), str(y), str(turn)] += 1
                            examples.setdefault((first, second), (half, e, i, t, j, u))
                        count += 1
                stats[first, second] += count != actual
                if first == 1 and second == 4:
                    assert count == actual
                    assert sum(1 for i, t in plus for j, u in buckets[i % radix, t % height]
                               if (i-j+half*(t-u)) % (radix*height) == 0) == actual
    assert stats[1, 8] and stats[2, 2]
    print("folds", dict(stats), examples)
    print("eighth turns", [(k, n) for k, n in turns.items() if k[:2] == (1, 8)])



def turns(fold):
    """All integral lifted turns consistent with the physical rectangle."""
    result = set()
    scale = 2*fold**2
    lower = -(667*fold**2//1000)
    for k in range(1-fold//2, fold//2):
        if k == 0:
            continue
        modulus = gcd(16*fold*k, scale)
        ymax = Q(1, 4)-Q(abs(k), 2*fold)
        upper = int(scale*(Q(1, 24)+8*ymax**2+Q(".00001")))
        start = lower+(3*fold*k-4*k*k-lower) % modulus
        result.update(range(start, upper+1, modulus))
    assert 0 not in result
    return sorted(result)


def guard_table(fold, power, primes):
    selected = {}
    visits = 0
    available = iter(primes)
    for lift in turns(fold):
        for p in available:
            if p < 11 or p % 6 != 5:
                continue
            visits += 1
            period = (pow(2, 2*power, p)-1) % p
            if pow(-period*lift, (p-1)//2, p) == p-1:
                label = -48*period*lift*pow(fold*fold, -1, p) % p
                assert label and pow(3*label, (p-1)//2, p) == p-1
                selected[lift] = (p, label)
                break
        else:
            raise ValueError((fold, lift, visits))
    return selected, visits


def guards():
    from structure import primes_through

    primes = primes_through(2_000_000)
    for fold in (8, 16, 32, 64, 128, 256, 512):
        table, visits = guard_table(fold, H//2-19, primes)
        print("fold, guards, visits, last", fold, len(table), visits,
              max(p for p, n in table.values()))
        if fold == 8:
            assert set(table) == {-28, 20}
            print("eighth guard residues", table)
    stats = Counter()
    for power in range(7, 12):
        half = 2**power
        table, _ = guard_table(8, power, primes)
        (p, n), (q, r) = table.values()
        low = 33*half*half//100
        high = 34*half*half//100
        e = (n-31)*pow(96, -1, p) % p
        e += p*((r-31-96*e)*pow(96*p, -1, q) % q)
        for energy in range(low+(e-low) % (p*q), min(high, low+32*p*q), p*q):
            assert (96*energy+31) % p == n and (96*energy+31) % q == r
            (start, end), (bottom, top) = windows(energy)
            partners = {vertical(t): t for t in range(bottom, top+1)}
            direct_sites = {(i, partners[energy-horizontal(i)]) for i in range(start, end+1)
                            if energy-horizontal(i) in partners}
            assert all(gcd(6*i+1, p*q) == 1 for i, t in direct_sites)
            panels = []
            for modulus in (half-1, half+1):
                panels.append([(i, t) for i, t in centered_conic(modulus, energy, half)
                               if t < half//4])
            left = Counter((i, t % (half//8)) for i, t in panels[0])
            raw = sum(left[i, t % (half//8)] for i, t in panels[1])
            kept = sum(left[i, t % (half//8)] for i, t in panels[1]
                       if gcd(6*i+1, p*q) == 1)
            assert kept == len(direct_sites)
            stats["unguarded"] += raw != kept
            stats["discarded"] += raw-kept
            stats["kept"] += kept
            stats["panels"] += 1
    assert stats["unguarded"] and stats["kept"]
    print("guarded panels", dict(stats))



if __name__ == "__main__":
    section_tests()
    aligned()
    rational_rows()
    primitive_masks()
    period_tests()
    costs()
    rectangle_tests()
    position_bounds()
    half_height()
    block_checks()
    folded_lifts()
    guards()
