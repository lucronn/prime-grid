"""Check vector collisions and exact parity surviving both end sums."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd

from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinpanels import address, images, log_table, words


def norm2(counter):
    return sum(x*x for x in counter.values())


def vector_checks(m, length, right, stats):
    q = 1 << m
    size = 1 << length
    fixed = (1, 0)
    vectors = {}
    totals = defaultdict(Counter)
    twisted = defaultdict(Counter)
    for end in words(length):
        path = end[::-1] if right else end
        vectors[end] = list(zip(images(path), images(path[::-1])))
        for (name, state, sign), _ in vectors[end]:
            totals[name][state] += sign
            twisted[name][state] += sign*(-1)**sum(end)
    actual = Counter()
    masked = Counter()
    wrong = Counter()
    collisions = 0
    for middle in words(m-1):
        bins = defaultdict(Counter)
        mask_bins = defaultdict(Counter)
        backwards = defaultdict(Counter)
        scalar = Counter()
        for end, vector in vectors.items():
            block = middle+end if right else end+middle
            key = address(fixed+block+(1, 1, 0), m)
            scalar[key] += 1
            keep = (end[0]+middle[-1]+sum(end)*sum(middle)) % 3 != 1
            for (name, state, sign), (_, other, other_sign) in vector:
                bins[name][key, state] += sign
                mask_bins[name][key, state] += keep*sign
                backwards[name][key, other] += other_sign
        collisions += norm2(scalar)-size
        for name in totals:
            actual[name] += norm2(bins[name])
            masked[name] += norm2(mask_bins[name])
            wrong[name] += norm2(backwards[name])
    assert 2*collisions == size*(size-2)
    stats["scalar moments"] += 1
    for name in totals:
        prediction = (q-2)*size+norm2(totals[name])+norm2(twisted[name])
        assert 2*actual[name] == prediction
        assert 2*masked[name] <= (q-2)*size+size*size
        stats["vector moments"] += 1
        stats["order errors"] += 2*wrong[name] != prediction


def separate(m, gap, stats):
    left = (0, 1)
    right = (1, 0)
    for middle in words(gap):
        values = [address(left+(i,)+middle+(j,)+right, m)
                  for i in (0, 1) for j in (0, 1)]
        diff = values[0]-values[1]-values[2]+values[3]
        assert (diff % (1 << m) == 0) == (gap >= m-1)
        stats["short gap errors" if gap < m-1 else "gap checks"] += 1


def exterior_checks(m, a, b, stats):
    q = 1 << m
    count = 1 << (a+b)
    buffers = list(words(m-1))
    front = (0,)
    back = (1, 0)
    left = {}
    right = {}
    for buffer in buffers:
        left[buffer] = [address(front+p+buffer+back, m) for p in words(a)]
        right[buffer] = [address(front+buffer+t+back, m) for t in words(b)]
    observed = Counter()
    repeated = Counter()
    for u in buffers:
        for v in buffers:
            bins = Counter((x+y) % q for x in left[u] for y in right[v])
            for i, ni in bins.items():
                for j, nj in bins.items():
                    observed[(j-i) % q] += ni*nj
                    if u == v:
                        repeated[(j-i) % q] += ni*nj
            for center in ((0, 1), (1, 0)):
                base = address(front+(0,)*a+u+center+v+(0,)*b+back, m)
                predicted = (base+left[u][-1]-left[u][0]+right[v][-1]-right[v][0]) % q
                assert predicted == address(front+(1,)*a+u+center+v+(1,)*b+back, m)
                stats["center checks"] += 1
    for d in range(q):
        expected = count*count+count*(q*(d == 0)-1-(-1)**d)
        assert observed[d]*q == expected*len(buffers)**2
        stats["differences"] += 1
        stats["repeated buffer errors"] += repeated[d]*q != expected*len(buffers)


def variation(counts, positions):
    total = sum(counts.values())
    distance = sum(abs(positions*x-total) for x in counts.values())
    distance += (positions-len(counts))*total
    return Fraction(distance, 2*total*positions)


def cells(r, m, suffix, stats):
    length = m-2
    q = 1 << m
    assert r-2*length >= m-1
    zero = (0,)*length
    size = 1 << length
    views = length+m-1
    by_target = defaultdict(list)
    keys = {}
    for middle in words(r-2*length):
        left = {p: address(p+middle+zero+suffix, m) for p in words(length)}
        origin = left[zero]
        right = {t: (address(zero+middle+t+suffix, m)-origin) % q for t in words(length)}
        keys[middle] = left, right, Counter(left.values()), Counter(right.values())
    for word in words(r):
        p, middle, t = word[:length], word[length:-length], word[-length:]
        left, right, lcount, rcount = keys[middle]
        signs = [1-2*i for i in word+suffix]
        node = START
        for sign in signs:
            node = step(node, sign)
        u, v, z = node
        signs[0] *= -1
        signs[-1] *= -1
        a, label, b = spin(signs, False)
        assert (label, gcd(a, b)) == (z, gcd(u, v))
        y = log_table(m)[z % (4*q)]
        assert (left[p]+right[t]) % q == y
        n = (8 << (2*len(signs)))-z*z
        stats["folds"] += 1
        if gcd(u, v) > 1:
            continue
        bad_left = lcount[left[p]] > 1
        bad_right = rcount[right[t]] > 1
        for cutoff, wheel in ((1, 1), (7, 7), (23, 7*17*23)):
            if gcd(n, wheel) == 1:
                by_target[cutoff, y].append((middle, left[p], p, t, word, bad_left, bad_right))

    for items in by_target.values():
        occupied = Counter()
        rows, columns = set(), set()
        prefixes, suffixes = Counter(), Counter()
        isolated = []
        for middle, key, p, t, word, bad_left, bad_right in items:
            occupied[middle, key] += 1
            prefixes[word[:views]] += 1
            suffixes[word[-views:]] += 1
            if not bad_left and not bad_right:
                isolated.append((middle, key, p, t))
        for middle, key, p, t in isolated:
            assert occupied[middle, key] == 1
            assert (middle, p) not in rows and (middle, t) not in columns
            rows.add((middle, p))
            columns.add((middle, t))
            left, right, _, _ = keys[middle]
            assert left[p] == key
            assert sum(right[v] == right[t] for v in right) == 1
        tv = variation(prefixes, 1 << views)+variation(suffixes, 1 << views)
        assert Fraction(len(isolated), len(items)) >= 1-2*Fraction(size-2, q)-tv
        odd = sum(x % 2 for x in occupied.values())
        assert odd >= len(isolated)
        stats["slices"] += 1
        stats["incidences"] += len(items)
        stats["isolated"] += len(isolated)
        stats["odd cells"] += odd
        stats["cancellations"] += len(items)-odd


def physical():
    k = 166490646
    r = k-128
    for m in (2, k//3-5000):
        hidden = m+12000
        other = r-m+1-hidden
        assert other >= m+2873
        assert (1 << 2)+2*(hidden+1)**2 < (1 << 58)
        assert r-hidden >= 2*m-3
        assert r-2*(m-2) >= m-1
    for bits in (40, 42, 45):
        exponent = 288+80*bits+40*(bits+1)+2-5970
        assert exponent <= -240
        print("Sieve, exponent of combined error bound", bits, exponent)
        both = 2*(288+80*bits)+40*(bits+1)+2-9970
        assert both <= -352
    assert (r-19998)//4 == 41617630
    assert 2*Fraction(1, 1 << 85)/Fraction(54, 1000) < Fraction(1, 1 << 78)
    for cut in (2, 32):
        mass = 1-Fraction(2, 1 << cut)-Fraction(2, 1 << 78)
        assert mass > (Fraction(49, 100) if cut == 2 else Fraction(9999999995, 10**10))
        fraction = mass*Fraction(54, 1000)/(1 << (2*cut))
        print("End deficit, retained lower, cell density lower", cut, float(mass), float(fraction))
        if cut == 2:
            assert fraction > Fraction(1, 1 << 10)+Fraction(1, 1 << 11)
            assert mass*Fraction(54, 1000) > Fraction(1, 64)


if __name__ == "__main__":
    for widths in ((2, 3, 4), (5, 6)):
        totals = Counter()
        for width in widths:
            for end_size in range(1, 8):
                for direction in (False, True):
                    vector_checks(width, end_size, direction, totals)
            for gap_size in (width-2, width-1):
                separate(width, gap_size, totals)
        print("Log widths", widths, dict(totals))
    totals = Counter()
    for width in range(2, 6):
        for first, last in ((0, 2), (3, 0), (1, 3), (3, 2), (3, 3)):
            exterior_checks(width, first, last, totals)
    print("Two buffers", dict(totals))
    for heights in ((5, 7, 9), (10, 11, 12, 13)):
        totals = Counter()
        for free in heights:
            cells(free, (free+5)//3, (1, free % 2), totals)
        print("Free lengths", heights, dict(totals))
    physical()
