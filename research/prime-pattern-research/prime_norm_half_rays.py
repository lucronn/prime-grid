"""Last binary Fourier shell, grouped before and after taking its direction."""

from collections import Counter, defaultdict
from itertools import product

from pell import floor_sum
from prime_norm_half_jump import first, second
from prime_norm_half_uniform import phase
from theta_decode import Field


def delta(value, modulus):
    value %= modulus
    return (value == 0)-(value == modulus//2)


def shifts(m, q):
    return (0, 3*q//4) if m % 2 else (3*q//8,)


def ray_count(q, slope, position, start, stride, length, lo, hi):
    # Count s = position - slope*r (mod q) on a clipped progression in r.
    bias = slope*start-position
    step = slope*stride
    return (floor_sum(length, q, step, bias+hi-1)
            - floor_sum(length, q, step, bias+lo-1))


def direct_projection(m, h, target, r, s, slope):
    q = 2**m
    step = 2**(m-h)
    return sum(delta(first(r+step*j)+second(s-slope*step*j)-target, q) for j in range(2**h))


def split_slope(m, h, r, s):
    return (4*r+1+2**(m-h+1))*pow(48*s+9, -1, 2**h) % (2**h)


def inverse_ray(m, h, target, r, s, slope):
    q = 2**m
    e = 4*r+1-slope*(48*s+9)
    if e % (4 << (m-h)):
        return 0
    w = 12*slope*slope+1
    offset = target-first(r)-second(s)+(e*e//8)*pow(w, -1, q)
    return sum(delta(offset+shift, q) for shift in shifts(m, q))


def orthogonality():
    stats = Counter()
    k = 4
    for m in (6, 7):
        q = 2**m
        for r, s in [(-2, -1), (0, 0), (2, 3), (15, -9)]:
            for target in (first(r)+second(s)+v for v in (0, q//2, 1, q//4)):
                for h in range(2, m+1):
                    for slope in range(1, 2**h, 4):
                        value = direct_projection(m, h, target, r, s, slope)
                        if h <= k:
                            bit = split_slope(m, h, r, s) == slope
                            prediction = bit*delta(first(r)+second(s)-target, q)
                            assert value == (2**h)*prediction
                        else:
                            prediction = inverse_ray(m, h, target, r, s, slope)
                            assert value == (2**k)*prediction
                        stats["point sums"] += 1
                        stats["negative"] += value < 0
    print("orthogonality", dict(stats))


def partner(m, k, slope, r, s):
    error = 4*r+1-slope*(48*s+9)
    v = (error & -error).bit_length()-1 if error else m+2
    if v <= m-k:
        return slope ^ (1 << (m+1-v))
    if m % 2 == 0 and v == k-1:
        return slope
    return slope ^ (1 << k)


def check_group(k, m, target, stats):
    q = 2**m
    radius, height = 2**(k-3), 2**(k-4)
    domain = list(product(range(-radius, radius), range(-height, height)))
    points = {(r, s) for r, s in domain if first(r)+second(s) == target}
    levels = {}
    for h in range(m, k, -1):
        stride = 2**(m-h)
        previous = levels
        levels = {}
        contributions = Counter()
        for slope in range(1, 2**h, 4):
            z, c = phase(m, target, slope, 1)
            xi = (slope*c-1)//4
            start = -radius+(xi+radius) % stride
            length = (radius-1-start)//stride+1
            predicted = 0
            values = {}
            for offset in shifts(m, q):
                for sign, shift in [(1, 0), (-1, q//2)]:
                    position = z+offset+shift
                    predicted += sign*ray_count(q, slope, position, start, stride, length, -height, height)
                    for r in range(start, radius, stride):
                        s = (position-slope*r+height) % q-height
                        if s >= height:
                            continue
                        assert (r, s) not in values
                        values[r, s] = sign
            assert predicted == sum(values.values())
            stats["ray groups"] += 1
            if h == m:
                independent = {(r, s): value for r, s in domain
                               if (value := inverse_ray(m, h, target, r, s, slope))}
                assert independent == values
            else:
                joint = Counter(previous[slope])
                joint.update(previous[slope+2**h])
                assert {key: v for key, v in joint.items() if v} == {key: 2*v for key, v in values.items()}
                stats["sibling sums"] += 1
            if slope < 2**k:
                contributions["one child"] += predicted
            for (r, s), sign in values.items():
                assert sign == inverse_ray(m, h, target, r, s, slope)
                contributions[r, s] += sign
                if (r, s) in points:
                    assert sign == 1 and slope % (2**k) == split_slope(m, k, r, s)
                    stats["true rays"] += 1
                else:
                    stats["false rays"] += 1
                    stats["full", m % 2, h-k] += 1
                    if max(first(r), second(s)) <= target:
                        stats["clipped", m % 2, h-k] += 1
            levels[slope] = values
        stats["single child errors"] += contributions.pop("one child", 0) != len(points)
        assert {pos: n for pos, n in contributions.items() if n} == {pos: 2**(h-k) for pos in points}
        for slope, values in levels.items():
            for (r, s), sign in values.items():
                other = partner(m, k, slope, r, s)
                assert partner(m, k, other, r, s) == slope
                assert levels[other][r, s] == (sign if (r, s) in points else -sign)
                stats["partner checks"] += 1
    for h in range(k, 1, -1):
        combined = {}
        for slope in range(1, 2**h, 4):
            merged = Counter(levels[slope])
            merged.update(levels[slope+2**h])
            scale = 2 if h == k else 1
            expected = {point: 1 for point in points if split_slope(m, h, *point) == slope}
            assert {point: count for point, count in merged.items() if count} == {
                point: scale for point in expected}
            combined[slope] = expected
            stats["low keys"] += 1
        if h == k and m % 2 == 0:
            stats["missing secant"] += sum(split_slope(m, k, r, s) !=
                                             (4*r+1)*pow(48*s+9, -1, 2**k) % (2**k) for r, s in points)
        levels = combined
    return len(levels[1])


def full():
    stats = Counter()
    counts = {}
    for k in (4, 5, 6):
        limit = 2**(2*k-5)
        for target in range(1, limit):
            if k == 6 and 8 < target < limit-8 and target % 8:
                continue
            results = [check_group(k, m, target, stats) for m in (2*k-2, 2*k-1)]
            assert results[0] == results[1]
            counts[k, target] = results[0]
            stats["targets"] += 1
    print("directions", {key: n for key, n in stats.items() if isinstance(key, str)})
    for family in ("full", "clipped"):
        for odd in (0, 1):
            print(family, "odd", odd, [stats[family, odd, j] for j in range(1, 6)])
    assert stats["missing secant"] and stats["single child errors"]
    assert not stats["full", 1, 1] and not stats["clipped", 0, 1] and not stats["clipped", 1, 2]
    field = Field(22)
    words = Counter()
    truth = Counter(first(r)+second(s) for r in range(-8, 8) for s in range(-4, 4))
    for origins in product((8, 16, 24, 32), repeat=3):
        for stride in (8, 16, 24):
            direct = recovered = 0
            for row, start in enumerate(origins):
                for i in range(2 if row else 4):
                    weight = ((i+2*(row-1)) << 23 if row
                              else 1 ^ (i << 1) ^ (field.power(i, 3) << 23))
                    target = start+stride*i
                    if counts[6, target] % 2:
                        recovered ^= weight
                    if truth[target] % 2:
                        direct ^= weight
            assert recovered == direct
            words[direct] += 1
    print("mixed", sum(words.values()), "distinct", len(words))


def large():
    stats = Counter()
    for k in (19, 32, 61, 97, 192):
        for m in (2*k-2, 2*k-1):
            for r, s in [(-7, 9), (-1, 2), (2**(k-5)-1, -2**(k-6))]:
                target = first(r)+second(s)
                for h in (k+1, k+2, m-1, m):
                    for slope in [split_slope(m, k, r, s)+u*2**k for u in (0, 1)]:
                        assert inverse_ray(m, h, target, r, s, slope) == 1
                        value, c = phase(m, target, slope, 1)
                        assert ((slope*c-1)//4-r) % (2**(m-h)) == 0
                        assert sum(delta(value-slope*r-s+v, 2**m) for v in shifts(m, 2**m)) == 1
                        stats["positive"] += 1
    k = 166096420
    assert 2*(k-1) == 2*k-2 and k-2-67 == 166096351
    print("large", dict(stats))


if __name__ == "__main__":
    orthogonality()
    full()
    large()
