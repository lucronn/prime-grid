"""Minus runs counted at a signed projection in the discriminant minus-seven ring."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinjoin import raw_labels, signed
from quadratic_line_radius_strip_singular_grid_cmspinmove import direct
from quadratic_line_radius_strip_singular_grid_cmspinprimitive import factors


def counts(delta, h, odd):
    ordinary = primitive = 1
    for prime in factors(odd):
        exponent = 0
        while odd % prime == 0:
            exponent += 1
            odd //= prime
        if prime == 7:
            ordinary *= 2
            if exponent == 1:
                primitive *= 2
            elif exponent == 2:
                primitive *= 2-int(delta % 49 == 0)
            else:
                primitive *= 2*int(h % 49 != 0)
            continue
        split = prime % 7 in (1, 2, 4)
        local = exponent+1 if split else int(exponent % 2 == 0)
        ordinary *= local
        if h % prime == 0:
            local = 2 if split else 0
        primitive *= local
    return ordinary, primitive


def distribution(delta, stats):
    ordinary, primitive = Counter(), Counter()
    total = 0
    for a in range(1, isqrt((7*delta-1)//20)+1, 2):
        # Odd A and |C|, keeping the two A signs separately.
        for c in range(1, isqrt((7*delta-20*a*a)//140)+1, 2):
            square = 7*delta-20*a*a-140*c*c
            root = isqrt(square)
            if root*root != square:
                continue
            h = signed(root)
            for u in (-a, a):
                if (h-6*u) % 7:
                    continue
                w = (h-6*u)//7
                r = 3*w+4*u
                cross = c if (u+c) % 4 == 0 else -c
                assert (3*w-r-4*cross) % 16 == 0 and (3*w-r+4*cross) % 16 == 8
                assert w % 4 == 1 and r*r+5*w*w+40*c*c == 2*delta
                ordinary[h] += 1
                primitive[h] += gcd(r, w, cross) == 1
                total += 1
    stats["signed triples"] += total
    return ordinary, primitive


def projected(delta, stats):
    ordinary, primitive = Counter(), Counter()
    for root in range(1, isqrt(7*delta-1)+1, 2):
        difference = 7*delta-root*root
        if difference % 160:
            continue
        h = signed(root)
        m = difference//80
        run = (m & -m).bit_length()-1
        odd = m >> run
        left, right = counts(delta, h, odd)
        square = isqrt(odd)**2 == odd
        good = gcd(h, odd) == 1 or (
            gcd(h, odd) == 7 and odd % 49 == 0 and odd % 343 and delta % 49 == 0
        )
        assert left % 2 == (square and h % 7 != 0)
        assert right % 2 == (square and bool(good))
        if left:
            ordinary[h, run] = left
        if right:
            primitive[h, run] = right
        stats["projection checks"] += 1
        stats["seven checks"] += h % 7 == 0
        stats["omit seven"] += left % 2 != square
        stats["lost primitive seven"] += right % 2 and h % 7 == 0
        stats["full square errors"] += right % 2 != (isqrt(m)**2 == m and bool(good))
    return ordinary, primitive


def test_delta(delta, stats):
    a, b = distribution(delta, stats)
    left, right = projected(delta, stats)
    assert a == Counter({h: count for (h, _), count in left.items()})
    assert +b == Counter({h: count for (h, _), count in right.items()})
    stats["integer shells"] += 1


def word_check(n, stats):
    runs = Counter()
    visible = Counter()
    fixed = Counter()
    axis = Counter()
    for head in product((-1, 1), repeat=n-1):
        word = head+((1 if head.count(1) % 2 else -1),)
        z, vector = direct(word)
        r, w, cross = vector
        content = gcd(*vector)
        stats["words"] += 1
        if not cross:
            fixed[z, False] += 1
            fixed[z, True] += content == 1
        if 1 not in word:
            axis[z, False] += 1
            axis[z, True] += content == 1
            assert (4 << n)-z*z == 7*content*content
            continue
        if word[0] != 1 or word[-1] != -1:
            continue
        length = word[::-1].index(1)
        h, a = (3*r+5*w)//2, (r-3*w)//4
        m = (a*a+7*cross*cross)//4
        assert h % 4 == 1 and cross % 2
        assert (m & -m) == 1 << length
        runs[z, h, length] += 1
        visible[z, h, length] += content == 1
        stats["runs"] += 1
    for z, delta in raw_labels(n):
        for is_primitive, predictions in enumerate(projected(delta, stats)):
            actual = visible if is_primitive else runs
            for (h, length), count in predictions.items():
                assert actual.pop((z, h, length), 0) == count
            marked = sum(v for (_, length), v in predictions.items() if length % 2)
            correction = axis[z, bool(is_primitive)]
            answer = fixed[z, bool(is_primitive)] % 2
            assert (marked+correction) % 2 == answer
            stats["slots"] += 1
            stats["omit axis"] += marked % 2 != answer
            stats["all runs errors"] += (sum(predictions.values())+correction) % 2 != answer
    assert not runs and not +visible


if __name__ == "__main__":
    for first, last in ((7, 511), (519, 4095)):
        stats = Counter()
        for delta in range(first, last+1, 8):
            if delta % 5:
                test_delta(delta, stats)
        print("Norm range", first, last, dict(stats))
    for lengths in ((3, 5, 7, 9), (11, 13)):
        stats = Counter()
        for n in lengths:
            word_check(n, stats)
        print("Word lengths", lengths, dict(stats))
