"""Theta seed, odd sections and conjugate products for the two-layer mark."""

from itertools import product
from math import comb, gcd, isqrt, lcm, prod

from quadratic_line_radius_strip_singular_grid_cmspintail import factors


def bits(indices):
    series = 0
    for index in indices:
        series ^= 1 << index
    return series


def times(poly, indices, top):
    result = 0
    for index in indices:
        result ^= poly << index
    return result & ((1 << (top+1))-1)


def section3(poly, top):
    return bits(i for i in range(top//3+1) if (poly >> (3*i)) & 1)


def squares(top, depth=0, residue=1):
    for x in range(1, isqrt(top)+1, 2):
        w = x if x % 4 == 1 else -x
        if (w-residue) % (4 << depth) == 0:
            yield x*x


def theta_seed(top, exclude_five):
    left = bits(2*x for x in squares(top//2) if x % 5 or not exclude_five)
    return times(left, (5*x for x in squares(top//5)), top)


def ordered_bit(prime_powers, parts=8, exclude_seven=False):
    if prod(pow(p, e, 40) for p, e in prime_powers) % 40 not in (7, 23):
        return 0
    if exclude_seven and any(p == 7 and e for p, e in prime_powers):
        return 0
    total = prod(comb(e+parts-1, parts-1) for _, e in prime_powers)
    assert total % parts == 0
    return (total//parts) % 2


def check_series(top):
    tau = [0]*(top+1)
    for d in range(1, top+1, 2):
        for n in range(d, top+1, 2*d):
            tau[n] += 1
    indices = [n for n in range(7, top+1, 8) if n % 5 in (2, 3)]
    seed = [n for n in indices if tau[n] % 4 == 2]
    assert bits(seed) == theta_seed(top, True)
    raw = theta_seed(top, False)
    assert (raw >> 55) & 1 and 55 not in seed
    mark = 0
    for b in range(1, isqrt(isqrt(top//7))+1, 2):
        for a in range(1, isqrt(top//7)//(b*b)+1, 2):
            scale = a*a*b**4
            if scale % 5:
                for n in seed:
                    if scale*n > top:
                        break
                    mark ^= 1 << (scale*n)
    ordered = bits(n for n in indices if ordered_bit(factors(n)))
    assert mark == ordered
    for lo, hi in ((0, 8192), (8193, top)):
        window = ((1 << (hi-lo+1))-1) << lo
        print(lo, hi, "ordinary, two-layer, changed", (bits(seed) & window).bit_count(),
              (mark & window).bit_count(), ((mark ^ bits(seed)) & window).bit_count())
    return mark


def check_addresses(mark):
    count = hits = 0
    for k in range(7):
        target = 8 << (2*k)
        for depth in range(k+2):
            for address in range(1 << depth):
                residue = pow(5, address, 4 << depth)
                powers = list(squares(target, depth, residue))
                actual = times(mark, powers, target) >> target
                expected = sum(ordered_bit(factors(target-u)) for u in powers) % 2
                assert actual == expected
                count += 1
                hits += actual
    print("addressed coefficients, ones", count, hits)


def check_cubic(mark, top):
    lifted = [n*3**7 for n in range(1, top//(3**8)+1) if (mark >> n) & 1]
    assert section3(mark, top) == bits(lifted)
    assert lifted[0] == 7*3**7 and lifted[0] != 7*3
    for depth, residue in ((0, 1), (2, 5)):
        powers = list(squares(top, depth, residue))
        threes = [x for x in powers if x % 3 == 0]
        units = [x for x in powers if x % 3]
        # Product at the two nontrivial cubic roots of unity.
        conjugates = bits(2*x for x in powers) ^ times(bits(threes), units, top)
        norm = section3(times(conjugates, powers, top), top)
        numerator = times(mark, powers, top)
        left = section3(times(numerator, (n for n in range(top+1)
                                         if (conjugates >> n) & 1), top), top)
        assert left == times(norm, lifted, top//3)
        order = (left & -left).bit_length()-1
        assert order == min(powers)+7*3**7
        if depth == 0:
            assert times(norm, (3*x for x in squares(top//9)), top//3) == bits(
                4*x for x in squares(top//12))
        print("cubic depth, order", depth, order)


def sparse_checks():
    checks = 0
    for support in ((3,), (13,), (17,), (41,), (3, 13), (13, 17)):
        for valuations in product(range(17), repeat=len(support)):
            for core_exponent in (1, 3, 7, 9, 15, 17):
                core = [(7, core_exponent)]
                left = ordered_bit(core+[(p, e+1) for p, e in zip(support, valuations)])
                right = 0
                if min(valuations) >= 7:
                    right = ordered_bit(core+[(p, e-7) for p, e in zip(support, valuations)])
                assert left == right
                checks += 1
    assert ordered_bit([(7, 1)]) and ordered_bit([(3, 8), (7, 1)])
    print("sparse sections", checks)


def congruence_permutations():
    for sections in ((3, 13), (17, 39)):
        matrices = translates = enlarged = 0
        for level, s in product((1, 2, 3, 5, 13), sections):
            c = lcm(level, s)
            for d in range(1, c+1, level):
                if gcd(c, d) != 1:
                    continue
                a = pow(d, -1, c)
                b = (a*d-1)//c
                seen = set()
                for i in range(s):
                    j = (b+i*d)*pow(a+i*c, -1, s) % s
                    seen.add(j)
                    x, y = a+i*c, (b+i*d-j*(a+i*c))//s
                    z, w = s*c, d-j*c
                    assert (x, x*j+s*y, z, z*j+s*w) == (a+i*c, b+i*d, s*c, s*d)
                    assert x*w-y*z == 1 and (x-1) % level == (w-1) % level == z % level == 0
                    translates += 1
                assert len(seen) == s
                matrices += 1
                enlarged += (d-1) % s != 0
        assert enlarged
        print("sections, matrices, translates, nontrivial diagonal", sections,
              matrices, translates, enlarged)


def refinement():
    congruence_permutations()
    sparse = comparisons = changed = 0
    for parts in (4, 8):
        for masked in (False, True):
            first = next(n for n in range(1, 24) if ordered_bit(factors(n), parts, masked))
            assert first == (23 if masked else 7)
            for s in (3, 13, 17, 39):
                primes = [p for p, _ in factors(s)]
                for powers in product(range(2*parts), repeat=len(primes)):
                    for core in (7, 23, 47):
                        left = [(core, 1)]+[(p, e+1) for p, e in zip(primes, powers)]
                        expected = 0
                        if min(powers) >= parts-1:
                            right = [(core, 1)]+[(p, e-parts+1) for p, e in zip(primes, powers)]
                            expected = ordered_bit(right, parts, masked)
                        assert ordered_bit(left, parts, masked) == expected
                        sparse += 1
                assert ordered_bit(factors(first*s**parts), parts, masked)
        for k in range(8):
            target = 8 << (2*k)
            for depth in range(k+2):
                for address in range(1 << depth):
                    residue = pow(5, address, 4 << depth)
                    original = seed = selector = 0
                    for u in squares(target, depth, residue):
                        n = target-u
                        mark = ordered_bit(factors(n), parts)
                        original ^= mark
                        seed ^= ordered_bit(factors(n), parts, True)
                        selector ^= mark if u % 7 != target % 7 else 0
                    assert selector == seed
                    comparisons += 1
                    changed += original != selector
    assert changed
    print("sparse checks, mask comparisons, changed", sparse, comparisons, changed)


if __name__ == "__main__":
    bound = 65536
    series = check_series(bound)
    check_addresses(series)
    check_cubic(series, bound)
    sparse_checks()
    refinement()
