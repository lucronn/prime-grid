"""Exact secant tests with a nonlinear range check on both sides of the norm."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt

from flint import fmpz

from prime_norm_half_jump import address, first, positive, second


def line(target, t, r0):
    size = 2**t
    modulus = 4*size
    s0 = address(target, r0, max(t, 1)) % size
    carry = (target-first(r0)-second(s0))//size
    inverse = pow(48*s0+9, -1, modulus)
    intercept = carry*inverse % modulus
    slope = -(4*r0+1+2*size)*inverse % modulus
    return s0, intercept, slope


def lifts(target, t, r0, left, right, bottom, top, stats):
    size = 2**t
    modulus = 4*size
    s0, intercept, slope = line(target, t, r0)
    for r in range(left+(r0-left) % size, right+1, size):
        u = (r-r0)//size
        v = (intercept+slope*u) % modulus
        start = s0+size*v
        step = modulus*size
        assert start == address(target, r, 2*t+2)
        tangent = (start+2*size**2*u) % step
        no_carry = s0+size*(slope*u % modulus)
        stats["tangent errors"] += tangent != start
        stats["carry errors"] += no_carry != start
        stats["lifts"] += 1
        for s in range(bottom+(start-bottom) % step, top+1, step):
            yield r, s


def bracket_count(n, stats):
    target = (n-31)//32
    x = isqrt(8*target+1)
    y = isqrt(32*target//3+9)
    left, right = -((x+1)//4), (x-1)//4
    bottom, top = -((y+3)//16), (y-3)//16
    depth = (target.bit_length()-1)//2
    box = [(r, s, first(r)+second(s)-target)
           for r in range(left, right+1) for s in range(bottom, top+1)]
    exact = {(r, s) for r, s, error in box if error == 0}
    active = {0}
    survivors = set()
    for t in range(depth+1):
        size = 2**t
        full = defaultdict(set)
        for r, s, error in box:
            if error % (4*size*size) == 0:
                full[r % size].add((r, s))
        slopes = {line(target, t, i)[2] for i in range(size)}
        assert slopes == set(range(1 if t == 0 else 3, 4*size, 4))
        next_level = set()
        for i in range(size):
            matches = set(lifts(target, t, i, left, right, bottom, top, stats))
            assert matches == full[i]
            errors = [first(r)+second(s)-target for r, s in matches]
            bracket = bool(errors and min(errors) <= 0 <= max(errors))
            assert not bracket or i in active
            stats["all nodes"] += 1
            stats["tested nodes"] += i in active
            stats["occupied nodes"] += 0 in errors
            stats["passed"] += bracket
            stats["congruence-only false"] += bool(errors and 0 not in errors)
            stats["false brackets"] += bracket and 0 not in errors
            if bracket:
                next_level.update((i, i+size))
                if t == depth:
                    survivors.update(matches)
        active = next_level
    assert survivors == exact
    stats["positions"] += 1
    return len(survivors)


def rows():
    counts = positive(127+480*(7+3*12))
    categories = {True: Counter(), False: Counter()}
    for a, step, i in product(range(8), range(9, 13), range(4)):
        n = 127+480*(a+i*step)
        stats = categories[bool(fmpz(n).is_prime())]
        assert bracket_count(n, stats) == counts[n]
    for prime, stats in categories.items():
        assert stats["tangent errors"] and stats["carry errors"] and stats["false brackets"]
        print("prime" if prime else "composite", dict(stats))


def slope_checks():
    stats = Counter()
    for t in range(1, 8):
        size = 2**t
        modulus = 4*size
        for a in range(size):
            values = [line(a, t, i)[2] for i in range(size)]
            assert sorted(values) == list(range(3, modulus, 4))
            stats["slopes"] += len(values)
        short = Counter()
        for slope in range(modulus):
            shortest = min(max(u, min((u*slope) % modulus, (-u*slope) % modulus))
                           for u in range(1, isqrt(modulus)+1))
            short[shortest] += 1
            # A translated square of side n meets every coset exactly when
            # the largest circular gap of the first n slope multiples is <= n.
            for n in range(1, modulus+1):
                points = sorted({j*slope % modulus for j in range(n)})
                gap = max(b-a for a, b in zip(points, points[1:]+[points[0]+modulus]))
                if n <= 8 and modulus <= 32:
                    hit = {slope*j-i for i, j in product(range(n), repeat=2)}
                    assert (gap <= n) == (len({u % modulus for u in hit}) == modulus)
                if gap <= n:
                    break
            assert n*shortest <= 4*modulus
            stats["translated square thresholds"] += 1
            for odd in (3, 5):
                # Inside one prescribed residue pair the index rectangle
                # consists of consecutive integers in both reduced variables.
                if modulus > 32:
                    continue
                for length in (n, odd*n-1, odd*n):
                    residues = {(x % odd, y % odd, (y-slope*x) % modulus)
                                for x, y in product(range(length), repeat=2)}
                    covers = len(residues) == odd*odd*modulus
                    assert covers == (length >= odd*n)
                    stats["odd tests"] += 1
                    stats["missing odd factor"] += length == n and not covers
        for limit in range(1, isqrt(modulus)+1):
            assert sum(v for h, v in short.items() if h <= limit) <= 6*limit**2
    print("slopes", dict(stats))


def physical():
    k = 166_096_420
    assert 26+10 < 2**7
    assert 24*129**2+9*129 < 26*128**2
    assert 2*128+1 < 128**2
    assert 6*32**2 < 2**13
    for width, odd in ((0, 0), (0, 2), (2**20, 2), (0, 48_574_163), (2**20, 48_574_163)):
        depth = (2*k-2*width-2*odd-128)//3
        bound = 67+3*depth+2*width+2*odd-2*k
        assert bound <= -61 and 3+depth+odd < k-27-width
        print("width, odd bits, depth, exceptional fraction exponent", width, odd, depth, bound)
    assert 365*86400*320*10**9*8 < 2**67


if __name__ == "__main__":
    rows()
    slope_checks()
    physical()
