"""Check the split 4+4 terminal scan against independent child recurrences.

The two raw inputs are signed dot products before Montgomery finishing.
Use the current five rotated S fields and also test both ordinary joins
on all 64 public fields, covering aligned S inputs in a hybrid layout.
"""

from collections import Counter
from itertools import accumulate, product
from random import Random

from gfn_discovery_parity_check import output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_rotated_carry import (
    FIXED, K, LIMIT, N, ORDER, R, RADICES, VARIABLE, fold, mont, root, times,
)
from gfn_half_fold_check import half_fold


def dot_bounds(q):
    """Also bound every intermediate partial sum by the absolute dot mass."""
    h = q//2
    # The final forward wrapping decoder rounds a signed word times q/R.
    assert (-LIMIT*q+LIMIT)//R == -h and ((LIMIT-1)*q+LIMIT)//R == h
    assert 2*h < LIMIT and q*(2-q) % R == 1
    wrapped = (LIMIT*q+h*h)//R
    dots = [(j+1)*h*h+(7-j)*h*wrapped for j in range(8)]
    assert wrapped < LIMIT and 2*max(dots)+LIMIT*q < 1 << 63
    return dots


def bounds(q, rotated):
    """Integer inequalities for all words and all roots of the indicated order."""
    dot = max(dot_bounds(q))
    raw = (dot+LIMIT*q)//R
    # F subtracts j*q where j is the nearest integer to x/K, ties upward.
    # On each of its five bins, check both extremal values.
    radius = K//2+2*abs(K-q)
    for j in range(-2, 3):
        for x in (max(-LIMIT, j*K-K//2), min(LIMIT-1, j*K+K//2-1)):
            assert fold(x, q) == x-j*q and abs(x-j*q) <= radius
    # The final biased fold ranges over [-pad,q+pad]. If t is the
    # rounded root quotient, |R*w-q*t| <= floor(q/2), hence the final
    # floored product lies in [-ceil(q/4),q+ceil(q/4)].
    pad = max(q-K, 2*(K-q))
    for j in range(-2, 2):
        assert -pad <= j*(K-q) < j*(K-q)+K <= q+pad
    assert (LIMIT*(q//2)+R-1)//R <= (q+3)//4
    assert q+2*max(pad, (q+3)//4) < LIMIT and output_limit(q) < q

    if rotated:
        # Each step adds one raw word to one folded tail. The two half
        # totals and the unfurled anchor sums are bounded by 2*radius.
        assert (q-1) % (2*N) != 0 and (q-1) % ORDER == 0
        assert raw+radius < LIMIT and 3*radius < LIMIT
        correction = (LIMIT*q+2*radius*(q//2))//R
        assert 2*correction+radius < LIMIT
        return raw, radius, raw+radius, 2*correction+radius, 3*radius
    # Narrow T folds the negative child using (x+K/2)>>30.
    # Wide T finishes the two sums/differences of the original dots.
    wide = (2*dot+LIMIT*q)//R
    assert raw+K//2 < LIMIT and raw+radius < LIMIT and wide < LIMIT
    return raw, raw+K//2, raw+radius, wide


def relative(row, q):
    """Exclusive prefix relative to the point between indices 3 and 4."""
    back = 0
    offsets = [0]*8
    for i in range(3, -1, -1):
        back = fold(back+row[i], q)
        offsets[i] = -back
    front = 0
    for i in range(4, 8):
        offsets[i] = front
        front = fold(front+row[i], q)
    sums = list(accumulate(row, initial=0))
    assert (back+front-sums[-1]) % q == 0 and (back-sums[4]) % q == 0
    assert all((u+back-v) % q == 0 for u, v in zip(offsets, sums[:-1], strict=True))
    return back+front, back, offsets


def joined(plain, weighted, w, q):
    """Restore the first inverse pair before undoing the join in matches()."""
    result = []
    inverse = pow(w, -1, q)
    pad = max(q-K, 2*(K-q))
    slack = (q+3)//4
    for x, y in zip(plain, weighted, strict=True):
        assert max(abs(x), abs(y)) < LIMIT
        a = x-q*(x//K)
        b = times(y, inverse, q, False)
        assert -pad <= a <= q+pad and -slack <= b <= q+slack
        result.append((a, b))
    return result


def rotate(dots, v, w, q, fault=None):
    children = []
    for row, t in zip(dots, (v, -v), strict=True):
        total, anchor, offsets = relative([mont(x, q) for x in row], q)
        multiplier = t*pow(t-1, -1, q) % q
        if fault == "halved":
            multiplier = multiplier*((q+1)//2) % q
        correction = times(total, multiplier, q, True)
        children.append((correction, anchor, offsets))
    (dp, a, p), (dn, b, n) = children
    arms = []
    for sign in (1, -1):
        delta = 0 if fault == "anchor" else fold(a+sign*b, q)
        mid = fold(dp+sign*dn-delta, q)
        arms.append([mid-u-sign*z for u, z in zip(p, n, strict=True)])
    return joined(*arms, w, q)


def ordinary(dots, w, q, narrow):
    left, right = dots
    if narrow:
        left = [mont(x, q) for x in left]
        right = [half_fold(mont(x, q), q) for x in right]
    arms = []
    for sign in (1, -1):
        sums = [a+sign*b for a, b in zip(left, right, strict=True)]
        arms.append(sums if narrow else [mont(x, q) for x in sums])
    return joined(*arms, w, q)


def matches(dots, output, w, q, v=None):
    """Test (Z−1)k=Zc in the weighted basis Z^8=±v, or k=c on T."""
    for sign, row in zip((1, -1), dots, strict=True):
        k = [(u+sign*w*z)*(R//2) % q for u, z in output]
        if v is None:
            error = [(x-y) % q for x, y in zip(k, row, strict=True)]
        else:
            # At degrees 1..7, k[i]-k[i+1]=c[i]. The constant
            # coefficient is the wrapped last term minus k[0].
            error = [(k[i]-k[i+1]-row[i]) % q for i in range(7)]
            error.append((sign*v*(k[7]-row[7])-k[0]) % q)
        if any(error):
            return False
    return True


def vectors(q, rng):
    dots = dot_bounds(q)
    for s, t in product((-1, 1), repeat=2):
        yield [s*x for x in dots], [t*x for x in dots]
    yield tuple([rng.randint(-d, d) for d in dots] for _ in range(2))
    # Exercise the signed Montgomery correction cut in opposite directions.
    yield [(LIMIT*q) % R]*8, [((LIMIT-1)*q) % R]*8


def main():
    rng = Random(2026122319)
    stats = Counter()
    print("S raw, radius, scan input, anchor, join",
          *map(max, zip(*(bounds(q, True) for q in VARIABLE), strict=True)))
    for group in FIXED, PRIMES:
        print("Ordinary fields, raw, biased input, narrow join, wide join", len(group),
              *map(max, zip(*(bounds(q, False) for q in group), strict=True)))
    for q in PRIMES:
        omega = root(q, ORDER)
        if q in FIXED:
            # Legal independent dot bounds allow two finishes whose sum
            # overflows without the narrow path's one half-fold. Force
            # the Montgomery correction to the lower signed endpoint.
            peak = max(dot_bounds(q))
            z = peak-(peak-LIMIT*q) % R
            assert 0 < z <= peak and 2*mont(z, q) >= LIMIT
            stats["unfolded overflows"] += 1
        if q in VARIABLE:
            raw = bounds(q, True)[0]
            for cap in (raw, K//2, K//2-1):
                for row in product((-cap, cap), repeat=8):
                    relative(row, q)
                    stats["scan vectors"] += 1
        for exponent in (1, 3, 17, ORDER-1):
            w = pow(omega, exponent, q)
            for dots in vectors(q, rng):
                wide = ordinary(dots, w, q, False)
                narrow = ordinary(dots, w, q, True)
                assert matches(dots, wide, w, q) and matches(dots, narrow, w, q)
                stats["ordinary pairs"] += 1
                stats["unequal representatives"] += wide != narrow
                if q in VARIABLE:
                    for radix in RADICES:
                        v = w*pow(radix, -8, q) % q
                        assert v not in (1, q-1)
                        actual = rotate(dots, v, w, q)
                        assert matches(dots, actual, w, q, v)
                        stats["rotated pairs"] += 1
        if q in VARIABLE:
            unit = ([R]+[0]*7, [0]*8)
            v = omega*pow(RADICES[0], -8, q) % q
            assert matches(unit, rotate(unit, v, omega, q), omega, q, v)
            for fault in ("halved", "anchor"):
                assert not matches(unit, rotate(unit, v, omega, q, fault), omega, q, v)
                stats["rejected "+fault] += 1
    assert stats["rotated pairs"] == 960 and stats["ordinary pairs"] == 1536
    assert stats["rejected anchor"] == stats["rejected halved"] == 5
    print(dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed range checks")
    main()
