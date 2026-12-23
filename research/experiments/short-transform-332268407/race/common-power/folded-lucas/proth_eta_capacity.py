"""Check the polynomial cover bounds, the skew counterexample and sharpness."""

from math import isqrt
from random import Random

from proth_eta_quarter import Block, COUNT, EXPONENT, J, Y, v2


def prize_bounds():
    # Compare only short integers after cancelling powers of two.
    lower = 83_048_209
    cut = 3*COUNT
    assert (8*cut) == 3 << (4*lower-EXPONENT)
    assert 3 < 2**4 and 83_057_892-lower-1 == 9_682
    r = (EXPONENT+1)//4
    assert 4*r == EXPONENT+1 and (cut+85).bit_length() < r

    top = 83_048_208
    h = 2+3*67_108_855
    shift = 4*top-EXPONENT
    # 3/2 < n^(1/4)/2^top < 8/5, and the upper bound holds for all h.
    assert 16*h > 81 << shift
    assert 625*cut < 4096 << shift
    depth = 2*top
    assert 75*(depth+2) < 3 << 32
    assert 75*(depth+2) < 1 << 34
    assert EXPONENT+1 == 4*83_048_202
    print("Minimum padded seed bits", lower+1, "cost gap in bits", 83_057_892-lower-1)
    print("Full cover exceeds powers of two", top-33, "at label 67108855 and",
          83_048_202-34, "for all labels")


def skew_blocks():
    for r in (9, 14, 21, 30, 90):
        block = Block(4*r-1, 4, r, 1, 1)
        b = block.b
        assert block.height == block.cut*b*b and block.width == 4
        p = Y+J-b*J**2+b*b*J**3
        assert block.cleared(p) == block.modulus*Y+b**3*J**4
        assert block.norm(p) < 1 << block.valuation(p) == block.modulus
        assert not block.pair(1)
    print("Unbalanced counterexamples", 5)


def balanced_blocks():
    rng = Random(2063)
    tested = 0
    for r in (6, 7, 8):
        b = 1 << r
        # L = 12 and 8LW/B^4 = 3 at this exponent.
        m = 4*r-5
        for x in range(1, b, 2):
            block = Block(m, 4, r, x, b//4)
            assert block.width == b and block.height == 3*b
            assert (x+b*block.start)**2 < (block.cut-1) << m
            for j0 in (-b//2, 0, b//2):
                center = x+b*j0
                k = block.k+block.z*j0
                radius = block.height//2
                bound = b*b*radius-abs(center)*radius-block.z*b-abs(k)
                assert center*block.z-b*k == 1
                assert bound >= block.modulus and 5*bound > 2*b*b*radius
            for _ in range(3):
                base = sum(rng.randint(-3, 3)*J**i*Y**j
                           for i in range(3) for j in range(3))
                p = 8*base + block.f*(J-Y+1)
                q = p*block.f
                assert block.valuation(q) == block.valuation(p)+m-r
                assert block.norm(q) >= block.modulus*block.norm(p)
                assert block.norm(p) >= 1 << block.valuation(p)
                tested += 1
    print("Balanced polynomial controls", tested)


def root_count(n, start, stop, direction, real_roots):
    """Test the incidence proof for rational roots in either orientation."""
    degree = len(real_roots)
    v = degree//2
    # Scaled coordinates z = numerator/denominator. All denominators are odd.
    scale_num, scale_den = (16, 9) if direction == "reverse" else (1, 1)
    upper = isqrt(isqrt(n))+1
    depth = (stop-start).bit_length()
    by_cell = {}
    passing = discarded = 0
    for a in range(start | 1, stop+1, 2):
        p, q = (n, a) if direction == "reverse" else (a, 1)
        gaps = [abs(p-root*q) for root in real_roots]
        product = 1
        for gap in gaps:
            product *= gap
        if product and product >> v2(product) >= p**v*q**(degree-v):
            continue
        passing += 1
        if any(2*gap*scale_den < scale_num*q or v2(gap) > depth for gap in gaps):
            discarded += 1
            continue
        charges = 0
        for j, gap in enumerate(gaps):
            t = v2(gap)
            for i, distance in enumerate(gaps):
                s = 0
                while (distance*scale_den << s) < (2*scale_num*upper*q << t):
                    key = (i, j, t, s)
                    by_cell.setdefault(key, []).append(a)
                    s += 1
                charges += s
        assert charges > degree**2
    for (_, _, t, s), trials in by_cell.items():
        assert len({a % (1 << t) for a in trials}) == 1
        assert (len(trials)-1) << s <= 4*upper
    assert discarded <= 2*degree
    assert passing <= 2*degree+(depth+1)*(depth+(upper-1).bit_length()+2+8*upper)
    return passing, len(by_cell)


def finite_counts():
    trials = passing = cells = 0
    for exponent in (17, 21, 25):
        for h in (2, 5, 11):
            n = 1+(h << exponent)
            root = isqrt(n)
            start = root//2+1
            assert 4*(start-1)**2 < n < 4*start**2
            # floor(3*sqrt(n)/4) may exceed 3*floor(sqrt(n))/4 rounded down.
            stop = isqrt(9*n)//4
            for orientation in ("forward", "reverse"):
                mid = (start+stop)//2
                center = n//mid if orientation == "reverse" else mid
                for roots in ((center | 1,)*2, (center-3, center+1, center+5),
                              (center-7, center-7, center+3, center+3)):
                    count, occupied = root_count(n, start, stop, orientation, roots)
                    trials += (stop-(start | 1))//2+1
                    passing += count
                    cells += occupied
    assert passing and cells
    print("Exact odd trials, passing points, occupied incidence cells", trials, passing, cells)


def sharpness():
    checked = 0
    for e in (7, 10, 13):
        scale = 1 << e
        q = scale**2
        n = q*q+1
        for k in range(3, e-1):
            for w in range(1, scale//4, 2):
                a, rem = divmod(3*(q+1)+(w << k), 5)
                if rem:
                    continue
                assert a % 2 and 4*a*a >= n and 16*a*a <= 9*n
                value = 25*a*a-30*(q+1)*a+9*n
                assert value == (5*a-3*(q+1))**2-18*q
                assert v2(value) == 2*k and abs(value) < a << (2*k)
                checked += 1
    print("Integral sharpness examples", checked)


if __name__ == "__main__":
    prize_bounds()
    skew_blocks()
    balanced_blocks()
    finite_counts()
    sharpness()
