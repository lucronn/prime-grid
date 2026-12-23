"""Low Hasse isolation at actual signed addresses of a wheel row."""

from collections import Counter
from math import gcd

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import K, D_BITS
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up


def constants():
    nu = K-47711
    threshold = 20_000_000
    assert 3*nu < 32*threshold
    shifts = 5*threshold
    divisor = 13_970_000
    bad = (shifts+47712+120+divisor+K//2+4+1+9)-(2*K-D_BITS-24)
    loss = 1+26+divisor-threshold
    print("Sparse-neighbor exponent and translation loss exponent", bad, loss)
    assert max(bad, loss) < -6_000_000


def superset(values, own, scale, low):
    """Compare all split choices for one live term against every neighbor."""
    result = 0
    for e in values:
        if e == own:
            continue
        delta = scale*(e-own) % low
        count = 0
        for u in range(low):
            actual = (scale*own+u) % low
            other = (scale*e+u) % low
            covers = (actual & other) == actual
            assert covers == (actual & delta == 0)
            if covers:
                result |= 1 << u
                count += 1
        assert count == low >> delta.bit_count()
    return result


def run(wheel, k, d, s):
    size = wheel << k
    stride = size >> s
    low = stride//(4*wheel)
    length = 1 << size.bit_length()
    a = pow(wheel, -1, length//low)
    series = {j: [e for e, _ in terms] for j, terms in factor(size//2-1).items()}
    stats = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if y % 3 == 0:
            continue
        for j, right in series.items():
            left = series.get(y//2-1-3*j, ())
            for e in left:
                for f in right:
                    x = 1+4*(e-3*f)
                    n = 2*y*y-x*x
                    if (n+1) % (2 << d) != 1 << d or gcd(n, wheel) > 1:
                        continue
                    assert x % 3 and n > 0
                    b = (x % stride-1)//4
                    total = -1-a*b
                    bad_left = superset(left, e, a, low)
                    bad_right = superset(right, f, -3*a, low)
                    stats["pairs"] += 1
                    stats["neighbor checks"] += len(left)+len(right)-2
                    for u in range(low):
                        v = (total-u) % low
                        index = (a*e+u) % low
                        partner = (-3*a*f+v) % low
                        assert index ^ partner == low-1
                        first = sum((a*z+u) % low & index == index for z in left)
                        second = sum((-3*a*z+v) % low & partner == partner for z in right)
                        bad = (bad_left >> u | bad_right >> v) & 1
                        assert bool(bad) == (first != 1 or second != 1)
                        stats["splits"] += 1
                        stats["isolated"] += 1-bad
                        stats["cancelled factor"] += (first*second) % 2 == 0
    assert 0 < stats["isolated"] < stats["splits"]
    print("Shape", wheel, k, d, s, dict(stats))


if __name__ == "__main__":
    constants()
    run(5, 7, 4, 2)
    run(7, 8, 5, 2)
