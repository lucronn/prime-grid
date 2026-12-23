"""Exact partial Hasse projections and a simultaneous prime-square certificate."""

from collections import Counter
from math import gcd, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections import levels
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelspacing import NU, WIDTH, best_groups
from structure import primes_through


def root(p):
    """Lift one real split embedding of sqrt(2) to precision p squared."""
    if p % 8 == 7:
        x = pow(2, (p+1)//4, p)
    else:
        z = 2
        while pow(z, (p-1)//2, p) == 1:
            z += 1
        omega = pow(z, (p-1)//8, p)
        x = omega+pow(omega, -1, p)
    x += p*((2-x*x)//p*pow(2*x, -1, p) % p)
    assert (x*x-2) % (p*p) == 0
    assert pow(-3, (p-1)//2, p) == p-1
    return x % (p*p)


def combine(pairs):
    value, period = 0, 1
    for a, p in pairs:
        value += period*((a-value)*pow(period, -1, p) % p)
        period *= p
    return value, period


def spacing(g, groups):
    wheel = prod(p for p in primes_through(65536)
                 if p >= 5 and (p <= 1024 or p % 8 in (1, 7)))
    dyadic = 1 << 47711
    h = len(groups)
    assert (h-1)*g+prod(p*p for _, row in groups for p in row).bit_length()+4 <= NU
    specs = []
    cases = 0
    # Synthetic wheel-unit residues, including y zero at every local prime.
    for x, y in ((1, 0), (-3, 2), (17, 12)):
        assert gcd(x*x-2*y*y, wheel) == 1
        local = []
        for size, row in groups:
            slopes = []
            linear = []
            for p in row:
                assert p > h and pow(2, g, p) == 1
                square = p*p
                stride = wheel*pow(2, NU+2, square) % square
                z = (x+root(p)*y) % square
                multiplier = -z*pow(4*size, -1, p) % p
                beta = (pow(2, g, square)-1)//p
                slope = 4*multiplier*beta*pow(stride//p, -1, p) % p
                slopes.append((slope, p))
                linear.append((p, stride, z, beta))
            step, mod = combine(slopes)
            lower = size*(size-1)//2
            upper = lower+size*(h-size)
            assert mod > WIDTH*(upper-lower+1)
            # Forbidden starts are the left endpoints of cyclic intervals.
            starts = sorted((step*t-WIDTH//2) % mod for t in range(lower, upper+1))
            ends = starts[1:]+[starts[0]+mod]
            avoid = next(a+WIDTH for a, b in zip(starts, ends) if b-a > WIDTH)
            for p, stride, z, _ in linear:
                value = (-z-avoid*stride)*pow(4*size, -1, p*p) % (p*p)
                local.append((value, p*p))
            specs.append((size, lower, upper, linear))
        c, _ = combine([(wheel, dyadic)]+local)
        assert c % dyadic == wheel and (h-1)*g+c.bit_length()+4 <= NU+47711
        for size, lower, upper, linear in specs:
            for total in range(lower, upper+1):
                errors = []
                for p, stride, z, beta in linear:
                    value = z+4*c*(size+p*beta*total)
                    assert value % p == 0
                    errors.append((-value//p*pow(stride//p, -1, p) % p, p))
                i, modulus = combine(errors)
                assert WIDTH//2 <= i <= modulus-WIDTH//2
                cases += 1
        specs.clear()
        print("CRT sample, c bits, groups", x, y, c.bit_length(), h)
    print("All sum classes verified", cases)


def cubes():
    checks = wrong = 0
    for width in (2, 4, 8, 16):
        top = width-1
        for r in range(width):
            for s in range(width):
                live = [i for i in range(width) if i & r == i and (top-i) & s == top-i]
                if live:
                    assert r | s == top and r+s == top+(r & s)
                for mask in range(width):
                    actual = Counter(i & mask for i in live)
                    odd = {i for i, value in actual.items() if value % 2}
                    if r | s != top or (r & s) & ~mask:
                        assert not odd
                    else:
                        assert len(odd) == 1 << (r & s).bit_count()
                        assert all((i & ~(r & s)) == (r & mask & ~s) for i in odd)
                    wrong += bool(odd) != bool(live)
                    checks += 1
    print("Masked cubes, failures without cancellation", checks, wrong)


def tree(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    length = 1 << size.bit_length()
    stride = size//q
    low = stride//(4*wheel)
    inverse = pow(wheel, -1, length//low)
    series = factor(size//2-1)
    stats = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if not y % 3:
            continue
        terms = [e for e, c in coefficients(series, y)[0].items() if c % 2]
        for x0 in range(1, stride, 4):
            norm = 2*y*y-x0*x0
            if (norm+1) % (2 << d) != 1 << d or gcd(norm, wheel) > 1:
                continue
            center = (x0-1)//4
            indices = []
            for i in range(-2*q, 2*q):
                x = x0+i*stride
                n = 2*y*y-x*x
                if n > 0 and x % 3 and multiplicities(x, y, n)[0]:
                    indices.append(i)
            expected = iter(levels(indices, 4*q))
            # First eliminate the low congruence. Keep the signed quotient.
            survivors = []
            for e in terms:
                if (e-center) % low == 0:
                    u, v = divmod(inverse*e, low)
                    w, z = divmod(-inverse*center-1, low)
                    assert v+z == low-1
                    survivors.append((u+w+1, v != 0))
            stats["roots"] += 1
            for depth in range(s+2, -1, -1):
                step = 1 << depth
                high = length//low-1-(4*q-step)
                order = high*low+low-1
                for label in range(step):
                    first = -2*q+(2*q+label) % step
                    bit = next(expected)
                    actual = missing = 0
                    for quotient, carry in survivors:
                        value = quotient+high-first
                        actual ^= (value & high) == high
                        missing ^= ((value-int(carry)) & high) == high
                    assert actual == bit
                    # Free one formerly fixed bit and compare with the exact shifted aliases.
                    drop = 1 << ((label+depth) % (low.bit_length()-1))
                    relaxed = order-drop
                    plus = minus = false_plus = false_minus = 0
                    for e in terms:
                        gap = inverse*(e-center)-first*low
                        plus ^= ((gap+relaxed) & relaxed) == relaxed
                        minus ^= ((gap+order) & relaxed) == relaxed
                        false_plus ^= ((gap-drop+order) & order) == order
                        false_minus ^= ((gap+drop+order) & order) == order
                    assert plus ^ false_plus == minus ^ false_minus == bit
                    stats["nodes"] += 1
                    stats["no carry"] += missing != bit
                    stats["unguarded"] += plus != bit
                    stats["old shift"] += plus != minus
    print("Partial projection", wheel, k, d, s, dict(stats))
    return stats


if __name__ == "__main__":
    spacing(*best_groups())
    cubes()
    all_stats = Counter()
    for shape in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        all_stats.update(tree(*shape))
    assert all_stats["nodes"] == 118960
    print("Combined", dict(all_stats))
