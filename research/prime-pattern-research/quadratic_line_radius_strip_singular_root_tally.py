"""Interval counts for dyadic Riesel windows of Euler's seventh power."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from pell import floor_sum
from quadratic_line_radius_strip_singular_riesel_window import root_block, triangular_root
from structure import primes_through


def form(i, j):
    return 2*i*(3*i-1)+j*(2*j+1)


def classes(a, b, c, modulus):
    """Disjoint dyadic progressions solving a*t²+b*t+c = 0 mod modulus."""
    offset, stride = 0, 1
    while True:
        common = gcd(a, b, c, modulus)
        a, b, c, modulus = a//common, b//common, c//common, modulus//common
        if modulus == 1:
            return [(offset, stride)]
        if b % 2:
            solutions = []
            for x in (0, 1):
                if ((a+b)*x+c) % 2:
                    continue
                precision = 2
                while precision < modulus:
                    precision = min(modulus, precision**2)
                    error = (a*x+b)*x+c
                    x = (x-error*pow(2*a*x+b, -1, precision)) % precision
                solutions.append((offset+stride*x, stride*modulus))
            return solutions
        if a % 2 == 0:
            return []
        digit = c % 2
        offset += stride*digit
        stride *= 2
        a, b, c = 4*a, 2*b+4*a*digit, c+(a+b)*digit


def affine_row(i, residue, length):
    j = triangular_root((residue-form(i, 0)) % length, length)
    inverse = pow(4*j+1, -1, length)
    slope = (2-12*i)*inverse % length
    intercept = ((residue-form(i, j))//length)*inverse % length
    return j, slope, intercept


def prefix_points(i, residue, length, box):
    """Return the count and at most two initial points of one lattice line."""
    j, slope, intercept = affine_row(i, residue, length)
    imin, imax, jmin, jmax = box
    umin, umax = -((i-imin)//length), (imax-i)//length
    vmin, vmax = -((j-jmin)//length), (jmax-j)//length
    base = intercept+slope*umin

    def count(width):
        return (floor_sum(width, length, -slope, vmax-base)
                -floor_sum(width, length, -slope, vmin-1-base))

    width = umax-umin+1
    number = count(width)
    initial = []
    for rank in range(1, min(number, 2)+1):
        lo, hi = 0, width
        while hi-lo > 1:
            mid = (lo+hi)//2
            if count(mid) < rank:
                lo = mid
            else:
                hi = mid
        u = umin+lo
        v = vmin+(slope*u+intercept-vmin) % length
        assert v <= vmax
        initial.append((i+length*u, j+length*v))
    return number, initial


def lines(residue, modulus, size, length):
    end = residue+(2*size-1)*modulus
    si, sj = isqrt(1+6*end), isqrt(1+8*end)
    box = -((si-1)//6), (si+1)//6, -((sj+1)//4), (sj-1)//4
    assert (box[1]-box[0])*(box[3]-box[2]) < length**3
    assert box[3]-box[2] < length**2
    for prefix in range(length):
        number, initial = prefix_points(prefix, residue, length, box)
        if not number:
            continue
        i, j = initial[0]
        c, rem = divmod(form(i, j)-residue, length**2)
        assert rem == 0
        if number == 1:
            # Any positive leading coefficient works on t = 0.
            yield number, 1, 0, c
            continue
        i1, j1 = initial[1]
        d, e = (i1-i)//length, (j1-j)//length
        a = 6*d*d+2*e*e
        b, rem = divmod((12*i-2)*d+(4*j+1)*e, length)
        assert rem == 0
        yield number, a, b, c


def cumulative(line, roots, threshold):
    """Count a whole sublevel of the line, with one floor difference per class."""
    number, a, b, c = line
    delta = b*b+4*a*(threshold-c)
    if delta < 0:
        return 0
    radius = isqrt(delta)
    low = max(0, -((b+radius)//(2*a)))
    high = min(number-1, (radius-b)//(2*a))
    if high < low:
        return 0
    return sum((high-x)//step-(low-1-x)//step for x, step in roots)


def positive_count(label):
    count = 0
    for y in range(1, isqrt(label//3)+1, 2):
        square = label-3*y*y
        twice_x = isqrt(square)
        count += twice_x % 4 == 2 and twice_x**2 == square
    return count


def draw(a, w, index):
    d = 1 << a
    low = d*((2*pow(d, -1, 3)) % 3+3*index)-1
    return (low-7)//24, 1 << (3*a-8-w), 1 << w, d//4


def check_block(parameters, stats):
    residue, modulus, size, length = parameters
    ratio, rem = divmod(modulus, length**2)
    assert rem == 0 and 4*size*modulus == length**3
    prefix_counts = [0]*(size+1)
    packed = first_only = loose = total = 0
    for line in lines(*parameters):
        number, a, b, c = line
        total += number
        stats["lines"] += 1
        stats["multi"] += number > 1
        stats["longest"] = max(stats["longest"], number)
        roots = classes(a, b, c, ratio)
        for index in range(size+1):
            threshold = (size+index-1)*ratio
            prefix_counts[index] += cumulative(line, roots, threshold)
        for x, step in roots:
            for t in range(x, number, step):
                h, rem = divmod((a*t+b)*t+c, ratio)
                assert rem == 0
                if size <= h < 2*size:
                    packed ^= 1 << (h-size)
                    if not t:
                        first_only ^= 1 << (h-size)
        # Negative control. Round down a fractional high word.
        for t in range(number):
            h = ((a*t+b)*t+c)//ratio
            if size <= h < 2*size:
                loose ^= 1 << (h-size)
    assert total < 5*length
    labels = [24*(residue+h*modulus)+7 for h in range(size, 2*size)]
    direct = [positive_count(label) for label in labels]
    for lo in range(size):
        for hi in range(lo+1, size+1):
            assert prefix_counts[hi]-prefix_counts[lo] == sum(direct[lo:hi])
            stats["intervals"] += 1
    expected = sum((value % 2) << k for k, value in enumerate(direct))
    assert expected == packed == root_block(residue, modulus, size)
    sieve = packed
    for p in primes_through(13)[2:]:
        start = -labels[0]*pow(24*modulus, -1, p) % p
        for k in range(start, size, p):
            sieve &= ~(1 << k)
    assert sieve == sum((value % 2) << k for k, value in enumerate(direct)
                        if gcd(labels[k], 5*7*11*13) == 1)
    stats["blocks"] += 1
    stats["labels"] += size
    stats["marks"] += packed.bit_count()
    stats["screened"] += sieve.bit_count()
    stats["prefixes"] += length
    stats["points"] += total
    stats["first errors"] += (first_only ^ packed).bit_count()
    stats["loose errors"] += (loose ^ packed).bit_count()


def check_classes():
    checks = 0
    for modulus in (2, 4, 8, 16):
        for a, b, c in product(range(modulus), repeat=3):
            roots = classes(a, b, c, modulus)
            assert len(roots) <= 2
            assert sorted(t for x, step in roots for t in range(x, modulus, step)) == [
                t for t in range(modulus) if ((a*t+b)*t+c) % modulus == 0]
            checks += 1
    print("dyadic quadratics", checks)


def obstruction(parameters, m):
    residue, modulus, size, length = parameters
    mu = 2 if m <= 8 else 2+4*((isqrt(m-1)+2)//4)
    assert m <= length//32 and size >= 4
    for i in range(m):
        j, slope, intercept = affine_row(i, residue, m)
        if slope == mu % m:
            break
    else:
        raise AssertionError("missing slope")
    j += m*intercept
    k = 0 if m <= 8 else m//mu
    nu = mu*k-m
    target = isqrt(49*length**3)//16
    x = (nu*i+k*(target-j))//m**2
    y = (-mu*i-target+j)//m**2
    for u, v in product((x, x+1), (y, y+1)):
        left, right = i+m*(u+k*v), j+m*(mu*u+nu*v)
        value = form(left, right)
        assert (value-residue) % m**2 == 0
        assert residue+size*modulus <= value <= residue+(2*size-1)*modulus


def witnesses():
    checks = 0
    for a in range(9, 17):
        for w in (2, a-4):
            draws = 1 << (2*a-5-w)
            for index in (0, draws//3, draws-1):
                for log_m in range(a-6):
                    obstruction(draw(a, w, index), 1 << log_m)
                    checks += 1
    print("noncollinear cells", checks)


def collision_check():
    """Check cancellation at the same address over all compatible low words."""
    for a in range(6, 10):
        length = 1 << (a-2)
        end = length**3//2-1
        stats = Counter()
        for low in range((-pow(3, -1, length//2)) % (length//2), length, length//2):
            rows = [affine_row(i, low, length) for i in range(length)]
            addresses = {}
            bound = isqrt(end//4)
            for i in range(-bound, bound+1):
                root = rows[i % length][0]
                start = root-(root+isqrt(end))//length*length
                for j in range(start, isqrt(end)+1, length):
                    value = form(i, j)
                    if end//2 < value <= end:
                        addresses.setdefault(value, []).append((i, j))
            for log_m in range(2, a-2):
                m = 1 << log_m
                pairs = 0
                active = set()
                for points in addresses.values():
                    for k, (i, j) in enumerate(points):
                        for other_i, other_j in points[:k]:
                            if (other_i-i) % m:
                                continue
                            d, e = (other_i-i)//m, (other_j-j)//m
                            assert d and e and (other_j-j) % m == 0
                            common = d & -d
                            slope = rows[i % length][1]
                            assert (e//common) % 4 == 2 and e % common == 0
                            assert (slope*(d//common)-e//common) % (2*m) == 0
                            pairs += 1
                    if 4*m == length:
                        groups = Counter(i % m for i, j in points)
                        active.update(k for k, v in groups.items() if v % 2)
                        stats["points"] += len(points)
                        stats["with partner"] += sum(v for v in groups.values() if v > 1)
                assert pairs**2*m**6 <= 144*length**9
                stats["bounds"] += 1
                if 4*m == length:
                    stats["pairs"] += pairs
                    stats["groups"] += m
                    stats["empty"] += m-len(active)
        print("equal slopes", a, dict(stats))


if __name__ == "__main__":
    check_classes()
    for heights in ((5, 6), (7,), (8, 9, 10, 11)):
        stats = Counter()
        for a in heights:
            for w in (range(1, a-3) if a <= 7 else (2, 3)):
                draws = 1 << (2*a-5-w)
                indices = range(draws) if a <= 7 else (0, draws//3, draws-1)
                for index in indices:
                    check_block(draw(a, w, index), stats)
        print("heights", heights, dict(stats))
    witnesses()
    collision_check()
