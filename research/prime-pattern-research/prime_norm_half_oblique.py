"""Clipped integer projections of the signed norm, with a single signed square root."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt

from prime_norm_half_align import inverse
from prime_norm_half_jump import first, positive, second
from prime_norm_half_rows import roots, strip
from theta_decode import Field


DIRECTIONS = ((0, 1), (1, 0), (1, 1), (1, -1), (1, 2), (2, 1), (1, -3), (3, 1), (-3, 5))


def square_class(value, p):
    """Return False on an impossible residue, None near zero, or one signed branch."""
    w = p+3
    residue = value % 2**w
    if not residue:
        return None
    v = (residue & -residue).bit_length()-1
    unit = residue >> v
    precision = w-v
    if v % 2 or (unit-1) % 2**min(3, precision):
        return False
    if precision < 3:
        return None
    nu = v//2
    z = inverse(True, (unit-1)//8, precision-3) if precision > 3 else 0
    theta = (4*z+1) << nu
    period = 2**(w-nu-1)
    modulus = 2**(precision-1)
    slope = (4*z+1)+modulus//2
    assert (theta**2-value) % (2**w) == 0
    return theta, period, modulus, pow(slope, -1, modulus)


def line_schedule(a, b, label, p):
    """Congruence classes of real lines to inspect when a,b are odd."""
    assert a % 2 and b % 2 and p >= 3
    base, size = 4*a+3*b, 12*a*a+b*b
    offset = 4 if (a-b) % 4 else 0
    constant, rem = divmod((size*label-3*base**2)//4-offset, 8)
    assert not rem

    def preimage(target, bits):
        x = (target-constant) % 2
        known = 1
        while known < bits:
            known = min(bits, 2*known)
            modulus = 2**known
            error = constant-3*base*x-24*x*x-target
            x = (x+error*pow(3*base+48*x, -1, modulus)) % modulus
        return x, 2**bits

    if offset:
        yield preimage(0, 2)
        return
    stop = p//2+1
    for nu in range(2, stop):
        yield preimage(2**(2*nu-3), 2*nu)
    yield preimage(0, 2*stop-3)


def scheduled_lines(a, b, anchor, p, left, end):
    if not a % 2 or not b % 2:
        yield from range(left, end)
        return
    for start, gap in line_schedule(a, b, anchor, p):
        yield from range(left+(start-left) % gap, end, gap)


def squares(coefficients, length, bound, p, branch, stats, integral=None):
    """All signed square contacts of a linear or concave quadratic target."""
    e, f, g = coefficients
    if branch is False:
        stats["no low root"] += 1
        return
    if branch is not None:
        theta, period, modulus, inv = branch
        bottom, top = -((bound+theta)//period), (bound-theta)//period
        if top < bottom:
            stats["empty clip"] += 1
            return
        odd = integral[0] if integral else 1
        if max(1, length-1)*(top-bottom) < modulus*odd:
            scale = 2**(p+3)
            assert (e-theta**2) % scale == f % scale == g % (scale*modulus) == 0
            start, step = inv*((e-theta**2)//scale), inv*(f//scale)
            if integral:
                odd, intercept, slope = integral
                stats["needs odd modulus"] += max(1, length-1)*(top-bottom) >= modulus
                inverse_mod = pow(modulus, -1, odd)
                start += modulus*((intercept-start)*inverse_mod % odd)
                step += modulus*((slope-step)*inverse_mod % odd)
            line = strip(length, bottom, top, start, step, modulus*odd, stats)
            stats["strips"] += 1
            if line is None:
                return
            c, h, d = line
            x, y = theta*d+c*period, h*period
            for i in roots(y*y-d*d*g, 2*x*y-d*d*f, x*x-d*d*e):
                j, rem = divmod(c+h*i, d)
                if not rem and 0 <= i < length and bottom <= j <= top:
                    value = theta+period*j
                    assert value**2 == e+i*f+i*i*g
                    stats["missed tangent"] += j % 2
                    yield i, value
            return
    assert not integral
    stats["singular" if branch is None else "wide"] += 1
    for i in range(length):
        value = e+i*(f+i*g)
        stats["direct square"] += 1
        if value >= 0 and isqrt(value)**2 == value:
            yield i, isqrt(value)


def restore(a, b, line, value, label, stats, sign=None):
    """Test both signs after solving one half of the square congruence."""
    size, proj = b*b+12*a*a, 16*line+4*a+3*b
    for theta in ({value, -value} if sign is None else {sign*value}):
        x, rx = divmod(3*a*proj+b*theta, size)
        y, ry = divmod(b*proj-4*a*theta, size)
        if rx or ry:
            stats["nonintegral inverse"] += 1
            continue
        if x % 4 != 1 or y % 16 != 3:
            stats["wrong signs"] += 1
            continue
        r, s = (x-1)//4, (y-3)//16
        assert a*r+b*s == line and 4*x*x+3*y*y == label
        stats["other sign"] += theta != value
        stats["zero"] += theta == 0
        yield r, s


def read(a, b, anchor, gap, length, p, grouped, stats, cache, extra=0):
    """Terminal lines varying i, or lower keys varying the integer line lift."""
    size, shift = 12*a*a+b*b, 4*a+3*b
    last = anchor+(length-1)*gap
    radius = isqrt(size*last//3)
    left, right = -((radius+shift)//16), (radius-shift)//16
    period = 2**p
    assert gap % (32*period) == 0 and gcd(a, b) == 1
    answers = []
    step = period*2**extra if grouped else 1
    end = min(right+1, left+step) if grouped else right+1
    for line in scheduled_lines(a, b, anchor, p, left, end):
        proj = 16*line+shift
        e = (size*anchor-3*proj*proj)//4
        key = a, b, p, e % (8*period)
        if key not in cache:
            cache[key] = square_class(e, p)
            stats["root setups"] += 1
        else:
            stats["shared"] += 1
        if grouped:
            visits = (right-line)//step+1
            for i in range(length):
                target = anchor+i*gap
                bound = isqrt(size*target//4)
                coeffs = (e+i*size*gap//4, -24*proj*step, -192*step**2)
                for z, value in squares(coeffs, visits, bound, p, cache[key], stats):
                    ell = line+step*z
                    for r, s in restore(a, b, ell, value, target, stats):
                        answers.append((i, r, s))
            continue
        bound = isqrt((size*last-3*proj*proj)//4)
        coeffs = e, size*gap//4, 0
        for i, value in squares(coeffs, length, bound, p, cache[key], stats):
            for r, s in restore(a, b, line, value, anchor+i*gap, stats):
                answers.append((i, r, s))
    return sorted(answers)


def variable(label, base_bits, stop, cache, stats):
    """One (1,1) projected strip per lower key at precision base_bits+nu."""
    radius = isqrt(13*label//3)
    left, right = -((radius+7)//16), (radius-7)//16
    schedule = list(line_schedule(1, 1, label, 2*stop-2))
    answers = []
    for nu, (start, step) in enumerate(schedule, 2):
        period = 2**(base_bits+nu)
        first_line = left+(start-left) % step
        if nu == stop:
            for ell in range(first_line, right+1, step):
                stats["tail lines"] += 1
                e = (13*label-3*(16*ell+7)**2)//4
                if isqrt(e)**2 == e:
                    answers.extend(restore(1, 1, ell, isqrt(e), label, stats))
            continue
        for ell in range(first_line, min(left+period, right+1), step):
            proj = 16*ell+7
            e = (13*label-3*proj*proj)//4
            key = period, e % (8*period)
            if key not in cache:
                cache[key] = square_class(e, base_bits+nu)
                stats["setups"] += 1
            else:
                stats["shared"] += 1
            branch = cache[key]
            assert branch and branch[1] == 2**(base_bits+2)
            coeffs = e, -24*proj*period, -192*period**2
            visits = 1+(right-ell)//period
            stats["multiple lifts"] += visits > 1
            for z, value in squares(coeffs, visits, isqrt(13*label//4), base_bits+nu, branch, stats):
                answers.extend(restore(1, 1, ell+period*z, value, label, stats))
    return sorted(answers)


def rings():
    stats = Counter()
    for p in range(3, 9):
        modulus = 2**(p+3)
        direct = defaultdict(set)
        for x in range(modulus):
            direct[x*x % modulus].add(x)
        for value in range(modulus):
            branch = square_class(value, p)
            if branch is None:
                stats["near zero"] += 1
            elif branch is False:
                assert not direct[value]
            else:
                theta, period, _, _ = branch
                predicted = {x for t in (theta, -theta % period) for x in range(t, modulus, period)}
                assert predicted == direct[value]
                stats["signed classes"] += 1
            stats["residues"] += 1
        for a, b in DIRECTIONS:
            if not a % 2 or not b % 2:
                continue
            for label in (31, 127, 511):
                schedule = list(line_schedule(a, b, label, p))
                covered = Counter(line for start, gap in schedule for line in range(start, 2**p, gap))
                for line in range(2**p):
                    e = ((12*a*a+b*b)*label-3*(16*line+4*a+3*b)**2)//4
                    branch = square_class(e, p)
                    assert covered[line] <= 1
                    assert not direct[e % modulus] or covered[line]
                    assert branch is False or covered[line]
                    stats["line classes"] += 1
    print("rings", dict(stats))


def panels():
    stats = [Counter(), Counter()]
    total = Counter()
    for k in (7, 8, 9, 10):
        p, half = k-4, 2**(k-4)
        grid = defaultdict(list)
        for r, s in product(range(-2*half, 2*half), range(-half, half)):
            grid[31+32*(first(r)+second(s))].append((r, s))
        norms = positive(2**(2*k)-1)
        cache = {}
        for multiplier, high in product((1, 2, 3, 4), (False, True)):
            gap = 96*half*multiplier
            origin = 31+96*((2**(2*k)-32-3*gap)//96) if high else 31
            for a, b in DIRECTIONS:
                direct = sorted((i, r, s) for i in range(4) for r, s in grid[origin+i*gap])
                assert all(len(grid[origin+i*gap]) == norms[origin+i*gap] for i in range(4))
                for grouped in (False, True):
                    result = read(a, b, origin, gap, 4, p, grouped, stats[grouped], cache)
                    assert result == direct
                    for bits in (k-4, k-3, k-2):
                        by_key = Counter(((a*r+b*s) % 2**bits, i) for i, r, s in result)
                        assert by_key == Counter(((a*r+b*s) % 2**bits, i) for i, r, s in direct)
                        total["projected lists"] += 1
                wider = read(a, b, origin, gap, 4, p, True, total, cache, extra=1)
                assert wider == direct
                total["panels"] += 1
                total["records"] += len(direct)
    for grouped in (False, True):
        hits = read(1, -3, 1183, 3072, 4, 5, grouped, stats[grouped], {})
        assert (0, 3, -1) in hits
        assert stats[grouped]["zero"] and stats[grouped]["other sign"]
        assert stats[grouped]["nonintegral inverse"] and stats[grouped]["missed tangent"]
        print("grouped" if grouped else "integer", dict(stats[grouped]))
    print("panels", dict(total))


def masks(p):
    field = Field(22)
    norms = positive(31+96*(3+7*4*2**p))
    stats, lower = Counter(), Counter()
    for multiplier in range(1, 5):
        gap, cache, keys = 96*2**p*multiplier, {}, {}
        partial = {}
        for n, a in product((4, 8), range(4)):
            hits = read(1, 1, 31+96*a, gap, n, p, False, stats, cache)
            partial[n, a] = Counter(i for i, _, _ in hits)
            if p == 10 and n == 8:
                for i in range(n):
                    label = 31+96*a+i*gap
                    result = variable(label, 6, 4, keys, lower)
                    assert result == [(r, s) for j, r, s in hits if i == j]
                    assert len(result) == norms[label]
                    lower["positions"] += 1
        for origins in product(range(4), repeat=3):
            actual = expected = 0
            for row, a in enumerate(origins):
                n = 4 if row else 8
                for i in range(n):
                    tag = (1 ^ (i << 1) ^ (field.power(i, 3) << 23) if row == 0
                           else (i+4*(row-1)) << 23)
                    if partial[n, a][i] % 2:
                        actual ^= tag
                    if norms[31+96*a+i*gap] % 2:
                        expected ^= tag
            assert actual == expected
            stats["mixed"] += 1
    print("mixed", dict(stats))
    if p == 10:
        assert stats["strips"] and lower["multiple lifts"] and lower["shared"]
        assert not lower["wide"] and not lower["singular"]
        print("variable", dict(lower))


def common():
    p = 10
    origin, step = 2**(p+5)-1, 96*2**p
    assert origin % 96 == 31
    stats, cache = Counter(), {}
    norms = positive(origin+31*step)
    for length, a in ((8, 3), (4, 0), (4, 1), (4, 2)):
        anchor = origin+a*step
        before = len(cache)
        result = read(1, 1, anchor, 4*step, length, p, False, stats, cache)
        assert not before or before == len(cache)
        counts = Counter(i for i, _, _ in result)
        assert all(counts[i] == norms[anchor+i*4*step] for i in range(length))
    print("common", dict(stats))


def terminal(a, b, key, p, label, stats):
    size, shift = 12*a*a+b*b, 4*a+3*b
    period = 2**p
    radius = isqrt(size*label//3)
    left, right = -((radius+shift)//16), (radius-shift)//16
    origin = left+(key-left) % period
    if origin > right:
        return []
    length = 1+(right-origin)//period
    proj = 16*origin+shift
    e = (size*label-3*proj*proj)//4
    branch = square_class(e, p)
    if branch is False:
        return []
    if branch is None or (branch[0] & -branch[0]) > 2**3:
        return None
    theta, stride, _, _ = branch
    if b:
        u = pow(a, -1, abs(b))
        v = (1-a*u)//b
    else:
        u, v = a, 0
    assert a*u+b*v == 1
    content = 4*(size & -size)
    odd = 4*size//content
    beta = 4*(b*u-12*a*v)
    intercept = b-9*a+beta*origin
    coeffs = e, -24*proj*period, -192*period**2
    answers = []
    for sign in (-1, 1):
        if (sign*intercept-theta) % content:
            stats["incompatible sign"] += 1
            continue
        inv = pow(stride, -1, odd)
        congruence = odd, inv*(sign*intercept-theta), inv*sign*beta*period
        bound = isqrt(size*label//4)
        for z, value in squares(coeffs, length, bound, p, branch, stats, congruence):
            ell = origin+period*z
            answers.extend(restore(a, b, ell, value, label, stats, sign))
    return sorted(answers)


def large_coefficients():
    stats = Counter()
    p, huge = 12, 2**70
    directions = DIRECTIONS+((huge+1, huge+3), (huge, huge+1), (1, -huge), (huge-3, huge+1))
    for z in range(1, 13):
        label = 4*(1+4*3*z)**2+3*(3+16*(121*z-500))**2
        assert label < 2**(2*p+6) and label % 96 == 31
        true = []
        for r in range(-2**p, 2**p):
            y2, rem = divmod(label-4*(4*r+1)**2, 3)
            if not rem and y2 >= 0 and isqrt(y2)**2 == y2:
                y = isqrt(y2)
                if y % 16 != 3:
                    y = -y
                assert y % 16 == 3
                true.append((r, (y-3)//16))
        for a, b in directions:
            marked = defaultdict(list)
            for r, s in true:
                marked[(a*r+b*s) % 2**p].append((r, s))
            for key in set(marked) | {(i+1) % 2**p for i in marked}:
                result = terminal(a, b, key, p, label, stats)
                if result is None:
                    stats["outside test valuation"] += 1
                    continue
                assert result == marked[key]
                stats["keys"] += 1
                stats["hits"] += len(result)
    assert stats["needs odd modulus"] and stats["incompatible sign"] and stats["other sign"]
    print("large", dict(stats))


def physical():
    k, t, length = 166_096_420, 117_521_795, 2**22
    w = t+3
    h = (2*w-k-26)//3+1
    assert h == 22_982_384 and 2*h-3 == 45_964_765
    for fraction, bits in ((F(1), 110_730_946), (F(1, 2), 110_730_945)):
        bound = F(255, 256)*(fraction-F(1, length))+F(1, 2**27)+F(1, 2**55)
        value = F(13, 3)*bound
        scaled = isqrt(value*10**24//144)
        assert scaled**2 <= value*10**24/144 < (scaled+1)**2
        print("row fraction, upper strips per 2^(k-3)", fraction, (scaled+1)/10**12)
        factor = 2**(3*bits-2*k+7)
        assert (13*bound)**2 < 3*factor**2 < 64*(13*bound)**2
        assert t-bits > 6_790_840
    assert 2**67 > 365*86400*320*10**9*8


if __name__ == "__main__":
    rings()
    panels()
    masks(4)
    masks(10)
    common()
    large_coefficients()
    physical()
