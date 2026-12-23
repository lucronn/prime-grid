"""Exact weighted secants, complete progression decoders and low-word counts."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal as D
from fractions import Fraction
from itertools import product
from math import gcd, isqrt
from random import Random

import numpy as np

from pell import floor_sum
from prime_norm_window_blocks import inner, mixed_basis
from prime_norm_window_floors import quadratic_clip, strip_line
from prime_norm_window_joint import even_root
from prime_norm_window_load import K_BITS, R, b, f
from prime_norm_window_zero import FALSE, PAIR, RATE, selection, xor_sum


def lift(v, target, step, modulus):
    """x = x0 + slope*i mod modulus at v + step*i."""
    assert step**2 % modulus == 0
    x = even_root(target-b(v), modulus)//2
    return x, -step*(18*v-2)*pow(4*x+1, -1, modulus) % modulus


def affine_class(a, c, modulus):
    common = gcd(a, modulus)
    if c % common:
        return None
    step = modulus//common
    return (c//common)*pow(a//common, -1, step) % step, step


def cardinality(start, step, length):
    return max(0, (length+step-1-start)//step)


@dataclass(frozen=True)
class Boundary:
    """Exact quotient floor and an AP of upward corrections (i,j)."""

    size: int
    base: int
    slope: int
    den: int
    corrections: int = 0
    i0: int = 0
    j0: int = 0
    di: int = 0
    dj: int = 0

    def weighted(self, a, coeff, c, modulus):
        """Signed primitive in j over a*i + coeff*j = c modulo modulus."""
        divisor = gcd(coeff, modulus)
        rows = affine_class(a, c, divisor)
        if rows is None:
            return 0, 0
        start, step = rows
        width = modulus//divisor
        inv = pow(coeff//divisor, -1, width)
        j0 = (c-a*start)//divisor*inv % width
        dj = -(a*step//divisor)*inv % width
        raw = floor_sum(cardinality(start, step, self.size), self.den*width,
                        self.slope*step-self.den*dj,
                        self.base+self.slope*start-self.den*j0)
        allowed = affine_class(a*self.di+coeff*self.dj, c-a*self.i0-coeff*self.j0, modulus)
        correction = cardinality(*allowed, self.corrections) if allowed else 0
        return raw+correction, correction


def boundary(scale, target, v, step, x, dx, modulus, length, h):
    """Compress a whole curved boundary after its affine congruence lift."""
    assert 2 <= h and 1 <= length <= h and 64*h**3 <= scale
    assert step**2 in (modulus, 2*modulus)
    assert scale//128 <= v and v+step*length <= scale//64
    assert 100*modulus <= scale*h*h

    def endpoint(i):
        disc = 1+8*(target-b(v+step*i))
        return (isqrt(h**4*disc)-h*h*(1+4*(x+dx*i)))//(4*modulus)

    first, last = endpoint(0), endpoint(length)
    den = 128*length*h*h
    base, slope = 128*length*first, 128*(last-first)
    width = length*(128+37*h)
    assert length*width < den
    count, i, rem, di, dr = strip_line(base+width, slope, den, length, width)
    if not count:
        return Boundary(length, base, slope, den)
    j = (base+width+slope*i-rem)//den
    dj = (slope*di-dr)//den
    left, right = x+dx*i+modulus*j, v+step*i
    dl, dv = dx*di+modulus*dj, step*di
    assert min(left, left+(count-1)*dl) >= 0
    if count == 1:
        keep = range(int(f(left)+b(right) <= target))
    else:
        keep = quadratic_clip(2*dl*dl+9*dv*dv, (4*left+1)*dl+(18*right-2)*dv,
                              f(left)+b(right)-target, 0, count)
    return Boundary(length, base, slope, den, len(keep),
                    i+di*keep.start, j+dj*keep.start, di, dj)


def exact_arc():
    stats = Counter()
    rng = Random(270)
    weights = [(0, 0, 0, 1), (1, 0, 1, 2), (0, 1, 1, 2), (-3, 6, 2, 12),
               (7, -4, 5, 9), (2, 2, 1, 4), (0, 0, 1, 2)]
    for bits in (18, 23, 27, 32):
        scale = 1 << bits
        h = 1 << ((bits-6)//3)
        for trial in range(96):
            depth = rng.randint(1, min(bits-10, 14))
            modulus, step = 1 << depth, 1 << ((depth+1)//2)
            length = rng.randint(h//2, h)
            v = rng.randrange(scale//128, scale//64-step*length+1)
            column = rng.randrange(length)
            y = v+column*step
            plant = (isqrt(1+8*((scale**2+54)//72-b(y)))-1)//4+2
            point = f(plant)+b(y)
            span = (trial % 9)*modulus
            if trial % 3 == 0:
                span += (scale//(16*h))*modulus
            bottom = point-span if trial % 2 else point
            top = bottom+span
            x, dx = lift(v, bottom, step, modulus)
            if trial % 2:
                x += (scale//modulus+1)*modulus
            low = boundary(scale, bottom-1, v, step, x, dx, modulus, length, h)
            high = boundary(scale, top, v, step, x, dx, modulus, length, h)
            bad_low = boundary(scale, bottom, v, step, x, dx, modulus, length, h)
            pairs = []
            for i in range(length):
                ordinate = v+step*i
                a = (isqrt(1+8*(bottom-1-b(ordinate)))-1)//4
                z = (isqrt(1+8*(top-b(ordinate)))-1)//4
                for normal in range(a+1, z+1):
                    value = f(normal)+b(ordinate)
                    if (value-bottom) % modulus:
                        continue
                    j, rem = divmod(normal-x-dx*i, modulus)
                    assert not rem
                    pairs.append((i, j))
                stats["columns"] += 1
            assert any(i == column for i, j in pairs)
            stats["sites"] += len(pairs)
            stats["multiple"] += len(pairs) > 1
            stats["negative j"] += sum(j < 0 for _, j in pairs)
            stats["corrections"] += high.corrections+low.corrections
            for weight in weights:
                a, coef, c, m = weight
                expected = sum((a*i+coef*j-c) % m == 0 for i, j in pairs)
                upper, up = high.weighted(*weight)
                lower, down = low.weighted(*weight)
                assert upper-lower == expected
                stats["tests"] += 1
                stats["uncorrected parity"] += (up-down) % 2
                stats["wrong edge"] += (upper-bad_low.weighted(*weight)[0]-expected) % 2
                stats["odd"] += expected % 2
    print("lifted arcs", dict(stats))
    assert all(stats[k] for k in ("negative j", "multiple", "wrong edge", "uncorrected parity", "odd"))


def binomial_grid():
    stats = Counter()
    for depth in range(1, 9):
        size = 1 << depth
        step = 1 << ((depth+1)//2)
        for target in (0, 1, -2, 17):
            for form in (b, f):
                table = np.zeros((size, size), dtype=np.uint8)
                for v in range(size):
                    x = even_root(target-form(v), size)//2
                    table[x, v] = 1
                    if form == b:
                        base, shift = lift(v % step, target, step, size)
                        assert (x-base-shift*(v//step)) % size == 0
                        short = step//2
                        reduced = -short*(18*v-2)*pow(4*x+1, -1, size)
                        stats["short failure"] += (f(x+reduced)+b(v+short)-target) % size != 0
                for bit in range(depth):
                    jump = 1 << bit
                    for start in range(0, size, 2*jump):
                        lo = slice(start, start+jump)
                        hi = slice(start+jump, start+2*jump)
                        table[hi, :] ^= table[lo, :]
                        table[:, hi] ^= table[:, lo]
                u, w = np.nonzero(table)
                assert max(u+w) == size-1
                assert sum(u+w == size-1) == (size if form == f else 2)
                stats["transforms"] += 1
                stats["entries"] += size*size
    assert stats["short failure"]
    print("Lucas grids", dict(stats))


def box_line(residue, target, step, scale):
    """One complete physical box on a supplied low residue, at one rank."""
    radius = scale//(8*step)
    x0 = even_root(target-b(residue), step)//2
    derivative = pow(4*x0+1, -1, step)
    slope = -(18*residue-2)*derivative % step
    column = (target-f(x0)-b(residue))//step*derivative % step
    count, j, l, dj, dl = strip_line(column-radius*slope+radius, slope,
                                     step, 2*radius, 2*radius)
    return (count, x0+(l-radius)*step, residue+(j-radius)*step, dl*step, dj*step)


def quadratic_roots(count, x, v, dx, dv, target):
    if not count:
        return ()
    if count == 1:
        return (0,) if f(x)+b(v) == target else ()
    lead = 2*dx*dx+9*dv*dv
    linear = (4*x+1)*dx+(18*v-2)*dv
    disc = linear*linear-4*lead*(f(x)+b(v)-target)
    if disc < 0:
        return ()
    root = isqrt(disc)
    if root*root != disc:
        return ()
    return tuple(z//(2*lead) for z in {-linear-root, -linear+root}
                 if z % (2*lead) == 0 and 0 <= z < 2*lead*count)


def decoded(step, scale, residue, first, stride, period, n, stats):
    sites = []
    for i in range(n):
        line = box_line(residue, first+i*stride, step, scale)
        count, x, v, dx, dv = line
        stats["lines"] += 1
        stats["linear positions"] += count
        stats["multiple"] += count > 1
        for d in range(4):
            for k in quadratic_roots(*line, first+stride*i+period*d):
                sites.append((x+k*dx, v+k*dv, i, d))
    return sites


def tag(sites, n):
    return xor_sum(1+2*(i+n*d) for x, v, i, d in sites)


def box_checks():
    stats = Counter()
    for a, exponent in ((5, 8), (6, 10), (8, 12), (9, 14)):
        step, scale = 1 << a, 1 << exponent
        stride, period, n = 3*step, step**2, 4
        target = (scale*scale+54)//72
        for offset in (0, 1, step-1):
            first = target+offset
            truth = defaultdict(list)
            coordinates = range(-scale//8, scale//8)
            levels = {first+i*stride+d*period: (i, d) for i, d in product(range(n), range(4))}
            xmap = {f(x): x for x in coordinates}
            for v in coordinates:
                for level, (i, d) in levels.items():
                    if level-b(v) in xmap:
                        truth[v % step].append((xmap[level-b(v)], v, i, d))
            collected = []
            for residue in range(step):
                got = decoded(step, scale, residue, first, stride, period, n, stats)
                assert sorted(got) == sorted(truth[residue])
                collected.extend(got)
                stats["residues"] += 1
            stats["exact"] += len(collected)
            stats["translate hits"] += sum(d != 0 for x, v, i, d in collected)
            stats["missing direction"] += tag(collected, n) != tag(
                [z for z in collected if z[0] > 0], n)
            stats["wrong cancellation"] += tag(collected, n) != 0
            assert tag(collected, n) == tag([site for group in truth.values() for site in group], n)
    assert stats["linear positions"] > stats["exact"]
    assert all(stats[k] for k in ("multiple", "translate hits", "missing direction", "wrong cancellation"))
    print("box", dict(stats))



def prepare_word(residue, first, step, height, stride, n):
    x0 = even_root(first-b(residue), step)//2
    coeff = (4*x0+1, 18*residue-2, -stride//step)
    lattice = mixed_basis(coeff, step, (height, height, 4*n))
    common, scale, factors, _, basis, gram = lattice
    assert common == 1
    safe = all(4*norm >= scale**2 for _, norm in gram)
    if not safe:
        assert inner(basis[0], basis[0]) < scale**2
        row = tuple(a//q for a, q in zip(basis[0], factors))
        assert inner(row, coeff) % step == 0
    return x0, safe, lattice


def nearest(lattice, target):
    _, _, factors, origin, basis, gram = lattice
    point = [target*v for v in origin]
    for row, (direction, norm) in reversed(list(zip(basis, gram))):
        move = (inner(point, direction)/norm + Fraction(1, 2))//1
        point = [a-move*b for a, b in zip(point, row)]
    assert all(v % d == 0 for v, d in zip(point, factors))
    return tuple(v//d for v, d in zip(point, factors))


def proposal(data, residue, first, step, height, stride, n, carry=0):
    x0, _, lattice = data
    delta = first+n//2*stride-f(x0)-b(residue)
    assert delta % step == 0
    l, j, z = nearest(lattice, (delta//step+carry) % step)
    radius = height//8
    if -radius <= l < radius and -radius <= j < radius and -n//2 <= z < n//2:
        return x0+l*step, residue+j*step, z+n//2


def finish(site, first, stride, period):
    if site is not None:
        x, v, i = site
        d, rem = divmod(f(x)+b(v)-first-i*stride, period)
        if rem == 0 and 0 <= d < 4:
            return x, v, i, d


def rank_checks():
    rng = Random(27017)
    stats = Counter()
    for a, h, n in ((6, 16, 8), (10, 32, 4), (24, 64, 8), (34, 128, 16)):
        step = 2**a
        radius = h//8
        period = step**2
        for trial in range(112):
            v0 = rng.randrange(step)
            odd = 2*rng.randrange(1, step//(4*n))+1
            stride = step*odd*2**(trial % 3)
            x0 = rng.randrange(step)
            x, v = (low+step*rng.randrange(-radius, radius) for low in (x0, v0))
            i, d = rng.randrange(n), rng.randrange(4)
            first = f(x)+b(v)-stride*i-period*d
            data = prepare_word(v0, first, step, h, stride, n)
            assert data[0] == x0
            stats["safe" if data[1] else "fallback"] += 1
            for shift in (0, step*rng.randrange(step), stride*n):
                start = first+shift
                args = data, v0, start, step, h, stride, n
                guess = proposal(*args)
                got = finish(guess, start, stride, period)
                relaxed = []
                for j in range(-radius, radius):
                    y = v0+step*j
                    for rank in range(n):
                        offset = (start+stride*rank-f(x0)-b(y))//step
                        l = offset*pow(4*x0+1, -1, step) % step
                        if l >= step//2:
                            l -= step
                        if -radius <= l < radius:
                            relaxed.append((x0+l*step, y, rank))
                assert all((f(u)+b(w)-start-stride*k) % period == 0
                           for u, w, k in relaxed)
                if data[1]:
                    assert relaxed == ([] if guess is None else [guess])
                if guess is not None:
                    assert guess in relaxed
                if not shift:
                    assert (x, v, i) in relaxed
                    if data[1]:
                        assert got == (x, v, i, d)
                    wrong = finish(proposal(*args, carry=1), start, stride, period)
                    stats["wrong carry"] += wrong != (x, v, i, d)
                    stats["missed plant"] += got != (x, v, i, d)
                stats["cosets"] += 1
                stats["triples"] += len(relaxed)
                stats["multiple"] += len(relaxed) > 1
                stats["rejected"] += guess is not None and got is None
                stats["accepted"] += got is not None
    assert all(stats[k] for k in ("missed plant", "safe", "multiple", "wrong carry", "rejected"))
    print("rank decoder", dict(stats))


def norm_class(step, other=False):
    return ((0 if other else step//2)-2)*pow(9, -1, step) % step


def discriminants():
    stats = Counter()
    for bits in (5, 7, 9):
        step = 2**bits
        for other in (False, True):
            target = norm_class(step, other)
            rows = [(4*(even_root(target-b(v), step)//2)+1, 18*v-2) for v in range(step)]
            assert all((9*l*l+2*d*d-1) % step == 0 for l, d in rows)
            if not other:
                assert all((9*l*l+2*d*d-1-4*step) % (8*step) == 0 for l, d in rows)
            for u, v in product(range(-6, 7), repeat=2):
                if not u and not v:
                    continue
                div = gcd(u, v, step)
                m, x, y = step//div, u//div, v//div
                buckets = Counter()
                strong = defaultdict(set)
                for index, (l, d) in enumerate(rows):
                    z = (x*l+y*d) % m
                    z = z if z <= m//2 else z-m
                    root = (9*y*l-2*x*d) % m
                    value = 2*x*x+9*y*y-18*z*z
                    assert (root*root-value) % m == 0
                    buckets[z, root] += 1
                    if y % 2 == 0:
                        assert z % 4 == x % 4
                        lifted = (9*y*l-2*x*d) % (2*m)
                        assert (lifted*lifted-value) % (4*m) == 0
                        strong[z, lifted].add(index % (m//2))
                        stats["lifted"] += 1
                    stats["relations"] += 1
                    stats["zero"] += value == 0
                    stats["high"] += value != 0 and value % 64 == 0
                assert max(buckets.values()) <= 4*div
                assert all(len(group) == 1 for group in strong.values())
                if y % 2:
                    counts = Counter()
                    for (z, root), count in buckets.items():
                        counts[z] += count
                    assert max(counts.values()) <= 2*div
                else:
                    for z, count in Counter(z for z, root in strong).items():
                        value = abs(2*x*x+9*y*y-18*z*z)
                        if value:
                            order = (value & -value).bit_length()-1
                            assert 2*count <= 4*2**(order//2)
                        else:
                            assert 2*count <= isqrt(4*m)
                for z, count in Counter(z for z, root in buckets).items():
                    value = abs(2*x*x+9*y*y-18*z*z)
                    if value:
                        order = (value & -value).bit_length()-1
                        assert count <= 4*2**(order//2)
                    else:
                        assert count <= isqrt(m)
                    stats["fibres"] += 1
    assert stats["zero"] and stats["high"]
    for q in (2, 4, 8, 16, 32, 64, 128):
        for y in range(2-q, q, 2):
            for z in range(1, max(2, q//4), 2):
                weight = 0
                for x in range(-q+((z+q) % 4), q, 4):
                    value = abs(2*x*x+9*y*y-18*z*z)
                    if value:
                        order = (value & -value).bit_length()-1
                        weight += 2**(order//2)
                assert weight < 5*q
                stats["layers"] += 1
    print("discriminants", dict(stats))



def tent_transform(s, h, target, stats):
    """Direct integer histogram vs all folded spatial Fourier coefficients."""
    radius, modulus = s*h, s*s
    c = s//h
    axis = np.arange(1-radius, radius, dtype=np.int64)
    weights = radius-np.abs(axis)
    offsets = f(axis[:, None])+b(axis)-target
    keep = offsets % s == 0
    histograms = np.zeros((4, s), dtype=np.int64)
    for d, hist in enumerate(histograms):
        indices = (offsets[keep]-d*modulus) % modulus
        np.add.at(hist, indices//s, (weights[:, None]*weights)[keep])
    hist = histograms[0]
    assert int(hist.sum()) == s*radius**2*h**2
    normalized = hist/(radius**2*h**2)
    direct = np.fft.fft(normalized)/s
    spatial = np.zeros(modulus)
    spatial[axis] = weights/radius
    modes = np.fft.fft(spatial).real/radius
    words = np.arange(s)
    folded = modes.reshape(s, s).sum(axis=0)
    expected = abs(np.fft.fft((words < h)/h))**2
    assert np.allclose(folded, expected, atol=1e-12, rtol=0)
    transforms = np.fft.fft(spatial.reshape(s, s), axis=0)/h
    reconstructed = np.zeros(s, complex)
    mass = np.zeros(s)
    vertical = np.zeros(s)
    slopes = Counter()
    multiplicities = Counter()
    full = np.arange(modulus)
    for v0 in range(s):
        x0 = even_root(target-b(v0), s)//2
        l, d = 4*x0+1, 18*v0-2
        slopes[d*pow(l, -1, s) % s] += 1
        carry = (f(x0)+b(v0)-target)//s
        a, bfreq = words*l % s, words*d % s
        spectrum = modes*np.exp(2j*np.pi*(full*x0 % modulus)/modulus)
        assert np.allclose(spectrum.reshape(s, s).sum(axis=0),
                           transforms[:, x0], atol=1e-11, rtol=0)
        reconstructed += (transforms[a, x0]*transforms[bfreq, v0]
                          * np.exp(-2j*np.pi*(words*carry % s)/s)/s)
        mass += folded[a]*folded[bfreq]
        vertical += folded[bfreq]
        assert np.all((9*a*a+2*bfreq*bfreq-(72*target+17)*words**2) % s == 0)
        for omega in range(1, s):
            g = gcd(omega, s)
            if g >= c:
                continue
            u = s//g
            left, right = int(a[omega])//g, int(bfreq[omega])//g
            assert (9*left**2+2*right**2-(72*target+17)*(omega//g)**2) % u == 0
            multiplicities[omega, left, right] += 1
            stats["paired"] += 1
    assert slopes == Counter({j: 2 for j in range(0, s, 2)})
    assert all(count <= 2*gcd(omega, s)
               for (omega, left, right), count in multiplicities.items())
    assert np.allclose(direct, reconstructed, atol=1e-11, rtol=0)
    assert np.all(abs(direct) <= mass/s+1e-11)
    for omega in range(1, s):
        if gcd(omega, s) >= c:
            assert abs(mass[omega]) < 1e-10
        else:
            assert abs(vertical[omega]-c) < 1e-10
    assert sum(mass[1:]) <= c*(c-1)+1e-10
    variance = sum(abs(direct[1:])**2)
    assert abs(variance-float(np.var(normalized))) < 1e-11
    assert variance <= c**3/s**2+1e-11
    together = histograms.mean(axis=0)/(radius**2*h**2)
    assert np.all(histograms == hist) and abs(float(np.var(together))-variance) < 1e-11
    stats["systems"] += 1
    stats["digits"] += s
    stats["nonuniform"] += int(variance > 1e-10)
    stats["norm differs from one"] += (72*target+17) % s != 1
    stats["false independent variance"] += int(abs(float(np.var(together))-variance/4) > 1e-11)


def fourier_checks():
    stats = Counter()
    for s, h in ((8, 2), (16, 2), (16, 4), (32, 4), (64, 4), (128, 4)):
        for target in (norm_class(s), norm_class(s, True), 0, -1, 17):
            tent_transform(s, h, target, stats)
    assert stats["nonuniform"] and stats["norm differs from one"]
    print("tent grouping", dict(stats))


def phase(argument, modulus):
    return np.exp(2j*np.pi*(argument % modulus)/modulus)


def odd_frequencies(s, m, stats):
    """Check completed quadratic sums including every imprimitive frequency."""
    spatial = np.arange(m)
    d = pow(s*s, -1, m)
    for j in range(m):
        factor = gcd(j, m)
        u, q = j//factor, m//factor
        expected = np.zeros((m, m), complex)
        residues = np.arange(q)
        a, bfreq = residues[:, None], residues
        norms = 9*a*a+2*bfreq*bfreq
        scalar = (phase(2*u*residues**2, q).sum()*phase(9*u*residues**2, q).sum()
                  * phase(-17*u*pow(72, -1, q), q)/q**2)
        assert abs(abs(scalar)*q-1) < 1e-11
        linear = -d*a*pow(4, -1, q)+d*bfreq*pow(9, -1, q)
        expected[::factor, ::factor] = scalar*phase(linear-d*d*pow(72*u, -1, q)*norms, q)
        left = phase(j*f(spatial)+d*spatial[:, None]*spatial, m).mean(axis=1)
        right = phase(j*b(spatial)+d*spatial[:, None]*spatial, m).mean(axis=1)
        assert np.allclose(expected, left[:, None]*right, atol=1e-11, rtol=0)
        stats["odd modes"] += m*m
        stats["imprimitive zeros"] += m*m-q*q


def mixed_histogram(s, h, m, target, stats, center=(0, 0)):
    """Group physical spatial frequencies by their two quadratic lengths."""
    radius, modulus = s*h, s*s*m
    axis = np.arange(1-radius, radius, dtype=np.int64)
    weights = radius-np.abs(axis)
    cx, cv = center
    values = f(axis[:, None]+cx)+b(axis+cv)
    mask = (values-target) % s == 0
    c, z = (values[mask]-target)//s % s, values[mask] % m
    hist = np.zeros((s, m), dtype=np.int64)
    np.add.at(hist, (c, z), (weights[:, None]*weights)[mask])
    normalized = hist*m/(radius**2*h**2)
    direct = np.fft.ifft(np.fft.fft(normalized, axis=0)/s, axis=1)
    odd = np.arange(m)
    counts = np.bincount(((f(odd[:, None])+b(odd)) % m).ravel(), minlength=m)
    assert np.all(normalized.mean(axis=0) <= counts/m*(1+m/h)**2+1e-10)
    assert np.all(normalized.mean(axis=0) >= counts/m*max(0, 1-m/h)**2-1e-10)
    expected = np.zeros_like(direct)
    dropped = np.zeros_like(direct)
    spatial = np.zeros(modulus)
    spatial[axis] = weights/radius
    spectrum = np.fft.fft(spatial).real/radius
    folded = spectrum.reshape(s, s*m).sum(axis=0)
    tent = abs(np.fft.fft((np.arange(s*m) < h)/h))**2
    assert np.allclose(folded, tent, rtol=0, atol=1e-11)
    d = pow(s*s, -1, m)
    for q in range(1, m+1):
        if m % q:
            continue
        reduced = np.arange(q)
        for omega in range(s):
            buckets = np.zeros(q, complex)
            g = gcd(omega, s)
            for v0 in range(s):
                x0 = even_root(target-b(v0), s)//2
                carry = (target-f(x0)-b(v0))//s
                left = omega*q*(4*x0+1) % s
                right = omega*q*(18*v0-2) % s
                a = np.arange(left, s*s*q, s)[:, None]
                bfreq = np.arange(right, s*s*q, s)
                norms = 9*a*a+2*bfreq*bfreq
                if omega:
                    norm_class = (72*target+17)*(omega//g*q)**2
                    assert np.all((norms//(g*g)-norm_class) % (s//g) == 0)
                constant = (a*x0+bfreq*v0)*pow(q, -1, s*s)
                linear = -d*a*pow(4, -1, q)+d*bfreq*pow(9, -1, q)
                mass = spectrum[a*(m//q)]*spectrum[bfreq*(m//q)]
                offset = phase(-a*cx-bfreq*cv, s*s*q)
                summands = (mass*phase(constant, s*s)*phase(omega*carry, s)
                            * phase(linear, q)*offset/s)
                np.add.at(buckets, norms % q, summands)
                stats["spatial pairs"] += norms.size
            energy = 0
            for u in range(q):
                if gcd(u, q) != 1:
                    continue
                j = u*(m//q)
                scalar = (phase(2*u*reduced**2, q).sum()*phase(9*u*reduced**2, q).sum()
                          * phase(-17*u*pow(72, -1, q), q)/q**2)
                expected[omega, j] = scalar*(buckets*phase(-d*d*pow(72*u, -1, q)*reduced, q)).sum()
                dropped[omega, j] = scalar*buckets.sum()
                energy += abs(expected[omega, j])**2
            assert energy <= float(sum(abs(buckets)**2))/q+1e-10
            stats["energy bounds"] += 1
    assert np.allclose(expected, direct, atol=1e-10, rtol=0)
    stats["lost phase"] += int(np.count_nonzero(abs(dropped-direct) > 1e-10))
    stats["coefficients"] += s*m
    for i, translate in product(range(3), range(4)):
        level = target+i*s*m+translate*s*s
        select = (values-level) % modulus == 0
        index = (level-target)//s % s, level % m
        assert hist[index] == int((weights[:, None]*weights)[select].sum())
        stats["rank shifts"] += 1
        stats["separated"] += int(hist[index] != hist[index[0], target % m])


def mixed_checks():
    stats = Counter()
    for s, h, m in ((4, 2, 5), (4, 2, 7), (4, 2, 25), (4, 2, 35), (8, 4, 5), (16, 8, 5)):
        odd_frequencies(s, m, stats)
        mixed_histogram(s, h, m, norm_class(s), stats)
    for center in ((-3, 11), (1024, -710), (0, -1)):
        mixed_histogram(8, 4, 5, -1, stats, center)
    assert stats["lost phase"] and stats["separated"]
    print("whole stride", dict(stats))


def prefix_checks():
    stats = Counter()
    for bits, fixed in ((22, 12), (25, 13)):
        scale = 2**bits
        unit = scale**2 >> fixed
        radius = scale >> (fixed+6)
        edge = ((scale**2//72)//unit+2)*unit
        for residual in (-unit//256, 0, unit//2-1, unit//2, 3*unit//4):
            base = edge+residual
            for sign in (-1, 1):
                level = base+sign*3*unit//16
                for j in range(2**(fixed-2)):
                    v = scale//128+(2*j+1)*radius
                    x = (isqrt(1+8*(level-b(v)))-1)//4
                    bottom = f(x-radius)+b(v-radius)
                    top = f(x+radius-1)+b(v+radius-1)
                    assert x > radius and v > radius
                    stats["boxes"] += 1
                    for shift in (0, unit//256, unit//128-1):
                        actual = base+shift
                        distances = (sign*(bottom-actual), sign*(top-actual))
                        assert unit//8 <= min(distances) <= max(distances) <= unit//4
                        correct = bottom//unit == actual//unit == top//unit
                        direction = 1 if actual % unit < unit//2 else -1
                        if sign == direction:
                            assert correct
                            stats["selected"] += 1
                            stats["boundary"] += actual % unit == 0
                        else:
                            stats["wrong direction"] += not correct
                        stats["overflows"] += actual//unit != base//unit
    assert stats["wrong direction"] and stats["overflows"] and stats["boundary"]
    print("leading word", dict(stats))


def prices():
    n, groups, first = 2**15, 56, 24
    slots = 4*n*groups
    net, _ = selection(4*n*RATE, PAIR, groups, 6, FALSE)
    remaining = (D("365.25")*86400-75*86400-4700*4*groups-D(".0010003")*slots-1
                 -D("2444125.938668")-D("2555016.357668"))
    assert (K_BITS, R) == (110730963, 166096404)
    assert 2*R-18 >= 2*K_BITS
    assert 49116055+17 < R-K_BITS-6000000
    print("nominal", net, "seconds", remaining)
    for e in range(10):
        step_bits, height_bits = K_BITS-e, R-K_BITS+e
        assert 2*height_bits-step_bits == -81+3*e
        assert step_bits//2-height_bits <= 41
        assert 2*(height_bits-2) < step_bits
        bad = (D(4)+D(21)/2**e)*D(2)**(2*height_bits-step_bits+17)
        loss = slots*bad
        assert (net-loss > D(".5")) == (e <= 8)
        if e == 8:
            assert loss == D(7315)/2**28
        if e in (0, 4, 7, 8, 9):
            print("omit", e, bad, loss, net-loss)
    for extra in (0, 22000000, 22146000):
        s = K_BITS+extra
        h = R-3-s
        c = s-h
        assert 2*s <= 2*R-18
        assert 2*s-K_BITS <= 221229713-49116055
        assert 2*c-s >= 87
        assert 1+2*s+4 < 2**29 and h+1 < 2**26
        assert D(1)+(2*s+4)*D(".694") < 2**28
        exponent = 153+s-4*h
        assert exponent == -110730636+5*extra
        assert exponent+2+(first*n).bit_length() < -500
        lower = (first*n//4).bit_length()-1+2*h
        assert lower == 110730893-2*extra
        short = 32*D(25)*D(2)**-64
        collision_scale = 8*(first-1)*16*n*D(2)**-87
        assert 2*h-K_BITS == -87-2*extra
        assert short+collision_scale+D(2)**-500 < D(2)**-54
        print("extra, variance bits, distinct bits, short, duplicates",
              extra, exponent, lower, short, collision_scale, "times 2^", -2*extra)
    odd_bits = 49116055
    density_bits = 2*116055+28
    for extra in (0, 2400000, 2453000):
        s = K_BITS+extra
        h = R-3-s
        assert h-odd_bits > 3000000
        assert 2*s-K_BITS <= 221229713-odd_bits and 2*s <= 2*R-18
        assert D(1)+(2*(s+odd_bits)+4)*D(".694") < 2**28 and h+1 < 2**26
        exponent = 154+s+2*odd_bits-4*h+density_bits
        assert exponent+4+(4*first*n).bit_length() < -500
        short = 8*D("4.01")*25*D(2)**-64
        # Bound ordered duplicates with Gamma<2 and m>2^48116051.
        cross_bits = (8*(first-1)*4*n*5**2*2).bit_length()+2*h-K_BITS-48116051
        assert cross_bits < -500 and short+2*D(2)**-500 < D(2)**-54
        lower = (first*n).bit_length()-1+2*h-odd_bits
        print("whole wheel, extra, variance bits, distinct bits, duplicates bits",
              extra, exponent, lower, cross_bits)
    for fixed, extra in ((3000000, 0), (1500000, 1200000)):
        s = K_BITS+extra
        h = R-s-fixed-6
        boxes = fixed-2
        assert 2*s+odd_bits < 2*R-fixed-7 and h-odd_bits > 3000000
        assert h+1 < 2**26 and D(1)+(2*(s+odd_bits)+4)*D(".694") < 2**28
        exponent = 154+s+2*odd_bits-4*h+density_bits
        assert exponent+4+3+1+(4*first*n).bit_length() < -500
        short = 16*2*D("4.01")*25*D(2)**-64
        cross_bits = (8*(first-1)*4*n*10**2*2).bit_length()+boxes+2*h-K_BITS-48116051
        assert cross_bits < -500 and short+2*D(2)**-500 < D(2)**-52
        lower = (first*n).bit_length()-1+boxes+2*h-odd_bits
        print("high, extra, variance bits, distinct bits, duplicates bits",
              fixed, extra, exponent, lower, cross_bits)


if __name__ == "__main__":
    binomial_grid()
    exact_arc()
    box_checks()
    rank_checks()
    discriminants()
    fourier_checks()
    mixed_checks()
    prefix_checks()
    prices()
