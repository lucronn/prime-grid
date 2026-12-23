"""Shared local conic lattices and parity-preserving signed chart folding."""

from collections import Counter
from itertools import combinations, product
from math import comb, lcm, prod
from random import Random

from flint import arb, ctx, fmpq, fmpq_mat, fmpz_mat, nmod_mat

from prime_norm_half_lottery_grades import (
    H, X, Y, direct, empty_chart, endpoint_checks, first, invert, legendre, mul,
    power, second, simple_chart, superfactorial_bounds, top, univariate, valuation,
)
from structure import primes_through


def balanced(m, buckets):
    q, rem = divmod(m, buckets)
    return buckets*q*(q-1)//2+q*rem


def cost(m, p, buckets):
    total = 0
    while buckets < m:
        total += balanced(m, buckets)
        buckets *= p
    return total


def classes(p):
    return p-1 if p % 3 == 1 else p+1


def index_power(p, n, bits, group):
    m = 2*n+1
    if p == 2:
        return (bits+3)*comb(m, 2)+cost(m, 2, 2)-n
    if p == 3:
        if group == 1:
            return n*n+cost(m, 3, 3)
        return n*(n-1)//2+cost(n, 3, 3)+cost(n+1, 3, 3)
    if p == 7 and group == 4:
        # Both coordinates are multiplied by seven in this basis.
        return n*(n+1)//2+cost(n, p, 6)+cost(n+1, p, 6)
    return cost(m, p, classes(p))


def sqrt_lift(square, root, p, modulus):
    assert (root**2-square) % p == 0 and root % p
    precision = p
    while precision < modulus:
        precision = min(modulus, precision**2)
        root = (root-(root**2-square)*pow(2*root, -1, precision)) % precision
    return root


def unit_points(label, p, modulus, count):
    cells = [(x, y) for x, y in product(range(p), repeat=2)
             if (x*x+3*y*y-label) % p == 0]
    assert len(cells) == classes(p)
    for j in range(count):
        digit, cell = divmod(j, len(cells))
        x, y = cells[cell]
        if x:
            y += p*digit
            x = sqrt_lift(label-3*y*y, x, p, modulus)
        else:
            x += p*digit
            y = sqrt_lift((label-x*x)*pow(3, -1, modulus), y, p, modulus)
        yield x, y


def samples(base, v0, e, target, group, n, p, modulus):
    """A minimizing local evaluation set, returned in physical basis coordinates."""
    m, label = 2*n+1, 96*target+31
    scale = 7 if group == 4 else 1
    if p == 2:
        points = []
        for j in range(m):
            v = v0+base*j
            t = invert(target-first(v, e), modulus)
            points.append((24*v+12*e-2, 16*t+3))
    elif p == 3:
        points = []
        for j in range(m):
            y = j if group == 1 else j//2
            sign = 1 if group == 1 or not j % 2 else -1
            points.append((sqrt_lift(label-3*y*y, sign, 3, modulus), y))
    elif p == 7 and group == 4:
        points = list(unit_points(label, p, modulus, n+1))
        return [(7*x, 7*y) for x, y in points]+[(x-12*y, -4*x-y) for x, y in points[:n]]
    else:
        points = list(unit_points(label, p, modulus, m))
    return [(scale*x, scale*y) for x, y in points]


def evaluation(x, y, n, modulus):
    row = [1]
    a, b = 1, 0
    for _ in range(n):
        a, b = (x*a-3*y*b) % modulus, (x*b+y*a) % modulus
        row.extend((a, b))
    return row


def constraints(base, v0, e, target, group, n):
    m = 2*n+1
    label = 96*target+31
    scale = 7 if group == 4 else 1
    coords, step, expected = [(0, 0)]*m, 1, 1
    for p in primes_through(max(m, 7)):
        if label % p == 0:
            continue
        exponent = index_power(p, n, base.bit_length()-1, group)
        if not exponent:
            continue
        precision = exponent+1
        if p == 2:
            precision = (m-1)*(base.bit_length()+2)+legendre(m-1, 2)+2
        modulus = p**precision
        local = samples(base, v0, e, target, group, n, p, modulus)
        assert all((x*x+3*y*y-scale**2*label) % modulus == 0 for x, y in local)
        inv = pow(step, -1, modulus)
        coords = [(x+step*((u-x)*inv % modulus), y+step*((v-y)*inv % modulus))
                  for (x, y), (u, v) in zip(coords, local)]
        step *= modulus
        expected *= p**exponent
    rows = [evaluation(x, y, n, step) for x, y in coords]
    if group == 4 and label % 7 == 0:
        # The scaled V=X−ωY is divisible by seven on both images for ω=5 mod 7.
        # The dual rows impose integrality on 1, U^j, V^j/7^j at this prime.
        modulus = 7**n
        omega = sqrt_lift(-3, 5, 7, modulus)
        local = [[int(i == j == 0) for j in range(m)] for i in range(m)]
        for j in range(1, n+1):
            local[2*j-1][2*j-1:2*j+1] = [omega, 1]
            local[2*j][2*j-1:2*j+1] = [7**j*omega, -7**j]
        inv = pow(step, -1, modulus)
        rows = [[x+step*((y-x)*inv % modulus) for x, y in zip(row, condition)]
                for row, condition in zip(rows, local)]
        step *= modulus
        expected *= 7**(n*(n+1)//2)
    rows.extend([[step*int(i == j) for j in range(m)] for i in range(m)])
    matrix = fmpz_mat(fmpz_mat(rows).hnf().tolist()[:m])
    assert matrix.det() == expected
    return matrix.inv().transpose(), scale


def short_polynomial(basis, label, n, stats):
    m = 2*n+1
    gram = fmpq_mat(m, m)
    gram[0, 0] = 1
    for j in range(1, n+1):
        gram[2*j-1, 2*j-1] = fmpq(label**j, 2)
        gram[2*j, 2*j] = fmpq(label**j, 6)
    gram = basis*gram*basis.transpose()
    denominator = lcm(*(int(x.denominator) for x in gram.entries()))
    integer = fmpz_mat([[int(x*denominator) for x in row] for row in gram.tolist()])
    after, transform = integer.lll(transform=True, rep="gram", gram="exact")
    assert transform*integer*transform.transpose() == after
    stats["reductions"] += 1
    if (m*2**n)**m*gram.det() >= 1:
        stats["volume misses"] += 1
    if m*after[0, 0] >= denominator:
        stats["norm misses"] += 1
        return None
    coeff = (fmpq_mat([transform.tolist()[0]])*basis).entries()
    clear = lcm(*(int(x.denominator) for x in coeff))
    coeff = [int(x*clear) for x in coeff]
    real, imag = X*0+1, Y*0
    result = real*coeff[0]
    for j in range(1, n+1):
        real, imag = real*X-3*imag*Y, real*Y+imag*X
        result += coeff[2*j-1]*real+coeff[2*j]*imag
    return result


def unfold(x, y, group, base, v0, e, target):
    if group > 1:
        if x % 3 == 2:
            x = -x
            e = 1
        else:
            e = 0
    v, vr = divmod(x-12*e+2, 24)
    t, tr = divmod(y-3, 16)
    if vr or tr or first(v, e)+second(t) != target:
        return None
    # Recheck the assigned class after undoing the orientation.
    low = v if group == 1 or e == 0 else -v-pow(3, -1, base)
    if group == 4 and low % 2:
        low = (low-8*t-1)*pow(7, -1, base)
    if (low-v0) % base:
        return None
    return e, v, t


def recover(base, v0, e, target, group, n, stats):
    basis, scale = constraints(base, v0, e, target, group, n)
    label = scale**2*(96*target+31)
    poly = short_polynomial(basis, label, n, stats)
    if poly is None:
        return None
    conic = X**2+3*Y**2-label
    eliminate = poly.resultant(conic, "y")
    assert eliminate and eliminate.degrees()[0] <= 2*n
    hits = set()
    for x, _ in univariate(eliminate, 0).roots():
        for y, _ in univariate(conic.subs({"x": int(x)}), 1).roots():
            x, y = int(x), int(y)
            if poly(x, y, 0):
                continue
            stats["circle roots"] += 1
            choices = [(x, y, scale)]
            if group == 4:
                choices.append((x-12*y, -4*x-y, 49))
            for a, b, div in choices:
                if a % div or b % div:
                    continue
                hit = unfold(a//div, b//div, group, base, v0, e, target)
                if hit is not None:
                    assert hit not in hits
                    hits.add(hit)
    stats["hits"] += len(hits)
    stats["multiple"] += len(hits) > 1
    return hits


def small():
    stats = {g: Counter() for g in (1, 2, 4)}
    counts = Counter()
    for base, origins in ((2, (4, 3)), (4, (0, 8)), (8, (20, 6))):
        size = 32*base**2
        for origin in origins:
            true = {(e, v, t, i) for e in (0, 1)
                    for v, t, i in direct(e, origin, size, 6)}
            counts["reference"] += len(true)
            counts["odd slots"] += sum(n % 2 for n in Counter(i for _, _, _, i in true).values())
            for group in stats:
                found = set()
                branches = (0, 1) if group == 1 else (0,)
                for e, v0, i in product(branches, range(0, base, 2 if group == 4 else 1), range(6)):
                    target = origin+i*size
                    hits = recover(base, v0, e, target, group, 5, stats[group])
                    if hits is None:
                        hits = recover(base, v0, e, target, group, 7, stats[group])
                    assert hits is not None, (base, v0, e, target, group)
                    found.update((*hit, i) for hit in hits)
                assert found == true
    print("panels", dict(counts), {k: dict(v) for k, v in stats.items()})


def scaled():
    stats = Counter()
    for e, turn, origin, v, t in endpoint_checks():
        base = 2**109
        folded = v if not e else -v-pow(3, -1, base)
        if folded % 2:
            folded = (folded-8*t-1)*pow(7, -1, base)
        target = origin+turn*2**363
        hits = recover(base, folded % base, 0, target, 4, 5, stats)
        assert hits is not None and (e, v, t) in hits
    for e in (0, 1):
        base, _, _, _, label = empty_chart(e, 207)
        for offset in range(-2, 3):
            target = (label-31)//96+offset*2**723
            assert recover(base, 0, 0, target, 4, 5, stats) == set()
    print("scaled", dict(stats))


def flags():
    stats = Counter()
    for bits in range(1, 7):
        base = 2**bits
        target = 401408*2**22+170
        charts = {}
        for e, v in product((0, 1), range(base)):
            t, slope, _ = simple_chart(v, e, base, target)
            charts[e, v] = (t, slope)
        assert len(set(slope for _, slope in charts.values())) == 2*base
        for (e, v), (t, slope) in charts.items():
            w = (-v-pow(3, -1, base)) % base
            other, opposite = charts[1-e, w]
            assert (t-other) % base == 0 and (slope+opposite) % (4*base) == 0
            # Test all independent signs on the actual affine coset.
            for sx, sy in product((-1, 1), repeat=2):
                px, py = sx*(24*v+12*e-2), sy*(16*t+3)
                matches = [(f, a) for (f, a), (b, _) in charts.items()
                           if (px-24*a-12*f+2) % (24*base) == 0
                           and (py-16*b-3) % (64*base**2) == 0]
                assert matches == ([(e, v)] if (sx, sy) == (1, 1) else [])
                stats["signs"] += 1
        for j in range(1, 13):
            seen = set()
            for _, slope in charts.values():
                rows = top(base, slope, j, True)
                h = rows.hnf().tolist()[:2]
                reflected = fmpz_mat([[a, -b] for a, b in h]).hnf().tolist()
                forms = [tuple(map(tuple, x)) for x in (h, reflected)]
                seen.add(min(forms))
                stats["top"] += 1
            assert len(seen) == base
            stats["reflected classes"] += len(seen)
    print("flags", dict(stats))


def minimum(addresses, depth, count):
    """Minimum pair valuation over distinct integer lifts of any low-address set."""
    if not addresses:
        return [0]+[10**9]*count
    if depth == 0:
        return [cost(m, 2, 2) for m in range(count+1)]
    left, right = [minimum([x//2 for x in addresses if x % 2 == side], depth-1, count)
                   for side in (0, 1)]
    return [min(left[i]+right[m-i]+comb(i, 2)+comb(m-i, 2) for i in range(m+1))
            for m in range(count+1)]


def prefix_checks():
    stats = Counter()
    for depth in (1, 2, 3):
        base = 2**depth
        for length in range(1, base+1):
            best = [0]*10
            for subset in combinations(range(base), length):
                optimum = minimum(subset, depth, 9)
                for m in (3, 5, 7, 9):
                    best[m] = max(best[m], optimum[m])
                    stats["minimum"] += 1
                    if length <= 3 and m <= 5:
                        # Exhaust population counts in each class. Consecutive
                        # lifts within one class minimize the remaining valuations.
                        brute = []
                        for counts in product(range(m+1), repeat=length):
                            if sum(counts) == m:
                                nodes = [a+base*i for a, c in zip(subset, counts)
                                         for i in range(c)]
                                brute.append(sum(valuation(u-v, 2) for u, v in combinations(nodes, 2)))
                        assert min(brute) == optimum[m]
                        stats["direct"] += 1
            for m in (3, 5, 7, 9):
                a = (length-1).bit_length()
                assert best[m]*length <= comb(m, 2)*((depth-a)*length+2**a)
                if length == 2**a:
                    assert best[m] == (depth-a)*comb(m, 2)+cost(m, 2, 2)
                    stats["sharp"] += 1
    print("prefixes", dict(stats))


def local_checks():
    stats = Counter()
    for p, n in product((2, 3, 5, 7, 11, 13), (1, 2, 3, 5, 7, 9)):
        base, target = 8, 1
        label = 96*target+31
        for group in (1, 2, 4):
            exponent = index_power(p, n, 3, group)
            modulus = p**(exponent+2)
            points = samples(base, 3, 0, target, group, n, p, modulus)
            rows = [evaluation(x, y, n, modulus) for x, y in points]
            assert valuation(int(fmpz_mat(rows).det()), p) == exponent
            # Additional local points must be in the integral evaluation span.
            more = samples(base, 3, 0, target, group, n+2, p, modulus)
            for x, y in more:
                assert (x*x+3*y*y-label*(49 if group == 4 else 1)) % modulus == 0
                rows.append(evaluation(x, y, n, modulus))
            h = fmpz_mat(rows).hnf()
            assert sum(valuation(int(h[i, i]), p) for i in range(2*n+1)) == exponent
            stats["indices"] += 1
            stats["extra points"] += len(more)
    print("local matrices", dict(stats))


def excess(n, cutoff):
    """Logarithmic correction to ordinary factorials from primes above three."""
    m = 2*n+1
    pairs = comb(m, 2)
    correction = arb(0)
    for p in primes_through(min(m, cutoff)):
        if p >= 5:
            delta = cost(m, p, classes(p))-cost(m, p, p)
            correction += delta*arb(p).log_base(2)
    if m <= cutoff:
        return correction/pairs, arb(0)
    tail = 2*(arb(cutoff)/(cutoff-1))**3*(arb(cutoff).log()+1)/(cutoff*arb(2).log())
    return correction/pairs, tail


def fold_price(n, p):
    m = 2*n+1
    buckets = p if p == 3 else p-1
    change = n*(n+1)//2+cost(m, p, buckets)-cost(n, p, buckets)-cost(n+1, p, buckets)
    return change*arb(p).log_base(2)/comb(m, 2)


def cutoffs(n, cutoff):
    m = 2*n+1
    pairs = comb(m, 2)
    radius = H//2-30+arb(192*434175).log_base(2)/2
    height = radius*(n+1)/m-(8*arb(3).sqrt()).log_base(2)
    height += arb(1)/2+arb(m).log_base(2)/(2*n)
    correction, tail = excess(n, cutoff)
    lo, hi = superfactorial_bounds(m-1)
    lower = height-hi/pairs-correction-tail
    upper = height-lo/pairs-correction+tail
    answer = []
    for group in (1, 2, 4):
        if group > 1:
            extra = fold_price(n, 3 if group == 2 else 7)
            lower += extra
            upper += extra
        if n <= 32:
            # Assemble the same determinant directly in the scaled physical basis.
            label = 192*434175*(49 if group == 4 else 1)
            check = arb(n+1)*((H//2-30)+arb(label).log_base(2)/2)/m
            check += (arb(m).log_base(2)+n)/(2*n)-(2*arb(3).sqrt()).log_base(2)/m
            for p in primes_through(max(m, 7)):
                check -= index_power(p, n, 0, group)*arb(p).log_base(2)/pairs
            assert check.overlaps(upper)
        first = int(lower.floor().unique_fmpz())+1
        last = int(upper.floor().unique_fmpz())+1
        assert first-1 <= lower and upper < last
        answer.append((first, last, float((lower+upper)/2)))
    return answer, float(tail)


def physical():
    for n in (2, 4, 8, 32, 17934, *[2**b for b in range(19, 28)]):
        answer, error = cutoffs(n, 4096)
        if any(first != last for first, last, _ in answer):
            answer, error = cutoffs(n, 65536)
        effective = min(last-i for i, (_, last, _) in enumerate(answer))
        dense = effective+12+arb(32767).log_base(2)+2*arb(2*n+1).log_base(2)
        print("threshold", n, answer, "tail", error, "effective", effective, "dense", float(dense))
    # Absolute continuous limits on per-level savings at n >= 256.
    p3 = arb(3).log_base(2)*(arb(1)/4+arb(256*4-18)/(9*513))
    p7 = arb(7).log_base(2)*(arb(1)/4+arb(257-6)/(6*513))
    p13 = arb(13).log_base(2)*(arb(1)/4+arb(257-12)/(12*513))
    assert p3 > arb(".74") and p7 > arb(".92") and p13 > 1
    print("fold penalty lower 3, 7, 13", p3, p7, p13)
    kappa = sum(2*p*arb(p).log_base(2)/(p-1)**3
                for p in primes_through(4096) if p % 3 == 1)
    kappa += 2*(arb(4096)/4095)**3*(12+1/arb(2).log())/4096
    assert kappa < arb(".323430")
    print("all-order positive prime correction upper", kappa)


def edge_checks():
    rng, stats = Random(170), Counter()
    for bits, degree in product(range(1, 8), range(4, 21)):
        base, c = 2**bits, 2**(bits+3)
        slope = 2*rng.randrange(2*base)+1
        z = (2*slope, 1)
        zbar = (2*slope, -1)
        norm = mul(z, zbar)[0]
        modulus = c**3
        inv = pow(norm, -1, modulus)
        eta = tuple(a*inv % modulus for a in power(zbar, 2))
        eta_inv = tuple(a*inv % modulus for a in power(z, 2))
        # Exact coefficients of R_d(C(1+w), -z-conj(z)w).
        B = 2**21*comb(degree, 1)*comb(degree, 2)
        for pure in (False, True):
            coeff = [rng.randrange(-7, 8) for _ in range(degree+1)]
            if pure:
                # Multiply a lower random form by the primitive conic top.
                quad = [64*base**2, 32*base*slope, 3+4*slope*slope]
                coeff = [sum(quad[a]*coeff[h-a] for a in range(3) if 0 <= h-a <= degree-2)
                         for h in range(degree+1)]
            seq = []
            for j in range(degree+1):
                value = [0, 0]
                for h, mult in enumerate(coeff):
                    for l in range(max(0, j+h-degree), min(h, j)+1):
                        scalar = mult*c**h*(-1)**(degree-h)*comb(h, l)*comb(degree-h, j-l)
                        term = mul(power(z, degree-h-j+l), power(zbar, j-l))
                        for axis in (0, 1):
                            value[axis] += scalar*term[axis]
                if pure and j == 0:
                    assert value == [0, 0]
                if pure and j == 1:
                    assert all(x % (12*c*c) == 0 for x in value)
                choose = comb(degree, j)
                even = choose & -choose
                assert B % even == 0
                factor = B//even*pow(choose//even, -1, modulus)
                seq.append(tuple(x*factor % modulus for x in value))
            assert all(seq[-j-1] == (x, -y % modulus) for j, (x, y) in enumerate(seq))
            row = [mul(b, power(eta_inv, i)) for i, b in enumerate(seq)]
            for h in (1, 2, 3):
                row = [(v[0]-u[0], v[1]-u[1]) for u, v in zip(row, row[1:])]
                assert all(a % c**h == b % c**h == 0 for a, b in row)
                stats["differences"] += len(row)
            def minor(i):
                x = mul(seq[0], seq[degree-2+i])
                y = mul(seq[i], seq[degree-2])
                return x[0]-y[0], x[1]-y[1]

            delta, trace = minor(1), minor(2)
            assert all(a % c**2 == 0 for a in delta)
            assert all((t-2*a) % modulus == 0 for t, a in zip(trace, mul(eta, delta)))
            stats["minors"] += 1
    print("common edges", dict(stats))


def radius_checks():
    """Transport three norm fibers to one anchor in the split local coordinates."""
    norms = {31: -2, 127: 10, 223: -14}
    stats = Counter()
    for p, n in product(norms, (1, 2, 3, 5, 7, 9, 12)):
        m = 2*n+1
        price = n*(n+1)//2
        modulus = p**(price+1)
        root = -norms[p]*pow(3, -1, p) % p
        omega = sqrt_lift(-3, root, p, modulus)
        for anchor, x in norms.items():
            if anchor == p:
                continue
            rows = {}
            for label, source_x in norms.items():
                assert label == source_x**2+27
                # In this splitting only the p-norm representative has
                # nonunit first component. Clear its one power of p.
                if label == p:
                    scale_u = (x+3*omega)*(source_x-3*omega) % modulus
                else:
                    scale_u = p*(x+3*omega)*pow(source_x+3*omega, -1, modulus) % modulus
                scale_v = (x-3*omega)*pow(source_x-3*omega, -1, modulus) % modulus
                points = [(u, label*pow(u, -1, modulus) % modulus)
                          for u in range(1, (n+1 if label == p else m)+1)]
                if label == p:
                    points.extend((p*pow(v, -1, modulus) % modulus, v) for v in range(1, n+1))
                native, transported = [], []
                for u, v in points:
                    assert (u*v-label) % modulus == 0
                    a, b = scale_u*u % modulus, scale_v*v % modulus
                    assert (a*b-p*anchor) % modulus == 0
                    native.append([1]+[pow(t, j, modulus) for j in range(1, n+1) for t in (u, v)])
                    transported.append([1]+[pow(t, j, modulus) for j in range(1, n+1) for t in (a, b)])
                assert int(fmpz_mat(native).det()) % p
                expected = 0 if label == p else price
                assert valuation(int(fmpz_mat(transported).det()), p) == expected
                rows[label] = transported
                stats["native and transported"] += 1
            joint = rows[anchor]+rows[p]
            third = next(t for t in norms if t != p and t != anchor)
            for union in (joint, joint+rows[third]):
                assert nmod_mat(union, p).rank() == m
                stats["joint"] += 1
    print("radius changes", dict(stats))


def largest_denominator(points, p):
    """Twice the interpolation valuation, measured through the quadratic norm."""
    totals = [0]*len(points)
    for i, j in combinations(range(len(points)), 2):
        x, y = points[i]
        u, v = points[j]
        distance = valuation((x-u)**2+3*(y-v)**2, p)
        totals[i] += distance
        totals[j] += distance
    return max(totals)


def odd_denominator(n, p):
    if p == 3:
        return n+legendre(2*n, 3)
    count, buckets = 0, classes(p)
    while buckets <= 2*n:
        count += 2*n//buckets
        buckets *= p
    return count


def coefficient_checks():
    stats = Counter()
    for bits, branch, t in product((1, 2, 3), (0, 1), (1, 2, 6)):
        base = 2**bits
        precision = bits+3+valuation(t, 2)
        # Four additional binary digits separate all quantiles in this check.
        points = []
        for v in range(16*base):
            y = invert(1-first(v, branch), 2**24)
            points.append(power((24*v+12*branch-2, 16*y+3), t))
        ordered = [int(f"{j:0{bits}b}"[::-1], 2) for j in range(base)]
        fine = [int(f"{j:04b}"[::-1], 2) for j in range(16)]
        for h in range(1, base+1):
            for subset in combinations(ordered, h):
                for d in (1, 2, 3, 5):
                    count = 2*d+1
                    nodes = []
                    for i in range(count):
                        cell, tail = divmod(i*h*16//count, 16)
                        nodes.append(points[subset[cell]+base*fine[tail]])
                    measured = largest_denominator(nodes, 2)
                    # Use integer arithmetic at the logarithmic crossing.
                    budget = 4*d*precision+4*count-measured
                    assert budget >= 0 and h**(4*d) <= 2**budget
                    stats["dyadic maxima"] += 1
    for n, p in product(range(1, 13), (3, 5, 7, 11, 13)):
        points = samples(8, 3, 0, 1, 1, n, p, p**16)
        assert largest_denominator(points, p) == 2*odd_denominator(n, p)
        stats["odd maxima"] += 1
    for n in range(1, 257):
        m = 2*n+1
        denominator = 1
        for p in primes_through(m):
            if p == 2:
                continue
            price = odd_denominator(n, p)
            if p >= 5:
                assert (price-legendre(2*n, p)-1)*(p-1)**2 <= 4*n
            denominator *= p**price
        assert denominator < (256*m)**(2*n)
        stats["odd products"] += 1
    print("leading interpolation", dict(stats))


if __name__ == "__main__":
    with ctx.workprec(128):
        flags()
        prefix_checks()
        local_checks()
        small()
        scaled()
        edge_checks()
        radius_checks()
        coefficient_checks()
        physical()
