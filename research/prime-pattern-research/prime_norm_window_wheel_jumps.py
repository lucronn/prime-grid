"""Exact bulk rank elimination for the single-interval widened wheel."""

from collections import Counter
from math import gcd, isqrt
from time import process_time_ns

from flint import fmpz_mat, fmpz_poly

from prime_norm_window_liftfamilies import Family, recover, triangular_rows, value


def shape(degree):
    size = (degree+1)**2
    gain = degree*(degree+1)*(2*degree+1)//6
    mixed = degree*(degree+1)//2
    return size, gain, mixed


def cutoff(r, degree, bits, divide=True):
    size, gain, mixed = shape(degree)
    cost = (r-3)*(gain+mixed)+bits*gain
    if not divide:
        cost += 4*mixed
    cost = 4*cost + size*(size-1+2*(size-1).bit_length())
    return cost//(4*(2*gain+mixed))+1


def physical():
    for degree in range(1, 33):
        layers = range(degree+1)
        size, gain, mixed = shape(degree)
        assert sum(2*k+1 for k in layers) == size
        assert sum(k*k for k in layers) == gain
        assert sum(k for k in layers) == mixed
        assert sum((2*k+1)*(degree-k) for k in layers) == gain
    r = 166096404
    best = min((cutoff(r, d, 18), d) for d in range(2, 65537))
    for d in (2, 3, 4, 8, 16, 128, best[1]):
        bits = cutoff(r, d, 18)
        assert bits <= 110730963
        print("degree, size, cutoff, intact cutoff", d, shape(d)[0], bits,
              cutoff(r, d, 18, False))


def relations(case, degree, divide):
    """Keep integer coefficients on u^(k-e) V^e i^j, with V=9v."""
    size, gain, mixed = shape(degree)
    s, h, n = case.step, case.half, case.ranks
    scale = 9*s**(2*degree)
    keys = [(j, 0, k, e) for j in range(degree+1)
            for k in range(degree-j+1) for e in range(min(k, 1)+1)]
    keys.sort(key=lambda key: key[2] == 0)
    weights = [n**j*h**k*9**e for j, _, k, e in keys]
    basis = {(k, e): [p.to_dict() for p in pair]
             for k, e, pair in triangular_rows(case, degree)}
    rows = []
    for j, _, k, e in keys:
        row = Counter()
        factor = 1 if divide and e else 9
        for flag, poly in enumerate(basis[k, e]):
            for (u, i, d), coefficient in poly.items():
                assert not d
                row[j+i, 0, u+flag, flag] += factor*int(coefficient)
        assert set(row).issubset(keys)
        rows.append([row[key]*w for key, w in zip(keys, weights)])
    matrix = fmpz_mat(rows)
    expected = scale**size*h**(gain+mixed)*n**gain//s**gain
    if not divide:
        expected *= 9**mixed
    assert abs(matrix.det()) == expected
    reduced, transform = matrix.lll(transform=True)
    assert abs(transform.det()) == 1 and transform*matrix == reduced
    small = []
    for row in reduced.tolist():
        if sum(abs(c) for c in row) < scale:
            assert all(c % w == 0 for c, w in zip(row, weights))
            small.append([int(c)//w for c, w in zip(row, weights)])
    if expected**4*size**(2*size)*2**(size*(size-1)) < scale**(4*size):
        assert small
    return keys, small


def pure_polynomial(rows, degree):
    """Mixed columns come first, then 1,i,...,i^degree."""
    result = fmpz_poly([])
    for row in rows:
        if not any(row[:-degree-1]):
            result = result.gcd(fmpz_poly(row[-degree-1:]))
    return result


def possible(poly, n):
    if not poly:
        return set(range(n))
    return {int(a) for a, _ in poly.roots() if 0 <= a < n}


def closure(case, degree, keys, small, stats):
    """Adjoin all normal products through degree two, clearing S V^2."""
    level = degree+2
    expanded = [(i, 0, k, flag) for i in range(level+1) for k in range(level-i+1)
                for flag in range(min(k, 1)+1)]
    expanded.sort(key=lambda key: key[2] == 0)
    multipliers = [key for key in expanded if key[0]+key[2] <= 2]
    rows = []
    s = case.step
    linear, slope = case.linear
    for relation in small:
        terms = [(key, c) for key, c in zip(keys, relation) if c]
        for j, _, h, f in multipliers:
            row = Counter()
            for (i, _, k, e), c in terms:
                power = i+j
                space = k+h
                if e+f < 2:
                    row[power, 0, space, e+f] += s*c
                    continue
                row[power, 0, space, 0] -= 18*s*c
                row[power, 0, space-1, 0] -= 9*linear*c
                row[power, 0, space-1, 1] -= slope*c
                row[power, 0, space-2, 0] += 9*case.carry*c
                row[power+1, 0, space-2, 0] += 9*(case.jump//s)*c
            assert set(row).issubset(expanded)
            rows.append([row[key] for key in expanded])
    stats["matrices"] += 1
    stats["max rows"] = max(stats["max rows"], len(rows))
    stats["max cols"] = max(stats["max cols"], len(expanded))
    reduced, _, _ = fmpz_mat(rows).rref()
    return pure_polynomial(reduced.tolist(), level)


def recover_all(case, poly, candidates):
    stats = Counter()
    got = set()
    for i in candidates:
        got.update(recover(case, poly, i, 0, stats))
    return got


def brute_class(case):
    bounds = range(-case.half, case.half)
    result = set()
    for u in bounds:
        x = case.x0+case.step*u
        for j in bounds:
            v = case.v0+case.step*j
            rank, rem = divmod(value(x, v)-case.target, case.jump)
            if not rem and 0 <= rank < case.ranks:
                result.add((rank, 0, x, v))
    return result


def solve(case, degree, divide, expected, stats):
    start = process_time_ns()
    keys, small = relations(case, degree, divide)
    stats["common ns"] += process_time_ns()-start
    stats["blocks"] += 1
    stats["short"] += len(small)
    stats["sites"] += len(expected)
    stats["empty"] += not expected
    for i, _, x, v in expected:
        u, j = (x-case.x0)//case.step, (v-case.v0)//case.step
        stats["unsafe division"] += j % 2
        row = [i**a*u**(k-e)*(9*j)**e for a, _, k, e in keys]
        assert all(sum(c*w for c, w in zip(rel, row)) == 0 for rel in small)
    if not small:
        stats["fallback"] += 1
        stats["fallback pairs"] += (2*case.half)**2
        assert case.half <= 3
        start = process_time_ns()
        got = brute_class(case)
        stats["common ns"] += process_time_ns()-start
    else:
        start = process_time_ns()
        direct = pure_polynomial(small, degree)
        before = possible(direct, case.ranks)
        if len(small) == len(keys):
            stats["full"] += 1
            before.clear()
        stats["baseline ranks"] += len(before)
        poly = {key: c for key, c in zip(keys, small[0]) if c}
        stats["common ns"] += process_time_ns()-start
        start = process_time_ns()
        baseline = recover_all(case, poly, before)
        stats["baseline ns"] += process_time_ns()-start
        assert baseline == expected
        start = process_time_ns()
        reduced, _, rank = fmpz_mat(small).rref()
        assert rank == len(small)
        common = pure_polynomial(reduced.tolist(), degree)
        after = possible(common, case.ranks)
        stats["echelon ns"] += process_time_ns()-start
        assert after <= before
        stats["remaining ranks"] += len(after)
        stats["proper empty"] += bool(before and not after)
        stats["localized"] += bool(expected and common and len(after) < len(before))
        stats["uncertified loss"] += len(expected) if not common else 0
        start = process_time_ns()
        regular = recover_all(case, poly, after)
        stats["regular ns"] += process_time_ns()-start
        assert regular == expected
        start = process_time_ns()
        final = after
        if len(after) >= 2 and len(small) >= 2:
            extended = closure(case, degree, keys, small, stats)
            final = possible(extended, case.ranks)
            assert final <= after
        stats["extended ranks"] += len(final)
        stats["extra empty"] += bool(after and not final)
        got = recover_all(case, poly, final)
        stats["extended ns"] += process_time_ns()-start
    assert got == expected
    return got


def report(name, divide, stats):
    print(name, divide, {k: v for k, v in stats.items() if not k.endswith(" ns")})
    baseline = stats["common ns"]+stats["baseline ns"]
    ordinary = stats["common ns"]+stats["echelon ns"]+stats["regular ns"]
    extended = stats["common ns"]+stats["echelon ns"]+stats["extended ns"]
    print("common, baseline, ordinary, extended CPU ms",
          *(round(t/1e6, 3) for t in (stats["common ns"], baseline, ordinary, extended)))


def direct(box, target, jump, ranks):
    """Independent vertical scan, using (4x+1)^2=8f(x)+1."""
    points = set()
    for rank in range(ranks):
        level = target+rank*jump
        for v in range(-box, box):
            disc = 8*(level-value(0, v))+1
            if disc < 0:
                continue
            root = isqrt(disc)
            if root*root != disc:
                continue
            for signed in (root, -root):
                x, rem = divmod(signed-1, 4)
                if not rem and -box <= x < box:
                    points.add((rank, 0, x, v))
    return points


def miniature(divide):
    stats = Counter()
    for bits, h, mult, m, n in ((5, 2, 1, 5, 4), (6, 2, 2, 35, 4), (7, 3, 1, 175, 4)):
        s = 1 << bits
        a, box = mult*s, s*h
        base = (8*box)**2//72
        live = [u for u in range(m) if gcd(72*(base+a*u)+17, m) == 1]
        inverse = {value(x, 0) % s: x for x in range(s)}
        assert len(inverse) == s
        for u in (live[0], live[-1]):
            start = base+a*u
            expected = direct(box, start, a*m, n)
            stats["wrong step"] += len(expected ^ direct(box, start, a*(m+1), n))
            got = set()
            for v0 in range(s):
                x0 = inverse[(start-value(0, v0)) % s]
                case = Family(s, h, n, a*m, 0, x0, v0, start)
                hits = {pt for pt in expected if pt[3] % s == v0}
                got.update(solve(case, 2, divide, hits, stats))
            assert got == expected
    report("complete", divide, stats)
    return stats


def planted(divide):
    stats = Counter()
    r, a, n = 120, 1 << 80, 8
    box = 1 << (r-3)
    m = 35
    while 5*m*a*n < box**2//4:
        m *= 5
    for degree in (2, 3):
        for bits in (cutoff(r, degree, 3), 80):
            s = 1 << bits
            assert a % s == 0
            for rank, sign in ((0, -1), (3, 1), (7, -1)):
                x, v = sign*(box-1), -sign*(box//3+9)
                while gcd(72*value(x, v)+17, m) != 1:
                    x -= sign
                target = value(x, v)-rank*a*m
                case = Family(s, box//s, n, m*a, 0, x % s, v % s, target)
                solve(case, degree, divide, {(rank, 0, x, v)}, stats)
    report("planted", divide, stats)
    return stats


def edges():
    for axis in range(2):
        for coord in (-65, -64, 63, 64):
            x, v = (coord, -7) if axis == 0 else (11, coord)
            level = value(x, v)
            family = Family(32, 2, 4, 32*35, 0, x % 32, v % 32, level)
            expected = {pt for pt in direct(64, level, 32*35, 4)
                        if pt[2] % 32 == x % 32 and pt[3] % 32 == v % 32}
            assert ((0, 0, x, v) in expected) == (-64 <= coord < 64)
            solve(family, 2, True, expected, Counter())


def wider_cases(rank_bits):
    r, a, n = 180, 1 << 121, 1 << rank_bits
    t = 1 << r
    base, rem = divmod(t*t+12*a-16, 72)
    assert not rem
    m = 35
    while 5*m*a*n < t*t//256:
        m *= 5
    for rank, sign in ((0, 1), (n//3, -1), (n-1, 1)):
        v = -sign*(t//40)+3
        x0 = 0
        for bit in range(121):
            if (value(x0, v)-base) >> bit & 1:
                x0 += 1 << bit
        level = base+a*(rank*m+m//2)
        x = (sign*isqrt(8*(level-value(0, v))+1)-1)//4
        x -= (x-x0) % a
        while gcd(72*value(x, v)+17, m) != 1:
            x += a
        u, rem = divmod(value(x, v)-base-rank*a*m, a)
        assert not rem and 0 <= u < m and abs(x) < t//8
        other = u+1
        while gcd(72*(base+a*other)+17, m) != 1:
            other += 1
        assert other < m
        for degree in (2, 3):
            for bits in (cutoff(r, degree, rank_bits), 121):
                s = 1 << bits
                assert a % s == 0
                for start in (u, other):
                    case = Family(s, t//(8*s), n, a*m, 0, x % s, v % s, base+a*start)
                    plant = (rank, 0, x, v) if start == u else None
                    yield case, degree, plant


def policy(case, degree, method):
    keys, small = relations(case, degree, True)
    assert small
    poly = {key: c for key, c in zip(keys, small[0]) if c}
    if method == "all":
        selected = set(range(case.ranks))
    elif len(small) == len(keys):
        selected = set()
    elif method == "single":
        selected = possible(pure_polynomial(small, degree), case.ranks)
    else:
        reduced, _, _ = fmpz_mat(small).rref()
        selected = possible(pure_polynomial(reduced.tolist(), degree), case.ranks)
        if method == "extended" and len(selected) >= 2 and len(small) >= 2:
            selected = possible(closure(case, degree, keys, small, Counter()), case.ranks)
    return recover_all(case, poly, selected), len(selected)


def wider():
    methods = ("all", "single", "ordinary", "extended")
    for rank_bits in (5, 7):
        cases = list(wider_cases(rank_bits))
        reference = {}
        for order in (methods, methods[::-1]):
            clocks, checks = Counter(), Counter()
            for method in order:
                for index, (case, degree, plant) in enumerate(cases):
                    clock = process_time_ns()
                    got, count = policy(case, degree, method)
                    clocks[method] += process_time_ns()-clock
                    checks[method] += count
                    if plant:
                        assert plant in got
                    assert reference.setdefault(index, got) == got
            print("wider ranks, blocks, sites, checks, CPU ms", 1 << rank_bits, len(cases),
                  sum(map(len, reference.values())), dict(checks),
                  {k: round(v/1e6, 3) for k, v in clocks.items()})


if __name__ == "__main__":
    physical()
    edges()
    for divide in (False, True):
        small, large = miniature(divide), planted(divide)
        assert small["wrong step"] and small["unsafe division"]
        if divide:
            combined = small+large
            assert combined["proper empty"] and combined["localized"]
            assert combined["uncertified loss"] or small["fallback"]
            assert combined["extra empty"]
    wider()
