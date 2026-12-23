"""Exact toy replays of the positive norm tally and the shared low-label batch."""

from collections import Counter
from math import gcd, isqrt

from prime_norm_sections import interval, root
from prime_norm_wheel import progression
from prime_norm_wheel_sampler import norm


def signed_pairs(S):
    """Odd primitive pairs at each possible content, retaining the trial count."""
    B = isqrt(S)
    g = 1
    while g <= B:
        for a in range(1, B // g + 1, 2):
            for v in range(1, B // g + 1, 2):
                yield g, a, v
        g *= 2


def signs(S, g, a, v):
    if g > 1:
        return (-1, 1)
    B = isqrt(S)
    lo = max(1, -((a * B - S) // v))
    hi = min(B, (S - a) // v)
    c = lo + (S * pow(v, -1, a) - lo) % a
    if c > hi:
        return (-1, 1)
    return (1,) if c % 2 else ()


def vertices(S, x, y):
    """Independent lattice enumeration by first coordinate."""
    B = isqrt(S)
    slope = -x * pow(3 * y, -1, S) % S
    for a in range(1, B + 1):
        residue = a * slope % S
        for b in (residue - S, residue):
            if not 0 < abs(b) <= B:
                continue
            g = gcd(a, b)
            if gcd(S, (a*x + 3*b*y) // g) * g == S:
                yield a, b


def slope_panel():
    stats = Counter()
    for s in range(2, 11):
        S = 1 << s
        observed = Counter()
        for r in range(1, S, 2):
            rays = list(vertices(S, 3*r, 1))
            assert 1 <= len(rays) <= 2
            if len(rays) == 2:
                (a, b), (c, d) = rays
                assert b*d < 0 and abs(a*d - b*c) == S
                stats["double vertices"] += 1
            winners = []
            for a, b in rays:
                g = gcd(a, b)
                if (1 if b > 0 else -1) in signs(S, g, a // g, abs(b) // g):
                    winners.append((a, b))
            assert len(winners) == 1
            observed[winners[0]] += 1
            stats["slopes"] += 1
        planned = Counter()
        for g, a, v in signed_pairs(S):
            if gcd(a, v) == 1:
                for sign in signs(S, g, a, v):
                    planned[g*a, sign*g*v] = max(1, g // 2)
        assert observed == planned
        stats["assigned to even"] += sum(n for ray, n in planned.items() if gcd(*ray) > 1)
        stats["negative winners"] += sum(n for (_, b), n in planned.items() if b < 0)
    assert all(stats.values())
    print("slope census", dict(stats))


def classes(value, modulus):
    """Compress the four odd square roots to two progressions."""
    assert modulus >= 8 and value % 8 == 1
    one = 1 + 4 * root(2, 1, -((value - 1) // 8), modulus // 8)
    step = modulus // 2
    return [(one % step, step), (-one % step, step)]


def members(lo, hi, residue, step):
    return range(lo + (residue - lo) % step, hi + 1, step)


def direct(Z):
    for x in range(1, isqrt(Z // 4) + 1, 2):
        remaining = Z - 4*x*x
        y = isqrt(remaining // 3)
        if 3*y*y == remaining and y:
            yield x, y


def single(S, Z, stats):
    for g, a, v in signed_pairs(S):
        if gcd(a, v) != 1:
            continue
        keep = signs(S, g, a, v)
        if not keep:
            continue
        M = S // g
        A = a*a + 12*v*v
        modulus = (4 if g == 1 else 32) * M*M
        rhs = A*Z if g == 1 else A*Z - 4*M*M
        for residue, step in classes(rhs * pow(3, -1, modulus), modulus):
            for delta in members(1, isqrt(A*Z // 3), residue, step):
                stats["square trials"] += 1
                square = (A*Z - 3*delta*delta) // 4
                linear = isqrt(square)
                if linear*linear != square:
                    continue
                assert linear % M == 0 and (g == 1 or linear // M % 2)
                for signed in (delta, -delta) if linear else (delta,):
                    x, rx = divmod(a*linear + 3*v*signed, A)
                    y, ry = divmod(4*v*linear - a*signed, A)
                    if rx or ry or not x*y:
                        continue
                    sign = 1 if x*y > 0 else -1
                    if sign in keep:
                        stats["zero projection"] += linear == 0
                        stats["even winners"] += g > 1
                        stats["negative winners"] += sign < 0
                        stats["representations"] += 1
                        yield abs(x), abs(y)


def labels():
    stats = Counter()
    values = list(range(31, 1 << 15, 96))
    counts = progression(31, 96, len(values))
    for i, Z in enumerate(values + [1183, 7423]):
        expected = sorted(direct(Z))
        if i < len(values):
            assert len(expected) == counts[i]
        for s in range(4, 11):
            S = 1 << s
            before = stats["square trials"]
            assert sorted(single(S, Z, stats)) == expected, (S, Z)
            if s % 2 == 0 and s >= 6 and Z < S**3 // 16:
                assert 128 * (stats["square trials"] - before) <= 43*S + 8*isqrt(S)
                stats["bounded counts"] += 1
            stats["label checks"] += 1
    assert stats["zero projection"] and stats["negative winners"] and stats["even winners"]
    print("one label", dict(stats))


def least(S, g, a, b, x, y):
    """Look for any earlier rival via its determinant with the supplied ray."""
    T, B = S // g, isqrt(S)
    ell = (a*x + 3*b*y) // T
    for k in (-2, -1, 1, 2):
        c = -k*T * pow(b, -1, a) % a
        d = (k*T + b*c) // a
        quotient, rem = divmod(x*c + 3*y*d, T)
        assert rem == 0
        offset = -quotient * pow(ell, -1, g) % g
        lo, hi = interval(c - 1, a, B)
        left, right = interval(d + B, b, 2*B + 1)
        rivals = members(max(lo, left), min(hi, right), offset, g)
        if rivals:
            t = rivals.start
            if (c + a*t, d + b*t) < (g*a, g*b):
                return False
    return True


def linear_classes(A, g, b, T, a, d, c):
    residue = a*d * pow(4*b*T, -1, A) % A
    if g == 1:
        yield residue, A
        return
    if g == 2:
        roots = [(1, 2)] if c % 4 == 1 else []
    else:
        roots = classes(c, g*g) if c % 8 == 1 else []
    for other, step in roots:
        yield residue + A * ((other - residue) * pow(A, -1, step) % step), A*step


def projections(X, Z0, S, stats):
    for g, a, v in signed_pairs(S):
        stats["trials"] += 2
        if gcd(a, v) != 1:
            continue
        T = S // g
        A = a*a + 12*v*v
        modulus = 4*T*T
        roots = classes(A*Z0 * pow(3, -1, modulus), modulus)
        for b in (-v, v):
            lo = -isqrt((A if b < 0 else a*a) * (X - 1) // 3)
            hi = -1 if b < 0 else isqrt(4*b*b * (X - 1))
            for residue, step in roots:
                for d in members(lo, hi, residue, step):
                    stats["projected"] += 1
                    c, remainder = divmod(A*Z0 - 3*d*d, modulus)
                    assert remainder == 0
                    for start, stride in linear_classes(A, g, b, T, a, d, c):
                        yield g, a, b, A, T, d, start, stride


def shared(S, Z0, stats):
    X, gap = S**3 // 16, 4*S*S
    length = X // gap
    cuts = {0, 1, length // 2, length - 1, length}
    anonymous = Counter()
    results = {"lex": [], "edge": []}
    work = Counter()
    for g, a, b, A, T, d, start, step in projections(X, Z0, S, work):
        def through(bound):
            if A*bound <= 3*d*d:
                return range(0)
            limit = isqrt((A*bound - 1 - 3*d*d) // (4*T*T))
            lo = max(-limit, (-3*b*d) // (a*T) + 1)
            if b > 0:
                lo = max(lo, (a*d) // (4*b*T) + 1)
                hi = limit
            else:
                hi = min(limit, -((-a*d) // (4*b*T)) - 1)
            return members(lo, hi, start, step)

        limit = isqrt((A*X - 1 - 3*d*d) // (4*T*T))
        work["attempts"] += len(members(1 if b > 0 else -limit, limit, start, step))
        values = through(X)
        if not values:
            continue
        work["occupied progressions"] += 1
        work["multi-output"] += len(values) > 1
        first = None
        for ell in values:
            x, rx = divmod(a*T*ell + 3*b*d, A)
            y, ry = divmod(4*b*T*ell - a*d, A)
            assert not (rx or ry) and min(x, y) > 0
            h, rem = divmod(norm(x, y) - Z0, gap)
            assert rem == 0 and 0 <= h < length
            canonical = least(S, g, a, b, x, y)
            rays = list(vertices(S, x, y))
            assert (g*a, g*b) in rays and canonical == ((g*a, g*b) == min(rays))
            identity = (x % S, y % S, canonical)
            if first is None:
                first = identity
                if canonical:
                    for cut in cuts:
                        anonymous[cut] += len(through(Z0 + gap*cut))
            assert identity == first
            if canonical:
                results["lex"].append((h, x, y))
            if (1 if b > 0 else -1) in signs(S, g, a, abs(b)):
                results["edge"].append((h, x, y))
            work["zero linear"] += ell == 0
            work["even content"] += g > 1
            work["negative sign"] += b < 0
            work["positive sign"] += b > 0
    B = isqrt(S)
    assert 3*work["trials"] == 2*S + 4
    assert 36*work["projected"] <= 47*S + 144 + 48*B
    assert 6*work["attempts"] <= 15*S + 48 + 16*B
    expected = [(h, x, y) for h in range(length) for x, y in direct(Z0 + gap*h)]
    for output in results.values():
        assert sorted(output) == expected
    for cut in cuts:
        assert anonymous[cut] == sum(h < cut for h, _, _ in expected)
    stats.update(work)
    stats["batches"] += 1
    stats["labels"] += length
    stats["points"] += len(expected)
    stats["interval cuts"] += len(cuts)


def batches():
    stats = Counter()
    for s in (6, 8, 10, 12):
        S, B = 1 << s, 1 << (s // 2)
        for Z in (31, 127, norm(13, 13), norm(43, 3), norm(B + 1, 3*B - 1)):
            shared(S, Z % (4*S*S), stats)
        if s >= 10:
            first = norm(S - 3, 1)
            assert norm(2*S - 3, 4*S + 1) == first + 15 * (4*S*S) < S**3 // 16
            before = stats["multi-output"]
            shared(S, first, stats)
            assert stats["multi-output"] > before
    print("whole batches", dict(stats))
    assert all(stats[k] for k in ("multi-output", "zero linear", "even content",
                                  "negative sign", "positive sign"))


if __name__ == "__main__":
    slope_panel()
    labels()
    batches()

