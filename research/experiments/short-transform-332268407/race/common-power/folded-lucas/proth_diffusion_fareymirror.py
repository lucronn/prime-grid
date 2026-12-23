"""Four-height reflection, direct divisor controls and a finite coverage bound."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx

from proth_diffusion_fareydual import HEIGHTS, least, solutions
from proth_diffusion_fareyshort import power_hits, selected, short_mask
from proth_diffusion_fareysymbol import chi, phi


def constant(d, w):
    return int(d in (9, 13, 21)) ^ (chi(w) and d % 16 in (1, 5))


def intervals(P, D, cross):
    """Evaluate the moving part at phase cross/D, using strict integer endpoints."""
    cross %= 16*D
    label = least(pow(D, -1, 32), 32)
    answer = int(2*least(cross, 16*D) > label*D)
    for p in (3, 5, 7):
        for C in (1, 2):
            radius2 = p*D*D - (C*P)**2
            if radius2 <= 0:
                continue
            radius = isqrt(radius2-1)
            for s in range(-((radius+C*cross)//D), (radius-C*cross)//D+1):
                A, remainder = divmod(s*s-p, C)
                if remainder == 0 and (A*D) % 32 in (1, 31):
                    answer ^= 1
    return answer


def individual(P, u, r):
    """Reference including the nonlocal square orientation."""
    g = r & -r
    w = r//g
    D = u*u+r*r
    Y = r*pow(u, -1, D) % D
    arg = P//(16*g)*pow(u, -1, w) % w
    psi = phi(w, arg) & 1
    return psi ^ constant(D % 32, w) ^ intervals(P, D, P*Y)


def reflected(P, g, m, w, t):
    """Only a single inverse modulo w, with no sign-orientation traversal."""
    center = (2*m-1)*w
    phase = P//(16*g)*pow(t, -1, w) % w
    answer = 0
    for sign in (-1, 1):
        u = center+sign*t
        D = u*u+(g*w)**2
        assert D < P
        cross, remainder = divmod(sign*16*phase*D - (P//g)*u, w)
        assert remainder == 0
        answer ^= constant(D % 32, w) ^ intervals(P, D, cross)
    return answer


def pairs(P):
    """Reflect on every full pair for which the larger norm is below P."""
    for j in range(1, P.bit_length()//2):
        g = 1 << j
        for w in range(3, isqrt((P-1)//(g*g+1))+1, 2):
            limit = isqrt(P-1-(g*w)**2)
            for center in range(w, limit, 2*w):
                for t in range(2, min(w, limit-center+1), 2):
                    if gcd(t, w) == 1:
                        yield g, (center//w+1)//2, w, t


def check(h, direct):
    P = 1 << (h+1)
    bits = Counter()
    if direct:
        singles = 0
        for p in HEIGHTS:
            for i, v, m in solutions(p, h):
                if v > 4*m and (v-4*m) % 32 in (1, 31):
                    bits[least(2*i*pow(v, -1, P), P)] ^= 1
        for u in range(1, isqrt(P-1)+1, 2):
            for r in range(2, isqrt(P-1-u*u)+1, 2):
                if gcd(u, r) == 1:
                    slope = least(r*pow(u, -1, P), P)
                    assert individual(P, u, r) == bits[slope]
                    singles += 1
        print("Individual strict bits checked", singles)
    seen = set()
    totals = Counter()
    for g, m, w, t in pairs(P):
        values = []
        for u in ((2*m-1)*w-t, (2*m-1)*w+t):
            a = least(g*w*pow(u, -1, P), P)
            assert 0 < a < P//2 and a not in seen
            seen.add(a)
            values.append(bits[a] if direct else individual(P, u, g*w))
        assert reflected(P, g, m, w, t) == values[0] ^ values[1]
        totals[sum(values)] += 1
    print("h, pairs, both zero, both one, unequal", h, len(seen)//2,
          totals[0], totals[2], totals[1])


def old_rule():
    h = 19
    radius = isqrt((1 << (2*h+2))//7)
    count = misses = 0
    for u in range(1, isqrt(radius)+1, 2):
        for r in range(2, isqrt(radius-u*u)//2+1, 2):
            if (r & -r).bit_length() % 2 or gcd(u, r) != 1 or not selected(u, r, radius):
                continue
            count += 1
            misses += (short_mask(1, h, u, r) ^ short_mask(1, h, u, 2*r)) & 1
    hits, _ = power_hits(83048201)
    assert 3 in hits and 4 not in hits
    print("Old adjacent pairs, unequal", count, misses)


def matrix(g, m):
    entries = Counter()
    for w in range(1, 16, 2):
        for t in range(0, 16, 2):
            center = (2*m-1)*w
            d = ((center-t)**2+(g*w)**2) % 32
            e = ((center+t)**2+(g*w)**2) % 32
            sign = (-1)**(constant(d, w) ^ constant(e, w))
            entries[d, e, sign] += 1
    assert len(entries) == 16 and set(entries.values()) == {4}
    signs = {(a, b): s for a, b, s in entries}
    residues = sorted({a for a, _ in signs})
    H = [[signs[a, b] for b in residues] for a in residues]
    for i, row in enumerate(H):
        for j, other in enumerate(H):
            assert sum(a*b for a, b in zip(row, other)) == 4*(i == j)
    return residues, H


def small_phases(g, m):
    residues, H = matrix(g, m)
    # Constant between half-integer breakpoints. Use open unit cells centered at 0..15.
    x = [[(-1)**(2*least(t, 16) > least(pow(d, -1, 32), 32))
          for d in residues] for t in range(16)]
    transforms = [[sum(a*b for a, b in zip(row, v)) for row in H] for v in x]
    both = [sum(sum(a*b for a, b in zip(transforms[t], x[(s-t) % 16]))
                for t in range(16)) for s in range(16)]
    return min(both), max(both)


def arcs(residues):
    """Circle centers in [0,16) and parameters of positive-C corrections."""
    for d in residues:
        for p in (3, 5, 7):
            for C in (1, 2):
                for s in range(16*C):
                    A, remainder = divmod(s*s-p, C)
                    if remainder == 0 and A*d % 32 in (1, 31):
                        yield p, C, (-s) % (16*C)


def phase_bound(g):
    """Area where the longer vector has row parity, outside the short disk."""
    residues, H = matrix(g, 1)
    wanted = prod(H[0]) == -1
    for m in range(8):
        assert all((prod(row) == -1) == wanted for row in matrix(g, m)[1])
    corrections = list(arcs(residues))
    bins = 2048
    scale = 1 << 20
    period = 16*scale
    start = isqrt(bins*bins//7)+1
    assert start*start*7 > bins*bins

    def radius(p, C, k):
        # Lower endpoints rounded down to a grid of 1/scale.
        squared = (p*k*k - (C*bins)**2)*scale**2
        return isqrt(max(0, squared)//(C*k)**2)

    def row_length(k):
        endpoints = []
        parity = 0
        error = 0
        for d in residues:
            start = least(pow(d, -1, 32), 32)*scale//2
            endpoints.extend((start, period-start))
        for p, C, index in corrections:
            center = index*scale//C
            lower = radius(p, C, k)
            upper = radius(p, C, k+1)+1
            error += 2*(upper-lower)
            if lower:
                left, right = (center-lower) % period, (center+lower) % period
                endpoints.extend((left, right))
                parity ^= left > right
        previous = total = 0
        for point in sorted(endpoints):
            if parity == wanted:
                total += point-previous
            previous = point
            parity ^= 1
        if parity == wanted:
            total += period-previous
        return max(0, total-error)

    return Fraction(sum(row_length(k) for k in range(start, bins)), bins*period)


def area(first_j, last_j):
    """Lower bound for the participating slope fraction in this valuation range."""
    scale = 1 << 48
    total = 0
    for j in range(first_j, last_j+1):
        g = 1 << j
        for m in range(1, 4097):
            H = g*g + 2*m*(2*m-1)
            total += (scale*(3*H*H-g*g))//(3*H**3)
    return 8*Fraction(total, scale)*Fraction(100000, 314160)**2


def coverage():
    for g in (2, 4, 8):
        for m in range(8):
            assert small_phases(g, m) == (0, 112 if g == 2 else 16)
    small = Fraction(100000, 264576)
    cancelled = unequal = 0
    for g, proportion in [(2, area(1, 1)), (4, area(2, 12))]:
        extra = phase_bound(g)
        print("g, area bound, row-area bound", g, float(proportion), float(extra))
        cancelled += proportion*(Fraction(1, 4)+small/4+extra/8)
        gain = Fraction(1, 32) if g == 2 else Fraction(7, 32)
        unequal += proportion*(Fraction(1, 4)+small*gain+extra/8)
    discrepancy = Fraction(1, 10**6)
    assert cancelled - discrepancy > Fraction(21, 100)
    assert unequal - discrepancy > Fraction(185, 1000)
    print("Lower fractions before discrepancy", float(cancelled), float(unequal))


if __name__ == "__main__":
    ctx.threads = 1
    started = process_time()
    for h in range(7, 12):
        check(h, True)
    for h in (13, 16):
        check(h, False)
    old_rule()
    coverage()
    print("CPU seconds", round(process_time()-started, 4))
