"""A shared primality certificate and smooth two-axis Gaussian norm grid."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as Dec
from hashlib import sha256
from itertools import product
from math import gcd, isqrt, prod
from struct import pack

import numpy as np
from flint import arb, ctx, fmpz

from gfn_gaussian_norm import M, gaussian_power, root
from gfn_gaussian_pivots import JOBS
from gfn_seed_join import plan
from structure import primes_through

SIZE = 2400
BOUNDS = (113, 149, 197, 257, 337, 449)
SHIFTS = (1, 5, 9, 13, 17, 21)
MIN_BITS, MAX_BITS = 332192808, 333192838
RATES = (("112353.622917", "3870.098130", "6.450033048", "6.313053088"),
         ("125907.975915", "3957.714209", "7.252794350", "7.198244316667"))
YEAR_MS = Dec(31557600000)
SCREEN = Dec("1953.673723792")/13246


def check_label(a, b, d, h, m, sign, small, counts):
    g = a*a+b*b
    f = (1 << (h*m//2))*d**m
    assert f > (1+g**(m//2))**2
    real, imag = gaussian_power(a, b, m)
    k = (d*d*g) << h
    n = k**m+2*sign*f*imag+1
    assert n == (f*real)**2+(f*imag+sign)**2 and n % 12 == 5
    odd = [int(p) for p, _ in fmpz(d).factor() if p != 2]
    radical = prod(odd)
    w = pow(3, (n-1)//(2*radical), n)
    euler = pow(w, radical, n)
    assert euler == pow(3, (n-1)//2, n)
    prime = bool(fmpz(n).is_prime())
    counts["labels"] += 1
    counts["primes"] += prime
    counts["distinct odd tests"] += len(odd)
    passed = euler == n-1
    fallback = False
    for p in odd:
        residue = pow(w, 2*radical//p, n)
        assert residue == pow(3, (n-1)//p, n)
        if not passed or gcd(residue-1, n) == 1:
            continue
        fallback = True
        passed = False
        for base in range(2, 101):
            t = pow(base, (n-1)//p, n)
            if pow(t, p, n) != 1:
                break
            if gcd(t-1, n) == 1:
                passed = True
                counts["max alternate"] = max(counts["max alternate"], base)
                break
    assert passed == prime
    counts["fallback labels"] += fallback
    common = gcd(n, k*k-1)
    assert common == gcd(2+2*sign*f*imag, k*k-1)
    counts["inert screen gcd"] += common > 1
    for q in small:
        if n % q or q == n:
            continue
        assert not passed
        if q % 4 == 1:
            assert (q-1) % (4*m) == 0
            j = root(q)
            assert any((f*pow(a+b*r, m, q)+sign*r) % q == 0 for r in (j, -j))
            counts["split"] += 1
        else:
            assert (q+1) % (2*m) == 0 and common % q == 0 and n % (q*q) == 0
            assert k % q == pow(-1, (q+1)//(2*m), q)
            counts["inert"] += 1
    return n


def certificate_controls():
    small = primes_through(4096)
    for m, first, end in ((8, 11, 14), (16, 15, 17)):
        counts = Counter()
        seen = set()
        for a in range(first, end+1):
            for b in range(1, a):
                g = a*a+b*b
                if not g % 2 or gcd(a, b) != 1 or any(e > 1 for _, e in fmpz(g).factor()):
                    continue
                for d in (10, 25, 35, 49, 55, 70, 77, 125, 175):
                    h = 1
                    while (1 << (h*m//2))*d**m <= (1+g**(m//2))**2:
                        h += 1
                    for sign in (-1, 1):
                        seen.add(check_label(a, b, d, h, m, sign, small, counts))
        print("Panel m, unique, counters", m, len(seen), dict(counts))
    counts = Counter()
    check_label(2, 1, 5, 3, 8, -1, small, counts)
    assert counts["primes"] == counts["fallback labels"] == 1
    print("Forced fallback", dict(counts))


def directions(bound, high):
    primes = [p for p in primes_through(bound) if p % 4 == 1]
    norms = []

    def visit(start, norm, factors):
        if norm*100 >= high*95:
            norms.append((norm, factors))
        for i in range(start, len(primes)):
            p = primes[i]
            if norm*p > high:
                break
            visit(i+1, norm*p, factors+(p,))

    visit(0, 1, ())
    result = []
    for norm, factors in sorted(norms, reverse=True):
        for signs in product((-1, 1), repeat=len(factors)-1):
            angle = (factors[0],)+tuple(s*p for s, p in zip(signs, factors[1:], strict=True))
            result.extend(((norm, angle), (norm, tuple(-p for p in angle))))
            if len(result) == SIZE:
                return result
    return result


def target_angles():
    high = int((arb(2)**(arb(MIN_BITS)/(3*M))).floor().unique_fmpz())
    for bound in BOUNDS:
        angles = directions(bound, high)
        print("Direction cutoff, orientations, minimum norm", bound, len(angles),
              min((g for g, _ in angles), default=0))
        if len(angles) == SIZE:
            assert len(set(angles)) == SIZE
            return angles
    raise RuntimeError("insufficient distinct angular axes")


def gaussian_seed(p):
    for x in range(1, isqrt(abs(p))+1):
        y = isqrt(abs(p)-x*x)
        if x*x+y*y == abs(p):
            return x, y if p > 0 else -y
    raise ValueError(p)


def coordinates(angles):
    points = []
    for g, terms in angles:
        x, y = 1, 0
        for term in terms:
            a, b = gaussian_seed(term)
            x, y = a*x-b*y, b*x+a*y
        while x <= 0 or y < 0:
            x, y = y, -x
        assert x*y and x != y and x*x+y*y == g and gcd(x, y) == 1
        points.append((x, y))
    assert len(set(points)) == len(points)
    assert all(points[i+1] == points[i][::-1] for i in range(0, len(points), 2))
    return points


def scale_candidates(angles, h):
    low_g, high_g = angles[-1][0], angles[0][0]
    lo = int((arb(2)**(arb(MIN_BITS)/M-h)/low_g).sqrt().ceil().unique_fmpz())
    hi = int((arb(2)**(arb(MAX_BITS)/M-h)/high_g).sqrt().floor().unique_fmpz())
    assert ((lo*lo) << h)*100 > 101*high_g**2
    samples = {bound: [] for bound in BOUNDS}
    primes = [p for p in primes_through(BOUNDS[-1]) if p != 3]
    block = 1 << 17
    for start in range(lo, hi+1, block):
        residual = np.arange(start, min(hi+1, start+block), dtype=np.int64)
        for p in primes:
            power = p
            while power <= hi:
                residual[(-start) % power::power] //= p
                power *= p
            if p in samples and len(samples[p]) < SIZE:
                ids = np.flatnonzero(residual == 1)[:SIZE-len(samples[p])]
                samples[p].extend((start+ids).tolist())
        if len(samples[BOUNDS[0]]) == SIZE:
            break
    return {b: row for b, row in samples.items() if len(row) == SIZE}


def power_plan(words):
    # Distinct prime names for signed Gaussian factors prevent aliasing.
    alphabet = sorted({p for word in words for p in word})
    codes = dict(zip(alphabet, primes_through(4096)))
    factors = [sorted(codes[t] for t in word) for word in words]
    with redirect_stdout(None):
        seeds, nodes, program = plan([prod(row) for row in factors], factors, True)
    return seeds, nodes, list(program), {v: p for p, v in codes.items()}


def rational_words(scales):
    # The otherwise absent prime 3 represents the common target shift.
    return [[3]+[int(p) for p, e in fmpz(d).factor() for _ in range(e)] for d in scales]


def widths(angles, scales, h):
    out = []
    for g, d in ((angles[-1][0], scales[0]), (angles[0][0], scales[-1])):
        k = (g*d*d) << h
        bits = M*arb(k).log()/arb(2).log()
        lower = int((bits-arb(2)**-90).floor().unique_fmpz())
        upper = int((bits+arb(2)**-90).floor().unique_fmpz())
        assert MIN_BITS <= lower == upper < MAX_BITS
        out.append(lower+1)
    return out


def cost(h, width, gates):
    suffix = h*M//2
    result = []
    for base, extra, mixed, plain in RATES:
        base, extra, mixed, plain = map(Dec, (base, extra, mixed, plain))
        initial = JOBS*((width+128-suffix)*mixed+suffix*plain)/YEAR_MS
        reserve = 20*width*mixed/YEAR_MS
        total = initial+extra+reserve+gates*SCREEN
        result.append((total/base, total, initial, reserve, (base-extra-initial-reserve)/SCREEN))
    return result


def grid():
    angles = target_angles()
    coords = coordinates(angles)
    right = power_plan([word for _, word in angles])
    best = None
    for h in SHIFTS:
        for bound, scales in scale_candidates(angles, h).items():
            interval = widths(angles, scales, h)
            left = power_plan(rational_words(scales))
            seeds = left[0]+right[0]-1
            gates = seeds*23+192+left[1]+right[1]
            prices = cost(h, interval[1], gates)
            score = max(row[0] for row in prices)
            print("Grid", h, bound, *interval, seeds, left[1], right[1], gates,
                  *(round(float(row[1]), 3) for row in prices))
            if best is None or (score, h, bound) < best[:3]:
                best = score, h, bound, scales, left, prices
    if best is None:
        raise RuntimeError("no complete scale interval")
    _, h, bound, scales, left, prices = best
    digest = sha256(b"".join(pack("<I", v) for v in scales))
    digest.update(b"".join(pack("<II", x, y) for x, y in coords))
    print("Selected h, bound, scales, G, norms, SHA", h, bound, scales[0], scales[-1],
          angles[-1][0], angles[0][0], len({g for g, _ in angles}), digest.hexdigest())
    for ratio, total, initial, reserve, budget in prices:
        print("Total, initial, reserve, gate budget, saving %, speedup",
              *(round(x, 8) for x in (total, initial, reserve, budget, 100*(1-ratio), 1/ratio)))
    return h, scales, coords, left, right


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable scale checks")
    with ctx.workprec(160):
        certificate_controls()
        grid()
