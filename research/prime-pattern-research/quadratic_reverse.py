"""Finite controls for the reverse incidence calculation on the one-layer block."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial, gcd

from cycle_bit import SQUARE_SECONDS
from quadratic_gaussian import bilinear
from quadratic_gram import classes, det
from quadratic_linear import projective_directions
from quadratic_single_bounds import B, LIVE, M, N
from quadratic_support import exp_interval


def norm(point):
    return sum(x*x for x in point)


def dyadic():
    counts = Counter()
    seeds = [(a, b, c, d) for a, b, c, d in product(range(8), repeat=4)
             if a % 4 == 1 and c % 4 == 2 and (b+d) % 8 == 2
             and norm((a, b, c, d)) % 16 == 15 and bilinear((a, b, c, d)) % 8 == 0]
    for h in (8, 16, 32, 64):
        assert len(seeds) == h*h//16
        children = []
        for r in seeds:
            histogram = Counter()
            for bits in product(range(2), repeat=4):
                point = tuple(x+h*y for x, y in zip(r, bits))
                q, z = norm(point), bilinear(point)
                assert (q+1) % (2*h) == z % h == 0
                key = ((q+1)//(2*h) % 2, z//h % 2)
                histogram[key] += 1
                if key == (0, 0):
                    children.append(point)
            assert len(histogram) == 4 and set(histogram.values()) == {4}
            counts["lift trials"] += 16
            for phase in range(1, h//2):
                modulus = h//2//gcd(phase, h//2)
                unit = phase//gcd(phase, h//2)
                w = tuple(unit*x % modulus for x in r)
                assert (norm(w)+unit*unit) % modulus == bilinear(w) % modulus == 0
                counts["dual phases"] += 1
            for m in (2, 4):
                residues = Counter()
                a, b, c, d = r
                offset = -(norm(r)+1)//(2*h)
                for i, j, k, l in product(range(m), repeat=4):
                    first = (offset-b*j-c*k-d*l)*pow(a, -1, h//2) % (h//2)
                    t = (first+i*(h//2), j, k, l)
                    point = tuple(x+h*y for x, y in zip(r, t))
                    q, z = norm(point), bilinear(point)
                    assert (q+1) % (h*h) == z % h == 0
                    residues[(q+1)//(h*h) % m, z//h % m] += 1
                assert len(residues) == m*m and set(residues.values()) == {m*m}
                counts["quotient classes"] += m**4
        seeds = children
    print("Canonical dyadic seeds at 128, controls", len(seeds), dict(counts))


def odd_dual():
    counts = Counter()
    for m in (3, 5, 7, 9, 11, 13, 15, 17, 21, 25):
        directions = projective_directions(m)
        frequencies = Counter()
        accepted = 0
        half = pow(2, -1, m)
        for u, v in directions:
            for k, l in product(range(m), repeat=2):
                phase = (k*u % m, l*(v-u) % m, k*v % m, -l*(u+v) % m)
                assert bilinear(phase) % m == 0
                frequencies[phase] += 1
                # M rows k*(-v,u) and l*(-v,u) in the right kernel chart.
                point = (-k*v, half*l*(v+u), k*u, half*l*(v-u))
                assert bilinear(point) % m == 0
                assert (norm(point)-(u*u+v*v)*(k*k+half*l*l)) % m == 0
                accepted += gcd(norm(point), m) == 1
        for phase, hits in frequencies.items():
            assert hits*m <= gcd(m, *phase)*len(directions)
        counts["primal and dual each"] += sum(frequencies.values())
        counts["distinct frequencies"] += len(frequencies)
        if m in (3, 5, 7, 11, 13, 17):
            chi1 = 1 if m % 4 == 1 else -1
            chi2 = 1 if m % 8 in (1, 3) else -1
            assert accepted == (m-chi1)*(m-1)*(m-chi2)
    for p in (3, 5, 7, 11, 13, 17):
        zeros = common = 0
        for point in product(range(p), repeat=4):
            if norm(point) % p == 0:
                zeros += 1
                common += bilinear(point) % p == 0
        assert zeros == p**3+p*p-p and common <= 4*p*p
        counts["unrestricted points"] += p**4
    print("Odd incidence and alias controls", dict(counts))


def odd_images():
    counts = Counter()
    for m in (3, 5, 7, 9, 15, 17, 21, 25, 27, 35, 45):
        cells = Counter()
        fixed = Counter()
        lines = [(a, b) for a, b in projective_directions(m) if gcd(a*a+2*b*b, m) == 1]
        assert len(lines) == len(classes(m)[0])
        for a, b in lines:
            for c, d in product(range(m), repeat=2):
                if gcd(c*c+d*d, m) > 1:
                    continue
                matrix = ((a*c, a*d), (b*c, b*d))
                q = (norm(matrix[0])+2*norm(matrix[1])) % m
                cells[q, a, b] += 1
                if d == 0 and q == 1:
                    fixed[a, b] += 1
                if m <= 9:
                    # Vary a unit cofactor through the next m possibilities.
                    flat = matrix[0]+matrix[1]
                    index = next(i for i, x in enumerate(reversed(flat)) if gcd(x, m) == 1)
                    for level in (m, m*m):
                        lifts = set()
                        for digit in range(m):
                            lifted = list(flat)
                            lifted[index] += digit*level
                            value = 2*det((lifted[:2], lifted[2:]))
                            lifts.add(value//level % m)
                        assert len(lifts) == m
                        counts["next digits"] += m
        phi = sum(gcd(x, m) == 1 for x in range(m))
        assert len(cells) == phi*len(lines) and len(set(cells.values())) == 1
        assert 0 < len(fixed) < len(lines)
        counts["joint cells"] += len(cells)
        counts["rank one matrices"] += sum(cells.values())
        counts["fixed kernel missing"] += len(lines)-len(fixed)
    print("Image equidistribution and negative control", dict(counts))


def margins():
    log_h = M//2
    log_t = N//2-log_h
    log_j = 24_659_582+(2*LIVE-1).bit_length()
    first = log_j-2*log_t
    second = log_h-1+2*log_j-4*log_t
    assert first <= -30_705_865 and second <= -6_046_256
    bits = 100_000
    prime_limit = 500_000
    dual_cutoff = 600_000
    small_modulus = prime_limit+bits+25+129*25
    scale = small_modulus+bits+401
    assert scale == 703_651
    assert 16*260*9*(log_h+1)*2**28*2**26 < 2**100
    assert log_h+log_j+scale+1 < 2**28 and log_j+1 < 2**26
    assert second+100+4*dual_cutoff < -3_640_000
    assert second+100+4*scale+4+129*25+8+prime_limit < -2_720_000
    assert Q(6**129, factorial(129)) < Q(1, 2**380)
    # A projective count is at most m times the inverse wheel.
    signature = 2*(bits+25)+2*bits+25+4
    assert signature == 400_079 and dual_cutoff-10 > prime_limit
    assert 40+86+30-prime_limit+signature+10 < -99_000
    assert 6*N < 2**20*prime_limit and 24*24*145**4 < 2**40
    print("Dual exponents, maximum auxiliary bits, signature cost",
          first, second, small_modulus, signature)


def estimates():
    # Integer lower log sums and the proven tail from quadratic_support.py.
    center = Q(1_200_046_635_626-853_520_605_535, 10**12)
    err = Q(84, 10**6)
    root_low, root_high = Q(141421356, 10**8), Q(141421357, 10**8)
    assert root_low**2 < 2 < root_high**2
    lo = exp_interval(center-err)[0]/root_high
    hi = exp_interval(center+err)[1]/root_low/(1-Q(1, B))
    lower = lo*(1-Q(4, B)-Q(1, 2**80))
    upper = hi*(1+Q(4, 10**8))+Q(1, 2**80)
    assert lower > Q(99986, 100000) and upper < Q(100004, 100000)
    expected = Q(100004, 100000)*LIVE
    path = (2*N-2)*SQUARE_SECONDS+Q(2*N-M-1, 1000)
    selection = (365-75)*86400-Q(LIVE, 1000)-2*path
    direct = ((5_171_097+1)*path+75*86400+Q(LIVE, 1000))/(365*86400)
    print("Selection days, direct T4-years", float(selection/86400), float(direct))
    print("Mean per slot, rounded block upper, ideal planting enrichment upper",
          float(lower), float(upper), float(expected), float(1/lower))
    for cap in (153_000_000, 160_000_000, 2**28):
        chance = Q(47, 80)-Q(1, 5000)-Q(1, 2**100)-expected/cap
        assert chance > Q(1, 2)
        seconds = selection/cap
        print("Cap, success lower, ms/output, GB/s for coordinates",
              cap, float(chance), float(1000*seconds), float(Q(2*N, 8)/seconds/10**9))


if __name__ == "__main__":
    margins()
    estimates()
    dyadic()
    odd_dual()
    odd_images()
