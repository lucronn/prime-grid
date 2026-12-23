"""Search all translations of inverse jumps sharing a continued-fraction bottom row."""

from math import gcd, isqrt
from time import process_time

from flint import ctx

from proth_diffusion_fareypool import FIRST, SIZE, U


SAMPLE = 16
CARRIES = tuple(k for k in range(-16, 33) if k % 4 in (2, 3))


def setup(u, first):
    labels = []
    for i in range(SAMPLE):
        s = (first+6*i) << u
        n = 1+58*s*s
        y = isqrt(n)
        radius = (isqrt(n-1)-6)//20
        limit = isqrt(16*n//(1+4*radius))
        labels.append((n, 58*s, y, radius, limit))
    return labels


def rows(limit):
    """All primitive positive bottom rows and one top row of determinant one."""
    for c in range(1, isqrt(limit//58)+1):
        for d in range(1, isqrt(limit-58*c*c)+1):
            if gcd(c, d) == 1:
                a = pow(d, -1, c)
                b = (a*d-1)//c
                yield a, b, c, d, 58*a*c+b*d, 58*c*c+d*d


def direct(u, first):
    labels = setup(u, first)
    hits, blocked = set(), set()
    starts = checks = 0
    for i, (n, omega, y, radius, limit) in enumerate(labels):
        for a, b, c, d, center, length in rows(limit):
            starts += 1
            factor = gcd(n, length)
            if factor > 1:
                assert factor < n
                blocked.add(i)
                continue
            seed = (a*omega+b)*pow(c*omega+d, -1, n) % n
            for z in range(-((y+center)//length), (y-center)//length+1):
                checks += 1
                w = (seed+z) % n
                x = (w+1+(w%2==0)*n)//2
                r = x*(x-1) % n
                if r <= radius:
                    hits.add((c, d, i, z, r, w))
    return hits, starts, checks, blocked


def candidates(u, first, count, center, length):
    """First congruence. The normalized residue uses no full-size state."""
    g = gcd(length, 58)
    m = length//g
    assert m > 1 and gcd(m, 6*58) == 1
    scale = 58*pow(2, u, m)
    inv = pow(6*scale, -1, m)
    for k in CARRIES:
        if gcd(k*(k-58), m) != 1:
            continue
        omega = center*(k-116)*pow(k, -1, m)
        i0 = (omega-first*scale)*inv % m
        for i in range(i0, count, m):
            yield k, i


def translation(n, omega, center, length, k):
    """Second congruence. n and omega may both be reduced modulo length squared."""
    g = gcd(length, 58)
    m = length//g
    e = center*center-58+2*center*omega+k*n
    quotient, rem = divmod(e, g*length)
    if rem:
        return None
    return -quotient*pow(2*(center+omega)//g, -1, m) % m


def factor_rows(u, first):
    """Charge a separate pass for the same row gcd information as the baseline."""
    labels = setup(u, first)
    blocked = set()
    for i, (n, _, _, _, limit) in enumerate(labels):
        for _, _, _, _, _, length in rows(limit):
            if gcd(n, length) > 1:
                blocked.add(i)
    return blocked


def transposed(u, first):
    labels = setup(u, first)
    hits = set()
    total_rows = visits = valid = checks = 0
    for _, _, c, d, center, length in rows(max(row[-1] for row in labels)):
        total_rows += 1
        step = length//gcd(length, 58)
        for k, i in candidates(u, first, SAMPLE, center, length):
            visits += 1
            n, omega, y, radius, limit = labels[i]
            if length > limit:
                continue
            assert gcd(n, length) == 1
            residue = translation(n, omega, center, length, k)
            if residue is None:
                continue
            valid += 1
            # Endpoints of sqrt((58-k)n+D L²) for D from 1 to 1+4R.
            low = max(-y, 1+isqrt((58-k)*n+length**2-1)-omega)
            high = min(y, isqrt((58-k)*n+(1+4*radius)*length**2)-omega)
            assert high-low < step*length
            start = -((center-low)//length)
            z = start+(residue-start) % step
            value = center+z*length
            if value > high:
                continue
            checks += 1
            score4, rem = divmod((value+omega)**2-(58-k)*n, length**2)
            assert rem == 0 and 1 <= score4 <= 1+4*radius
            r, rem = divmod(score4-1, 4)
            if not rem:
                w = (value+omega)*pow(length, -1, n) % n
                hits.add((c, d, i, z, r, w))
    return hits, total_rows, visits, valid, checks


def experiment(cases):
    totals = [0]*11
    direct_time = new_time = factor_time = 0
    for u, first in cases:
        start = process_time()
        expected, starts, checks, blocked = direct(u, first)
        split = process_time()
        hits, row_count, visits, valid, finalists = transposed(u, first)
        end = process_time()
        assert blocked == factor_rows(u, first)
        factor_time += process_time()-end
        assert hits == expected
        labels = setup(u, first)
        squares = mixed = 0
        factors = set()
        for c, d, i, z, r, w in sorted(hits):
            n, omega, _, radius, _ = labels[i]
            j = isqrt(1+4*r)
            if j*j != 1+4*r:
                continue
            squares += 1
            if w not in (j, n-j):
                mixed += 1
                factor = gcd(w-j, n)
                assert 1 < factor < n
                factors.add(i)
                print("Mixed", u, first+6*i, c, d, z, w, j, factor)
        stats = [starts, checks, row_count, visits, valid, finalists,
                 len(hits), squares, mixed, len(blocked), len(factors-blocked)]
        print("Run", u, first, *stats)
        totals = [a+b for a, b in zip(totals, stats, strict=True)]
        direct_time += split-start
        new_time += end-split
    print("Totals", *totals)
    print("Direct, transposed and separate gcd CPU", direct_time, new_time, factor_time)


def prize():
    # A small target-size probe of the modular stages, without the square-root clip.
    hits = passed = 0
    visited = set()
    for d in range(1 << 16, (1 << 16)+4096):
        length = 58+d*d
        center = -d
        modulus = length**2
        for k, i in candidates(U, FIRST, SIZE, center, length):
            hits += 1
            s = FIRST+6*i
            omega = 58*s*pow(2, U, modulus) % modulus
            n = (1+29*s*s*pow(2, 2*U+1, modulus)) % modulus
            assert gcd(n, length) == 1
            z = translation(n, omega, center, length, k)
            if z is not None:
                passed += 1
                visited.add(i)
                assert ((z*length+center+omega)**2-(58-k)*n) % modulus == 0
    print("Target rows, initial visits, second congruence, distinct labels",
          4096, hits, passed, len(visited))


def bounds():
    assert len(CARRIES) == 24
    assert 29*FIRST**2 > 1 << 28 and 29*(FIRST+6*(SIZE-1))**2 < 1 << 63
    bits = 2*U+1+63
    omega_bound = (bits-1)//24
    product_bits = (bits+1)//2+2
    small = sum(all(j%p for p in range(2, isqrt(j)+1)) for j in range(2, 65537))
    assert small == 6542 and product_bits < 2**28
    divisor_bound = 28*small+(product_bits-1)//16
    multiplier_count = sum(q%j == 0 for q in range(26, 75) for j in range(1, q+1))
    exponent = omega_bound+divisor_bound+multiplier_count.bit_length()+26
    box = 41_524_111
    assert 2*(2*box+6)+166_096_383 <= 4+2*U+1+28
    print("Input divisor bits, product divisor bits, multiplier count, row bits, exclusion exponent",
          omega_bound, divisor_bound, multiplier_count, 2*box-2, 2*box-2-exponent)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    experiment([(u, 7) for u in range(2, 8)])
    experiment([(1, 61), (1, 1807)])
    split = process_time()
    prize()
    print("Target stages CPU", process_time()-split)
    bounds()
    print("Total CPU", process_time()-start)
