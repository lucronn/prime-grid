"""Walsh degree of the contrast from a modular square and a Fourier frequency."""

from collections import Counter
from itertools import combinations_with_replacement
import json
from math import factorial, gcd, prod
import sys

from flint import acb, arb, ctx, fmpz

from affine_gap import laws
from keep_square import HERE, RANKING, decimal


def walsh(values):
    out = list(values)
    width = 1
    while width < len(out):
        for i in range(0, len(out), 2*width):
            for j in range(i, i+width):
                left, right = out[j], out[j+width]
                out[j], out[j+width] = left+right, left-right
        width *= 2
    return [x/len(out) for x in out]


def square(x):
    return x*x


def check_fourth_tuples(prime):
    """Count all ordered four-tuples through multisets with permutation weights."""
    bins = Counter()
    for xs in combinations_with_replacement(range(1, prime), 4):
        inverse = [pow(x, -1, prime) for x in xs]
        key = tuple(t % prime for t in (sum(xs), sum(map(square, xs)),
                                       sum(inverse), sum(map(square, inverse))))
        bins[key] += factorial(4)//prod(factorial(v) for v in Counter(xs).values())
    assert sum(bins.values()) == (prime-1)**4
    for (s, s2, _, _), count in bins.items():
        exceptional = (s*s-s2) % prime == 0
        assert count <= (24*(prime-1) if exceptional else 24)
    collisions = sum(map(square, bins.values()))
    assert collisions <= 600*prime**4
    return dict(prime=prime, collisions=collisions, tuples=sum(bins.values()))


def local_tables(prime, other):
    """Count square roots and sum the active CRT additive phase over those roots."""
    counts = [0]*prime
    amplitudes = [arb(0) for _ in range(prime)]
    mult = 2*pow(other, -1, prime)
    for t in range(prime):
        counts[t*t % prime] += 1
        amplitudes[t*t % prime] += (2*arb.pi()*(mult*t % prime)/prime).cos()
    return counts, amplitudes


def hyperbola(prime, other, offset):
    """Local twisted products, evaluated through t-y and t+y instead of square bins."""
    result = {}
    local = 2*pow(other, -1, prime) % prime
    for use_first in (False, True):
        for use_second in (False, True):
            terms = [acb(0) for _ in range(prime)]
            for diff in range(1, prime):
                total = -offset*pow(diff, -1, prime) % prime
                x = (total+diff)*pow(2, -1, prime) % prime
                y = (x-diff) % prime
                assert (y*y-x*x-offset) % prime == 0
                index = local*(use_first*x+use_second*y) % prime
                terms[x*x % prime] += acb(0, 2*arb.pi()*index/prime).exp()
            result[use_first, use_second] = acb.dft(terms)
    assert abs(result[False, False][0] - (prime-1)) < arb(2)**-100
    return result


def check_centered(q, r, offset, transform):
    left = hyperbola(q, r, offset)
    right = hyperbola(r, q, offset)
    right[False, False][0] = acb(0)
    iq, ir = pow(r, -1, q), pow(q, -1, r)
    for k, value in enumerate(transform):
        separate = sum(left[a, b][k*iq % q]*right[not a, not b][k*ir % r]
                       for a, b in left)
        assert abs(value-separate) < arb(2)**-90


def check_mersenne(p, q, r):
    n = 2**p-1
    assert q*r == n and q < r
    actual, control = laws(n)
    counts_q, active_q = local_tables(q, r)
    counts_r, active_r = local_tables(r, q)
    values = [active_q[z % q]*counts_r[z % r] + counts_q[z % q]*active_r[z % r]
              for z in range(n)]
    tol = arb(2)**-90
    for z, value in enumerate(values):
        assert abs(n*(actual[z]-control[z])-value) < tol
    assert abs(sum(map(square, values)) - (4*n-3*q-3*r+4)) < tol
    best = sum(abs(value) for value in values)/(2*n)
    majority = sum(values[z] for z in range(n) if 2*z.bit_count() > p)/n

    checks = 0
    for offset in sorted({(a*2**i+b*2**j) % n for i in range(p) for j in range(i)
                          for a in (-1, 1) for b in (-1, 1)}):
        if gcd(offset, n) != 1:
            continue
        # Directly transform the centered product for every unit two-bit offset.
        centered = []
        for z, value in enumerate(values):
            y = (z+offset) % n
            main = active_q[z % q]*active_q[y % q]*(r-1)/r
            centered.append(acb(value*values[y] - main))
        bound = 64*n/(arb(r)**(arb(1)/8))
        spectrum = acb.dft(centered)
        assert all(abs(v) < bound for v in spectrum)
        check_centered(q, r, offset, spectrum)
        checks += n
    rows = []
    for a, b in [(1, 0), (2, 3), (n-2, n//2)]:
        grid = [values[(a*z+b) % n] for z in range(n+1)]
        neighbors = [sum(grid[z ^ (1 << i)] for i in range(p)) for z in range(n+1)]
        coefficients = walsh(grid)
        transformed = walsh(neighbors)
        by_degree = [arb(0) for _ in range(p+1)]
        for mask, coeff in enumerate(coefficients):
            degree = mask.bit_count()
            assert abs(transformed[mask]-(p-2*degree)*coeff) < tol
            by_degree[degree] += square(coeff)
        measured = sum(map(square, neighbors))/(n+1)
        weighted = sum((p-2*d)**2*v for d, v in enumerate(by_degree))
        assert abs(measured-weighted) < tol
        pairs = [sum(grid[z]*grid[z ^ (1 << i) ^ (1 << j)] for z in range(n+1))
                 for i in range(p) for j in range(i)]
        explicit = (p*sum(map(square, grid))+2*sum(pairs))/(n+1)
        assert abs(measured-explicit) < tol
        rows.append(dict(a=a, b=b, weighted_energy=decimal(measured),
                         degree_masses=[decimal(v) for v in by_degree]))
    return dict(n=n, all_bits_tv=decimal(best), majority_gap=decimal(abs(majority)),
                centered_frequencies=checks, walsh_checks=len(rows)*(n+1), rows=rows)


def scale():
    lead = json.loads(RANKING.read_bytes())["leaders"][0]
    p = lead["p"]
    assert p == 337223773 and fmpz(p).is_prime()
    # N > 2^(p-1), r > 2^((p-1)/2), q < 2^(p/2).
    base = arb(2)
    ln_bound = p*base.log()
    bit_norm = 3 + 2*ln_bound
    padded_point = 68*base**(-p)
    small_side = 4*(1+ln_bound)*base**(arb(7)*p/16-(p-1)//2)
    large_side = 256*bit_norm*bit_norm*base**(-arb(p-1)/16)
    pair_upper = small_side + large_side + padded_point
    assert pair_upper < base**-21076000
    excess = p*padded_point + p*(p-1)*pair_upper
    assert excess < base**-21075000
    energy = 4*p + excess
    correction = base**(1-p)
    limits = {}
    for degree in (100_000_000, 150_000_000, 159_000_000, 160_000_000,
                   165_000_000, 168_000_000):
        projection = energy.sqrt()/(p-2*degree)
        gap = (1+correction)*projection/2+4*correction
        limits[str(degree)] = int((gap*10**9).ceil().unique_fmpz())
    threshold = (1+correction)*(8/arb(p).sqrt()+energy.sqrt()/(2*p))+4*correction
    threshold_limit = int((threshold*10**9).ceil().unique_fmpz())
    assert threshold_limit < 491_000 and limits["159000000"] < 1_000_000
    return dict(p=p, two_bit_correlation_upper_log2=-21076000,
                units_per_probability=10**9, gap_upper=limits,
                unate_gap_upper=threshold_limit)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the initial calculation")
    ctx.prec = 192
    cases = [check_mersenne(*data) for data in [(4, 3, 5), (9, 7, 73), (11, 23, 89)]]
    moments = [check_fourth_tuples(l) for l in (3, 5, 7, 11, 13, 17, 19, 23)]
    result = dict(benchmark=scale(), moments=moments, cases=cases,
                  tuples=sum(row["tuples"] for row in moments),
                  walsh_checks=sum(row["walsh_checks"] for row in cases),
                  centered_frequencies=sum(row["centered_frequencies"] for row in cases))
    path = HERE / "bit_spectrum.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["benchmark"], result["tuples"], result["walsh_checks"],
          result["centered_frequencies"])
    print(cases[-1]["all_bits_tv"], cases[-1]["majority_gap"])


if __name__ == "__main__":
    main()
