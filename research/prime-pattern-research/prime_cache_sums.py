"""Recover tag counts from two truncated sums, with a grouped success bound."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

from flint import fmpz

from prime_cache_edges import SIZE, actual_points, mean
from prime_cube_compact import CAPS, EPS, density, exceptions, marker_losses, prefix_data, primes_through
from prime_project_arms import polynomial, sign


def certificate():
    primes = primes_through(2**20)
    mu_hi = mean(primes)[1]
    for row in prefix_data(primes):
        pass
    p_hi = density(row)[1]
    ordinary = marker_losses(SIZE, row[0], p_hi)[0]
    poly, scale = polynomial(row, 6)
    adaptive(row, mu_hi, ordinary)
    layouts = ((2, 2), (2, 1, 1), (1, 1, 1, 1))
    for layout in layouts:
        sizes = [j*SIZE//4 for j in layout]
        signs = [sign(poly, sum(v*b for v, b in zip(sizes, bits)))
                 for bits in product((0, 1), repeat=len(sizes))]
        odd = 1-F(sum(signs), len(signs)*scale)
        triples = sum(comb(n, 3) for n in sizes)*(1+EPS)*p_hi**3
        assert (1+6*len(sizes))*23*F("1.415")/2**42 < F(1, 2**31)
        base = odd-triples-ordinary-F(".002002")-F(1, 2**30)
        print("layout, odd, triples, base", layout, float(odd), float(triples), float(base))
        for cap in (28, 29, 30, 32):
            bound = base-SIZE*mu_hi/2**cap
            precision = 2369+cap-1
            assert F(3*2**(2369+cap), 2*8*2**precision)+F(1, 2**100) < F(1, 2)
            assert 32+164585020+1513302+100 < 332192808
            bits = (2*(precision+cap)+cap+1)*len(layout)
            print("cap bits, precision, bytes, floor", cap, precision, (bits+7)//8, float(bound))


def adaptive(row, mu_hi, ordinary):
    coeff = (0, 1, -1, F(3, 4), -1, F(5, 2), -6)
    for z in range(129):
        lower = sum(c*comb(z, j) for j, c in enumerate(coeff))
        payoff = (0, 1, 1, F(3, 4))[z] if z <= 3 else 0
        assert lower <= payoff
    lo, hi = density(row)
    floor = F(0)
    for j, c in enumerate(coeff[1:], 1):
        dep = exceptions(SIZE, j, CAPS)
        if c > 0:
            floor += c*(comb(SIZE, j)-dep)*(1-EPS)*lo**j
        else:
            cost = {2: 0, 4: 1100, 6: 200000}[j]
            floor += c*((1+EPS)*comb(SIZE, j)+cost*dep)*hi**j
    assert 9*23*F("1.415")/2**42 < F(1, 2**32)
    base = floor-ordinary-F(".002002")-F(1, 2**30)
    print("two adaptive summaries, uniform and net", float(floor), float(base))
    for b in (28, 32, 40):
        bits = 2369+b-1
        loss = SIZE*mu_hi/2**b
        assert base-loss > F(1, 2)
        print("adaptive cap, separate bytes, combined bytes, net",
              b, (2*(2*(bits+b)+b+1)+7)//8, (2*(bits+2*b+2)+7)//8, float(base-loss))


def small_supports():
    trials = bad = 0
    for width in (2, 3, 4):
        n = 1 << width
        for z in (1, 2, 3):
            for support in combinations(range(n), z):
                full = 0
                for i in support:
                    full ^= i
                successes = 0
                for mask, constant in product(range(n), (0, 1)):
                    cut = mask if z % 2 else full & -full
                    # Add two copies of the same nuisance label on both reads.
                    entries = support+(mask, mask)
                    chosen = [i for i in entries if (i & cut).bit_count() % 2 != constant]
                    half = 0
                    for i in chosen:
                        half ^= i
                    answer = half if len(chosen) % 2 else half ^ full
                    successes += answer in support
                    bad += (answer ^ full) not in support
                    trials += 1
                assert 4*successes == (3 if z == 3 else 4)*2*n
    assert bad
    print("support and affine-cut trials, wrong branch misses", trials, bad)


def wide_controls():
    r = 2**102+1
    denoms = []
    while len(denoms) < 23:
        if r % 6 == 5 and fmpz(r).is_prime():
            denoms.append(r)
        r += 2
    p = prod(denoms)
    nums = [r//(2048+i) for i, r in enumerate(denoms)]
    m = 64*105
    xbound = 2**2752
    start = (3*xbound//4//m+1)*m+607
    y = xbound//(256*m)
    shifts = [2048*y*b//r for r, b in zip(denoms, nums)]
    tests = 0
    for cap in (28, 32, 40):
        t = 2369+cap-1
        for i in range(23):
            tags = (1 << i, SIZE-1, (17**(i+1)) % SIZE, 0)
            weights = (2**cap-17, 11, 5, 1)
            count = sum(weights)
            total = 0
            for tag, multiplicity in zip(tags, weights):
                label = start+m*sum(s for j, s in enumerate(shifts) if tag >> j & 1)
                assert start <= label < xbound
                # Arithmetic split only. These are not synthetic prime labels.
                left = label//(i+2)
                right = label-left
                total += multiplicity*(((left << t)//xbound)+((right << t)//xbound))
            a = (start << t)//xbound
            integer = (p*(2*(total-count*a)+count)+8*2**t)//(16*2**t)
            exact = [sum(w for tag, w in zip(tags, weights) if tag >> j & 1) for j in range(23)]
            assert integer == sum(v*(p//r)*b for v, r, b in zip(exact, denoms, nums))
            assert [integer*pow((p//r)*b, -1, r) % r for r, b in zip(denoms, nums)] == exact
            tests += 1
    print("wide split count controls", tests)


def decode(total, count, base, bits, denoms, numerators, center=True):
    # The toy displacement scale is X. For 8X divide the statistic by 8.
    p = prod(denoms)
    numerator = p*(2*(total-count*base)+int(center)*count)
    value = (numerator+2**bits) >> (bits+1)
    return [value*pow((p//r)*b, -1, r) % r for r, b in zip(denoms, numerators)]


def checks():
    denoms = (7, 11, 13)
    p = prod(denoms)
    tags = list(product((0, 1), repeat=3))
    layout = ((0, 1, 2, 3), (4, 5), (6, 7))
    cases = blocks = records = multi = wrapped = 0
    low_error = omit = mixed = singleton = wrong_round = split = 0
    for k in (12, 13, 14):
        xbound = 2**(2*k)
        m = 192
        c = 4
        y = xbound//(m*c)
        for nums in ((1, 1, 1), (1, 2, 2)):
            shifts = [c*y*b//r for r, b in zip(denoms, nums)]
            remainders = [xbound*(p//r)*b-p*m*shift
                          for r, b, shift in zip(denoms, nums, shifts)]
            assert all(0 < u < 2*p*m for u in remainders)
            for offset in range(10):
                base = (xbound//2//m+offset)*m+31
                labels = [base+m*sum(e*s for e, s in zip(tag, shifts)) for tag in tags]
                assert max(labels) < xbound
                edges = actual_points(labels)
                counts = [sum(j == i for j, _, _ in edges) for i in range(8)]
                # A local color can split two representations of the same label.
                for i, n in enumerate(counts):
                    if n and n % 2 == 0:
                        colors = [(4*x*x % 64)//32 for j, x, _ in edges if j == i]
                        split += sum(colors) % 2
                        assert colors == [((base-3*y0*y0) % 64)//32
                                          for j, _, y0 in edges if j == i]
                for block in layout:
                    entries = [(j, x, y0) for j, x, y0 in edges if j in block]
                    n = len(entries)
                    true = [sum(tags[j][bit] for j, _, _ in entries) for bit in range(3)]
                    t = 17
                    def terms(bits):
                        left = sum((4*x*x << bits)//xbound for _, x, _ in entries)
                        right = sum((3*v*v << bits)//xbound for _, _, v in reversed(entries))
                        return left+right, (base << bits)//xbound
                    total, a = terms(t)
                    got = decode(total, n, a, t, denoms, nums)
                    if max(true) >= min(denoms) or 6*p*n >= 2**t or 4*n*sum(remainders) >= xbound:
                        wrapped += 1
                        continue
                    assert got == true
                    tag = tuple(v % 2 for v in got)
                    marked = [i for i in block if counts[i] % 2]
                    assert n % 2 == len(marked) % 2
                    assert tag == tuple(sum(tags[j][b] for j in marked) % 2 for b in range(3))
                    if len(marked) == 1:
                        assert tag == tags[marked[0]]
                        singleton += 1
                    multi += len(marked) > 1
                    mixed += len(marked) == 3 and tag not in [tags[i] for i in marked]
                    small, s = terms(9)
                    low_error += decode(small, n, s, 9, denoms, nums) != true
                    omit += decode(total, n, 0, t, denoms, nums) != true
                    floor_value = p*(total-n*a)//(1 << t)
                    wrong_round += any((floor_value-(p//r)*b*v) % r
                                       for r, b, v in zip(denoms, nums, true))
                    blocks += 1
                    records += n
                cases += 1
    assert all((low_error, omit, wrong_round, multi, mixed, singleton, split))
    print("draws, blocks, records, outside sufficient range", cases, blocks, records, wrapped)
    print("singletons, multiple, wrong triple, low precision, omitted baseline, floor, split",
          singleton, multi, mixed, low_error, omit, wrong_round, split)


if __name__ == "__main__":
    certificate()
    checks()
    small_supports()
    wide_controls()

