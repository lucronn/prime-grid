"""Clipped Gaussian sections, arbitrary rank masks and coarse collision accounting."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import factorial, gcd, prod

from gfn_theta_line_circle_fold import phase, valuation
from gfn_theta_line_circle_section import root, shared


def mesh_permutations():
    cases = points = 0
    for r, h in product((4, 5, 6), (1, 2, 3)):
        d = 1 << r
        key = d >> h
        period = 16*d*d
        for c in (-4, -3, -1, 1, 2, 3, 4):
            offset = c*key
            spacing = 16*gcd(offset, d*d)
            modulus = period//spacing
            values = set()
            for b in range(modulus):
                difference = root(1-16*(b+offset)**2, 2*r+5)-root(1-16*b*b, 2*r+5)
                assert difference % spacing == 0
                values.add(difference//spacing % modulus)
            assert len(values) == modulus
            points += modulus
            cases += 1
    print("Displacement permutations, residues", cases, points)


def rank_pairs():
    corrections = translated = clips = 0
    for r, h, i, j in product((6, 7, 20, 26), (1, 2, 3), range(8), range(8)):
        if i == j:
            continue
        k, other = 1+3*i, 1+3*j
        common = gcd(k, other)
        u, v = other//common, k//common
        delta = u-v
        power = delta & -delta
        d = 1 << r
        period = 16*d*d
        bound = 8*d
        for b, c in ((-9, 1), (5, -3), (17, 2), (11, 0)):
            offset = c*(d >> h)
            first = root(1-16*b*b, 2*r+5)
            second = root(1-16*(b+offset)**2, 2*r+5)
            tau = (u*first-v*second+period//2) % period-period//2
            if r >= 20:
                inverse = pow(delta//power, -1, period)
                y = (b-v*(offset//power)*inverse) % period
                center = root(1-16*y*y, 2*r+5)
                adjustment = 8*u*v*(offset**2//power)*inverse*pow(center, -3, period)
                assert (delta*center+adjustment-tau) % period == 0
                corrections += (delta*center-tau) % period != 0
                translated += 1
                continue
            # Only the support and maximum width enter the coarse collision bound.
            step = 16*d
            mesh = 2*step*(common & -common)
            hits = 0
            for odd in range(1, period//step, 2):
                x = (first+step*odd*k+bound) % period-bound
                y = (second+step*odd*other+bound) % period-bound
                hits += x < bound and y < bound
            assert not hits or abs(tau) < (u+v)*bound
            assert hits*2*step*max(u, v) <= 2*bound+mesh*max(u, v)
            clips += 1
    assert corrections
    print("Coarse translations, missing-correction errors, torus clips",
          translated, corrections, clips)


def odd_checks():
    tables = wrong = twists = 0
    for q in (3, 5, 7, 9, 15, 25, 27, 35, 45, 63, 105, 125, 175):
        expected = q
        for p in (3, 5, 7):
            if q % p == 0:
                expected = expected//p*(p-1 if p % 4 == 1 else p+1)
        actual = Counter((x*x+16*b*b) % q for x in range(q) for b in range(q))
        for residue in range(q):
            if gcd(residue, q) == 1:
                assert actual[residue] == expected and expected**4 >= q**3
                tables += 1
            else:
                wrong += actual[residue] != expected
    assert wrong
    for bits, step, a, z in product((160, 192), (-7, 3, 15), (1, -3), (2, 4, -10)):
        modulus = 1 << bits
        inv = pow(step, -1, modulus)
        t = (z*inv+3*(modulus//32)) % modulus
        assert valuation(t) == valuation(z)
        jump = 1 << ((3*bits+15)//16)
        row = [phase(bits, 17, a, t+inv*jump*j)[0] for j in range(7)]
        for _ in range(5):
            row = [(y-x) % modulus for x, y in zip(row, row[1:])]
        assert row[0] == row[1] and valuation(row[0]) == 5*valuation(jump)+valuation(z)+3
        twists += 1
    print("Unit norms, nonunit discrepancies, odd-step phase checks", tables, wrong, twists)


def clipped_points(r):
    d = 1 << r
    bound = 8*d
    modulus = 32*d*d
    factor = 5 << (r+5)
    first = 1 if factor % 3 == 1 else 5
    starts = [factor*(first+6*j) for j in range(d//2)]
    wanted = {1+start*(1+3*i) % modulus for start in starts for i in range(8)}
    locations = defaultdict(list)
    for x in range(1-bound, bound, 4):
        square = x*x
        for b in range(1, bound//4+1):
            residue = (square+16*b*b) % modulus
            if residue in wanted:
                locations[residue].append((x, b))
    for start in starts:
        points = [(x, b, i) for i in range(8)
                  for x, b in locations[(1+start*(1+3*i)) % modulus]]
        if start in (starts[0], starts[-1]):
            assert set(points) == shared(start, 8, bound, r, 2*r+5)
        yield start, points


def hierarchy():
    masks = [tuple(i for i in range(8) if (s & i).bit_count() % 2 == side)
             for s, side in product((1, 2, 4, 7), (0, 1))]
    tests = selected = false_claims = fixed_loss = 0
    for r in (6, 7, 8):
        total = worst = nonempty = 0
        for start, points in clipped_points(r):
            total += len(points)
            key = 1 << (r-3)
            rows = Counter(min(b % key, -b % key) for _, b, _ in points)
            pairs = sum(v*(v-1) for v in rows.values())
            fixed_loss += rows[0]+rows[key//2]
            by_rank = Counter((min(b % key, -b % key), i) for _, b, i in points)
            partial = sum(v*(v-1) for v in by_rank.values())
            variants = {}
            for i, q in product(range(8), (1, 3, 5)):
                variants[i, q] = [b for x, b, rank in points if i == rank
                                  and (x*x+16*b*b-1-start*(1+3*i)) % q == 0]
            minimum = len(points)
            for mask in masks + list(combinations(range(8), 2)):
                choices = ((1,)*4,) if len(mask) == 4 else product((1, 3, 5), repeat=2)
                for qs in choices:
                    values = [b for i, q in zip(mask, qs) for b in variants[i, q]]
                    coarse = Counter(min(b % key, -b % key) for b in values)
                    single = sum(v == 1 for v in coarse.values())
                    assert single >= len(values)-pairs
                    false_claims += single < len(values)-partial
                    if all(q == 1 for q in qs):
                        minimum = min(minimum, single)
                    tests += 1
                    selected += len(values)
            worst += minimum
            nonempty += minimum > 0
            # Every isolated full-panel record remains isolated for any mask and refinement.
            for _, b, _ in points:
                if rows[min(b % key, -b % key)] == 1:
                    for h in (0, 1, 2):
                        finer = 1 << (r-h)
                        assert sum((c-b) % finer == 0 or (c+b) % finer == 0
                                   for _, c, _ in points) == 1
        print("Width, reports, sum of adaptive minima, positive minima", r, total, worst, nonempty)
    assert false_claims and fixed_loss
    print("Masked panels, selected records, ignoring cross ranks, dropped endpoints",
          tests, selected, false_claims, fixed_loss)


def adaptive_word(points, d, mask):
    """Lower charge for either arm using the costs of both arms."""
    pivot = mask & -mask
    rows = [defaultdict(list), defaultdict(list)]
    for _, b, i in points:
        key = min(b % d, -b % d)
        if 0 < key < d//2:
            rows[(i & mask).bit_count() % 2][key].append(i & ~pivot)

    costs = []
    zero = duplicates = 0
    for arm in rows:
        count = extra = pairs = words = 0
        for addresses in arm.values():
            value = 0
            for address in addresses:
                value ^= address
            words += bool(value)
            count += len(addresses)
            pairs += len(addresses)*(len(addresses)-1)//2
            extra += addresses.count(0)
            zero += addresses == [0]
            if len(addresses) == 2 and not value:
                assert addresses[0] == addresses[1]
                duplicates += 1
            extra += sum(m*(m-1)//2 for m in Counter(addresses).values())
        costs.append((count, words, pairs+extra))
    assert min(c[1] for c in costs) >= min(c[0] for c in costs)-sum(c[2] for c in costs)

    for bit in (1, 2, 4):
        if bit == pivot:
            continue
        lane = []
        for arm in rows:
            sizes = [sum(bool(a & bit) for a in addresses) for addresses in arm.values()]
            lane.append((sum(sizes), sizes.count(1), sum(v*(v-1) for v in sizes)))
        assert min(c[1] for c in lane) >= min(c[0] for c in lane)-sum(c[2] for c in lane)
    return zero, duplicates


def word_checks():
    tests = zero = duplicates = 0
    for r in (6, 7):
        for _, points in clipped_points(r):
            for mask in (1, 2, 4, 7):
                a, b = adaptive_word(points, 1 << r, mask)
                zero += a
                duplicates += b
                tests += 1
    # Force collisions at a single address, including nonzero words.
    a, b = adaptive_word([(1, 2, 2), (1, 18, 2), (1, 1, 0)], 16, 1)
    assert a == b == 1 and zero
    print("Adaptive words, lanes, zero singletons, identical pairs", tests, 2*tests, zero, duplicates)


def physical():
    width, s, r0 = 166096418, 112000000, 110730952
    assert 4**81*factorial(81) > 2**512
    assert 4**81*factorial(80) > prod(4*j+1 for j in range(1, 81))
    for g, h, odd_bits in [(g, h, 0) for g in range(25) for h in range(61)]+[(448, 624, 512)]:
        r = r0+g
        reports = 23+2*width-5-2*r
        assert reports == r-2-3*g
        assert r+h+1 <= s and 2*r+4-s-171700000 < -62000000
        assert 3*(r-h-24) > 2*r+4 and r+h < width-2
        assert 2*h+25 <= 1300
        assert 2*h+55+25+3*g <= 2700
        assert 25+3*g+2*odd_bits < 2700
        assert 2*r+1 < 2**28 and 3*(2*r+1) >= 4*width
        if (g, h) in ((24, 36), (448, 624)):
            density_bits = odd_bits+2 if odd_bits else 0
            risk_bits = (r-h)-reports-5-4-density_bits
            assert risk_bits == (29 if g == 24 else 199)
            print("Extra precision, merged bits, singleton exponent, risk bits",
                  g, h, reports-density_bits-3, risk_bits)


if __name__ == "__main__":
    mesh_permutations()
    rank_pairs()
    odd_checks()
    hierarchy()
    word_checks()
    physical()
