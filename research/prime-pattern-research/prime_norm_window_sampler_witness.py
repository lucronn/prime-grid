"""One noisy root sign: fourth moments, dyadic comparison factors and the cap."""

from bisect import bisect_left, bisect_right
from collections import Counter
from itertools import combinations, product

from flint import arb, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_bulk import LEVEL_BITS, energy_bound
from prime_norm_window_sampler_triangle import price


def characters(bits):
    """Bitmask of the linear and squarefree quadratic monomials at each slot."""
    terms = [1 << j for j in range(bits)]
    terms += [a | b for a, b in combinations(terms, 2)]
    return [sum(1 << j for j, mask in enumerate(terms) if i & mask == mask)
            for i in range(2**bits)]


def independent(labels):
    # A relation on at most four distinct characters splits into two subsets
    # of size at most two with equal sum over F_2.
    sums = [0, *labels]
    sums.extend(x ^ y for x, y in combinations(labels, 2))
    return len(sums) == len(set(sums))


def check_masks():
    checks = 0
    for bits in range(2, 6):
        left = characters(bits)
        variables = bits*(bits+1)//2
        right = [x << variables for x in left]
        for target in left[1:]:
            merged = [x ^ target for x in left+right[1:] if x != target]
            assert independent(merged)
            assert not independent(merged+[right[0] ^ target])
            checks += 1
        linear = [x ^ 1 for x in range(2**bits) if x != 1]
        assert not independent(linear)
    print('relative character checks', checks)


def check_tails():
    """Exhaust both blocks' real masks, with ties and both margins included."""
    stats = Counter()
    labels = characters(2)
    signs = [tuple((-1)**((seed & x).bit_count()) for x in labels) for seed in range(8)]
    unit = 256
    margin = 2
    cutoff = 2*unit-margin
    for a, b, c in product((-256, -1, 0, 1, 256), repeat=3):
        left = a, unit, b, c
        right = c, a, -b, a+b
        for q in range(-2, 3):
            # h = q/2. Both local zero slots carry the constant character.
            weights = [2*a+q*c, 2*b, 2*c, *(q*x for x in right[1:])]
            variance = sum(w*w for w in weights)
            residuals = []
            mistakes = ambiguous = 0
            for s, t in product(signs, repeat=2):
                x = sum(v*r for v, r in zip(left, s))
                y = sum(v*r for v, r in zip(right, t))
                z = 2*x+q*y
                residuals.append(s[1]*z-2*unit)
                ambiguous += int(abs(z) <= margin)
                stats['margin ties'] += int(abs(z) == margin)
                stats['zero ties'] += int(not z)
                # Deliberately poor response. Only errors strictly outside the
                # margin can be charged against the sign oracle.
                answer = 1 if y >= 0 else -1
                mistakes += int(answer*z < -margin)
                assert s[1]*answer >= 1-2*int(s[1]*z <= margin)-2*int(answer*z < -margin)
            count = len(residuals)
            assert not sum(residuals) and not sum(x**3 for x in residuals)
            assert sum(x*x for x in residuals) == count*variance
            assert sum(x**4 for x in residuals) == count*(3*variance**2-2*sum(w**4 for w in weights))
            tail = sum(x <= -cutoff for x in residuals)
            if variance < cutoff**2:
                assert tail*(cutoff**4+3*variance**2) <= count*2*variance**2
                stats['quartic'] += 1
            assert 3*(tail*cutoff**2)**2 <= (count*variance)**2
            stats['profiles'] += 1
            stats['mask pairs'] += count
            stats['ambiguous'] += ambiguous
            stats['outside mistakes'] += mistakes
    assert all(stats[k] for k in ('margin ties', 'zero ties', 'outside mistakes', 'quartic'))
    print('noisy tails', dict(stats))


def prefix_nodes(size, stop):
    """Heap indices of the disjoint dyadic intervals in [0, stop)."""
    if stop == size:
        return {1}
    node = size+stop
    result = set()
    while node > 1:
        if node & 1:
            result.add(node-1)
        node //= 2
    return result


def comparison_factors(rows, columns, strict):
    """One dyadic factorization per branch, allowing equal columns."""
    size = len(columns)
    order = sorted(range(size), key=columns.__getitem__)
    sorted_values = [columns[i] for i in order]
    stops = [(bisect_left if strict else bisect_right)(sorted_values, row) for row in rows]
    branches = []
    for take in (False, True):
        row_sets = [prefix_nodes(size, k if take else size-k) for k in stops]
        paths = [set() for _ in columns]
        for position, index in enumerate(order if take else reversed(order)):
            node = size+position
            while node:
                paths[index].add(node)
                node //= 2
        assert max(map(len, row_sets+paths)) <= size.bit_length()
        branches.append((row_sets, paths))
    return branches


def check_comparisons():
    stats = Counter()
    size = 32
    for stop in range(size+1):
        nodes = prefix_nodes(size, stop)
        for b in range(size):
            path = {(size+b) >> d for d in range(size.bit_length())}
            assert len(nodes & path) == int(b < stop)
            stats['prefix entries'] += 1
    # A four-step adaptive protocol with private row output. Each node sorts
    # differently and the tree uses both tie conventions.
    tree = {}
    for node in range(1, 16):
        rows = [(node*i+2) % 11-1 for i in range(size)]
        columns = [(node+i*i+node*i) % 9 for i in range(size)]
        strict = bool(node & 1)
        tree[node] = rows, columns, strict, comparison_factors(rows, columns, strict)
    for a, b in product(range(size), repeat=2):
        outcome = 1
        for _ in range(4):
            rows, cols, strict, _ = tree[outcome]
            take = cols[b] < rows[a] if strict else cols[b] <= rows[a]
            stats['ties'] += int(cols[b] == rows[a])
            outcome = 2*outcome+take
        value = total = 0
        for path in product((0, 1), repeat=4):
            node = weight = 1
            for take in path:
                row_sets, column_sets = tree[node][-1][take]
                weight *= len(row_sets[a] & column_sets[b])
                node = 2*node+take
            value += weight*(-1)**(a+node)
            total += weight
            stats['leaf products'] += 1
        assert total == 1 and value == (-1)**(a+outcome)
    assert stats['ties']
    print('dyadic controls', dict(stats))


def physical():
    two = arb(2)
    level = LEVEL_BITS
    width = 2**19
    count = 32*width
    eta = two**-8
    energy = energy_bound(level)
    lower_v = arb('.04')
    upper_v = arb('.041')
    denominator = upper_v+(count-1+4*(width-1))*energy
    cap = 2*denominator/lower_v
    assert 14 < cap < 15 and price(4, 32, 19, level, 8) > arb('.59309')
    mean_other = (count-1)*energy/lower_v
    pair = (2*width-1)*energy/lower_v
    alias = 2*energy/lower_v
    penalty = 2/(arb(3).sqrt()*(1-eta)**2)
    lower = 1-(mean_other-pair)/13-penalty*(pair+alias)
    assert lower > arb('.192646')
    rho_lo = prime_density(upper_v)
    rho_hi = 1/(lower_v*(H-34)*two.log())+two**-180

    # Dyadic large-sieve bands from selector_sieve.md.
    side_bits = 109_500_000
    omit = 8192
    limit = 50_000_000
    last = 3-side_bits+(1+two/omit)*(2*limit)
    assert last+27 < -omit-2 and 2*limit < 2**27
    log_x = omit*two.log()
    constant = arb('1.782')*(log_x+1/(2*log_x))/(limit*two.log())
    assert (2*(side_bits+1))**270 < 2**7560
    beta = constant*(1+3*(width-1)*two**(7560-omit))
    cost = ((width-1)*rho_hi*beta).sqrt()
    gap = ((width-1)*rho_lo*lower-cost)/2
    assert beta < arb('.000291963') and cost < arb('.004077')
    assert gap > arb('.003310')
    print('mean other, pair, alias, penalty, witness',
          *map(float, (mean_other, pair, alias, penalty, lower)))
    print('Bessel cost, restricted response, disagreement', *map(float, (beta, cost, gap)))


if __name__ == '__main__':
    check_masks()
    check_tails()
    check_comparisons()
    with ctx.workprec(200):
        physical()
