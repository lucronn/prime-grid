"""One cyclic coefficient for all real bins of the Gaussian screen."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb, gcd, isqrt, prod

from prime_norm_window_turns import WIDTHS, axis, binary_rank, coarse_clip, positive
from structure import primes_through
from theta_decode import Field


def updates(index, size):
    node = index+1
    while node <= size:
        yield node
        node += node & -node


def prefix(stop):
    while stop:
        yield stop
        stop &= stop-1


def interval(start, stop):
    if stop <= start:
        return set()
    return set(prefix(stop)) ^ set(prefix(start))


def first_nodes(square, low, n):
    width = 4*low*(4*n-1)
    index = 8*n*n*square//width
    return updates(index, 2*n)


def partner_nodes(square, low, n):
    unit = 16*n*low
    width = 4*low*(4*n-1)
    pos = 8*n*n*square
    start = max(0, (n*unit-pos)//width)
    stop = min(2*n, 1+((2*n-1)*unit + 2*low-pos)//width)
    return interval(start, stop)


def shifts(n, guards, binary=False):
    """For q in the word, 8 times its shift is one modulo q."""
    modulus = prod(guards)
    basis = []
    for q in guards:
        cofactor = modulus//q
        basis.append(cofactor*pow(8*cofactor, -1, q))
    if binary:
        assert 2**len(guards) >= 2*n
        return [0] + [sum(value for j, value in enumerate(basis) if word >> j & 1)
                      % modulus for word in range(2*n)]
    words = combinations(basis, len(guards)//2)
    assert comb(len(guards), len(guards)//2) >= 2*n
    return [0] + [sum(next(words)) % modulus for _ in range(2*n)]


def make_side(low, anchor, step, field, side, offsets, mask, stats, partners=()):
    n = field.order
    terms = []
    for square in axis(4*low, side):
        if gcd(square, mask) != 1:
            stats["removed"] += 1
            continue
        if any((2*anchor-square) % q not in squares for q, squares in partners):
            stats["partner rejects"] += 1
            continue
        if side == 1:
            nodes = first_nodes(square, low, n)
            tag = field.power(2, (square-2*anchor)//(2*step))
            sign = 1
        else:
            nodes = partner_nodes(square, low, n)
            tag = field.power(2, -(-square//(2*step)))
            sign = -1
        for node in nodes:
            terms.append(((square-side)//16 + sign*offsets[node], tag, node, square))
    stats["terms"] += len(terms)
    return terms


def projected(start, spacing, field, first, second, stats, check):
    target = (2*start-10)//16
    period = spacing//8
    lookup = defaultdict(list)
    for power, tag, node, square in second:
        lookup[power % period].append((tag, node, square))
    flag = tag = 0
    for power, value, node, x in first:
        for other, partner, y in lookup.get((target-power) % period, ()):
            if check:
                assert node == partner and (x+y-2*start) % (2*spacing) == 0
                stats["summands"] += 1
            elif node != partner:
                stats["off diagonal"] += 1
            flag ^= 1
            tag ^= field.mul(value, other)
    return flag, tag


def miniature():
    stats = Counter()
    guards = [3, 11, 19, 43]
    mask = prod(guards)
    step = 8*mask
    anchor = 4*mask+1
    field = Field(2)
    n = field.order
    offsets = shifts(n, guards)
    # Relax one of the four vanishing tests while retaining the same spacing.
    for delta in (49, 73, 97, 121):
        spacing = step*delta
        low = n*spacing
        inputs = {}
        for sieve in (mask, mask//11, mask//19, mask//43, 1):
            inputs[sieve] = [make_side(low, anchor, step, field, side, offsets, sieve, stats)
                             for side in (1, 9)]
        for a in range(delta//(8*n)):
            start = low+anchor+a*step
            raw = (start-anchor)//step
            flag = tag = 0
            for j in range(n):
                if positive(start+j*spacing, 4) % 2:
                    flag ^= 1
                    tag ^= field.power(2, raw+j)
                stats["positions"] += 1
            for sieve, tapes in inputs.items():
                result = projected(start, spacing, field, *tapes, stats, sieve == mask)
                if sieve == mask:
                    assert result == (flag, tag)
                elif sieve == 1:
                    stats["no sieve errors"] += result != (flag, tag)
                else:
                    stats["one missing errors"] += result != (flag, tag)
            stats["rows"] += 1
    print("CRT", dict(stats))
    assert stats["one missing errors"] and stats["no sieve errors"]


def binary_products():
    stats = Counter()
    for degree in (2, 3):
        field = Field(degree)
        n = field.order
        guards = [3, 11, 19, 43][:degree+1]
        mask = prod(guards)
        step = 8*mask
        anchor = 4*mask+1
        offsets = shifts(n, guards, binary=True)
        partners = [(q, {i*i % q for i in range(q)}) for q in guards]
        for delta in (8*n+1, 16*n+1, 24*n+1):
            spacing = step*delta
            low = n*spacing
            for filtered in (True, False):
                tests = partners if filtered else ()
                first, second = [make_side(low, anchor, step, field, side, offsets,
                                           mask, stats, tests) for side in (1, 9)]
                for a in range(delta//(8*n)):
                    start = low+anchor+a*step
                    raw = (start-anchor)//step
                    tag = flag = 0
                    for j in range(n):
                        if positive(start+j*spacing, 4) % 2:
                            flag ^= 1
                            tag ^= field.power(2, raw+j)
                    result = projected(start, spacing, field, first, second, stats, filtered)
                    if filtered:
                        assert result == (flag, tag)
                        stats["slots"] += n
                        stats["rows"] += 1
                    else:
                        stats["unit only errors"] += result != (flag, tag)
    assert stats["unit only errors"]
    print("binary shifts", dict(stats))


def local_counts():
    checks = 0
    for q in primes_through(313)[2:]:
        squares = {i*i % q for i in range(q)}
        for target in range(1, q):
            count = sum((target-i*i) % q in squares for i in range(q))
            assert 2*count == q-(-1)**(q//2)+2*(target in squares)
            assert 2*count >= q-1
            checks += 1
    print("local partner counts", checks)


def boundary_test():
    stats = Counter()
    for n in (3, 7, 15, 31):
        unit = 32*n
        width = unit-8
        low = n*unit//2
        for t in range(4*n):
            for error in range(5):
                total = t*unit+error
                for i in range(2*n+1):
                    for offset in (0, 1, width-1):
                        x = i*width+offset
                        if x > total:
                            continue
                        y = total-x
                        hits = set(first_nodes(x, low, n)) & partner_nodes(y, low, n)
                        assert len(hits) % 2 == coarse_clip(x, y, n, low) == (n <= t < 2*n)
                        stats["doubled"] += len(hits) == 2
                        stats["lower"] += t < n
                        stats["upper"] += t >= 2*n
                        stats["pairs"] += 1
    assert stats["doubled"] > 0
    print("boundary", dict(stats))


def lower_bound(n):
    """Charge both off-diagonal rectangles of every interleaved cut."""
    total = 0
    for level in range(n.bit_length()):
        h = 2**level
        total += 2*n-h
    return (2*(total+4*n)+2)//3


def nonzeros(n):
    """Count incidences on the reachable matrix, including the low cut."""
    left = [set(updates(i, 2*n)) for i in range(2*n)]
    right = [interval(max(0, k+1-n), k+1) for k in range(2*n)]
    count = sum(map(len, left))+sum(map(len, right))
    assert count == incidence_count(n)
    for i, row in enumerate(left):
        for k, col in enumerate(right):
            assert len(row & col) % 2 == (i <= k < i+n)
    bound = 0
    branches = Counter()
    for level in range(n.bit_length()):
        h = 2**level
        for residue in range(h):
            positions = range(residue, 2*n, h)
            for side in (0, 1):
                indices = positions[side::2]
                partners = positions[1-side::2]
                rows = [sum((len(left[i] & right[k]) % 2) << j
                            for j, k in enumerate(partners)) for i in indices]
                rank = binary_rank(rows)
                assert rank == (len(positions)-side)//2
                used = set().union(*(left[i] for i in indices))
                used &= set().union(*(right[k] for k in partners))
                assert len(used) >= rank
                branches.update(used)
                bound += rank
    degree = Counter(node for row in left+right for node in row)
    assert all(2*branches[node] <= 3*weight-4 for node, weight in degree.items())
    assert (2*(bound+4*n)+2)//3 == lower_bound(n) <= count
    return lower_bound(n), count


def incidence_count(n):
    d = n.bit_length()
    return (5*d+4)*2**(d-1)-d-2


def collisions():
    """Multiple wraps and arbitrary lifts, compared with a square-difference tally."""
    stats = Counter()
    guards = [3, 11, 19, 43]
    mask = prod(guards)
    offsets = shifts(3, guards)
    for period in (mask, 3*mask, 7*mask):
        for side in (1, 9):
            low = 24*period
            field = Field(2)
            lifts = [value + (node**2 + 2*node)*mask for node, value in enumerate(offsets)]
            lists = make_side(low, 4*mask+1, 8*mask, field, side, lifts, mask, stats)
            index = defaultdict(list)
            for power, tag, node, square in lists:
                index[power % period].append((node, square, tag))
            differences = Counter()
            for entries in index.values():
                stats["singleton"] += len(entries) == 1
                for (i, x, _), (j, y, _) in combinations(entries, 2):
                    assert x != y
                    if x < y:
                        i, j, x, y = j, i, y, x
                    delta = x-y
                    correction = 16*(lifts[i]-lifts[j])*(1 if side == 1 else -1)
                    assert (delta+correction) % (16*period) == 0
                    differences[i, j, delta] += 1
                    stats["same node"] += i == j
                    stats["other node"] += i != j
            assert len(differences) <= 36*6
    assert stats["same node"] and stats["other node"]
    print("collisions", dict(stats))


def probes():
    """Best single-address match per low-bit message and the full-anchor limit."""
    stats = Counter()
    guards = (3, 11, 19)
    modulus = 3*prod(guards)
    anchor = 4*modulus+1
    step = 8*modulus
    offsets = shifts(3, guards, binary=True)
    partners = [(q, {i*i % q for i in range(q)}) for q in guards]
    for delta in (73, 157, 313, 487):
        low = 3*step*delta
        period = modulus*delta
        target = (2*(low+anchor)-10)//16
        left, right = [make_side(low, anchor, step, Field(2), side, offsets,
                                 prod(guards), stats, partners) for side in (1, 9)]
        points = {power % period for power, *_ in right}
        buckets = Counter(v % modulus for v in points)
        maximum = max(buckets.values())
        # Up to 4 roots modulo 16, 2 modulo 9, 2 each modulo 11 and 19.
        root_limit = isqrt(4*low-1)
        assert maximum <= 6*32*((root_limit+2*step-1)//(2*step))
        masks = set()
        union = 0
        for u in {power % period for power, *_ in left}:
            mask = sum(1 << a for a in range(delta)
                       if (target+a*modulus-u) % period in points)
            assert mask.bit_count() == buckets[(target-u) % modulus]
            union |= mask
            masks.add(mask)
        for bits in range(4):
            classes = [sum(1 << a for a in range(k, delta, 2**bits))
                       for k in range(2**bits)]
            best = sum(max((mask & cell).bit_count() for mask in masks) for cell in classes)
            assert best <= min(2**bits*maximum, union.bit_count())
            stats["hits with "+str(bits)+" bits"] += best
        stats["full anchor"] += union.bit_count()
        stats["anchors"] += delta
        # Double the interval, still counting distinct addresses in the bucket.
        v = max(buckets, key=buckets.get)
        repeated = sum((v+a*modulus) % period in points for a in range(2*delta))
        assert repeated == 2*maximum > maximum
        stats["repeats"] += 1
    assert stats["full anchor"] > stats["hits with 3 bits"]
    bucket_bits = 166_096_420-158_730_941+1+2_063_687+3+23
    assert bucket_bits == 9_429_193
    assert bucket_bits+67+162_570_600-172_000_000 == -140
    print("probes", dict(stats))


def sizes():
    print("incidences", [(n, *nonzeros(n)) for n in (3, 7, 15, 31, 63, 127)])
    guards = [q for q in primes_through(1000) if q % 8 == 3][:26]
    assert len(guards) == 26 and comb(26, 13) > 2*max(WIDTHS)
    assert comb(25, 12) < 2*max(WIDTHS)
    modulus = prod(guards)
    assert 2*sum(1_000_000//q+1 for q in guards[1:]) < 1_000_000
    print("guard primes", guards, "product bits", modulus.bit_length())
    for n in WIDTHS[:2]:
        d = n.bit_length()
        print("width", n, "incidences >=", lower_bound(n),
              "actual", incidence_count(n), "max copies", d+1, 2*d)


if __name__ == "__main__":
    sizes()
    boundary_test()
    miniature()
    binary_products()
    local_counts()
    collisions()
    probes()
