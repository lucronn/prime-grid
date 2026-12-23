"""Folded child queries by signed normalized class, without full target rows."""

from collections import Counter
from math import isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_nineform import residue_rows
from quadratic_line_radius_strip_singular_grid_quartet import BASES, TAGS, heights, source_map, tag
from quadratic_line_radius_strip_singular_grid_transfer import translate
from quadratic_line_radius_strip_singular_grid_transfer_pair import R, trace


def channels(row, k):
    # The k shift is a multiple of four, preserving the translation from
    # J to physical sign. Select the normalized cubic character exponent.
    return [row[3*j+(phase-k//2) % 3] for j in range(2) for phase in range(3)]


def fold(word, width, size):
    while width > size:
        width //= 2
        word = (word >> width) ^ (word & ((1 << width)-1))
    return word


def controls(width):
    jump = width//4
    mask = (1 << width)-1
    rows = residue_rows(2*width, 2*width+4+jump)
    stats = Counter()
    last = {}
    for k in range(width, 2*width+5):
        early = channels(rows[k], k)
        late = channels(rows[k+jump], k+jump)
        for a, b in zip(early, late):
            # Pascal order R+j = high child followed by order j.
            assert translate(a, 2*width) >> width == translate(a >> width, width)
            stats["Pascal"] += 1
            if k > width:
                assert (a ^ b) & mask == (a ^ b) >> width
        for h in range(width.bit_length()-1):
            size = 1 << h
            threshold = width+size
            for unsigned in (False, True):
                left, right = early, late
                if unsigned:
                    left = [x ^ y for x, y in zip(early[:3], early[3:])]
                    right = [x ^ y for x, y in zip(late[:3], late[3:])]
                for a, b in zip(left, right):
                    difference = (a >> width) ^ (b & mask)
                    folded = fold(difference, width, size)
                    if k < threshold+int(not unsigned):
                        if folded:
                            last[size, unsigned] = k
                            stats["early failures"] += 1
                        continue
                    assert not folded
                    assert not fold((a & mask) ^ (b >> width), width, size)
                    stats["unsigned" if unsigned else "signed"] += 2*size
                    stats["individual failures"] += difference.bit_count()
                    same = fold((a ^ b) & mask, width, size)
                    stats["no-swap failures"] += same.bit_count()
    assert stats["early failures"] and stats["individual failures"] and stats["no-swap failures"]
    print("Width, checks", width, dict(stats))
    print("Last signed and unsigned failures",
          [(b, last.get((b, False)), last.get((b, True)))
           for b in (1 << j for j in range(width.bit_length()-1))])


def sparsity(width):
    subspace = [0]
    for j in range(width):
        row = sum(1 << i for i in range(width) if i & j == j)
        added = [v ^ row for v in subspace]
        subspace.extend(added)
        if j == 0:
            minimum = width
        minimum = min(minimum, min(v.bit_count() for v in added))
        assert minimum == width >> ((j+1).bit_length()-1)
    print("Sparsity, width, nonzero masks", width, len(subspace)-1)


def small_seeds(d, size):
    modulus = 8*size
    center = 1 << (d+2)
    last = isqrt(center-1)
    positions = []
    count = 0
    for start in (1, modulus//2-1):
        for w in range(start, last+1, modulus//2):
            if not w % 3:
                continue
            count += 1
            assert w*w % modulus == 1
            label = center-w*w
            factors = fmpz(label).factor()
            assert prod(int(p)**e for p, e in factors) == label
            if prod(e+1 for p, e in factors) % 4 == 2:
                assert all(p.is_prime() for p, e in factors)
                positions.append(w)
    print("Base, full seed list, marked", d, count, len(positions))
    return positions


def projected(q, d, size, seeds):
    # Normalize the index by d before splitting its two halves.
    period = 2*R//size
    index = {pow(9, d*j*size, 16*R): j for j in range(period)}
    assert len(index) == period
    inverse_tags = {x: y for y, x in source_map(q, d).items()}
    odd = set()
    for w in seeds:
        v = trace(q, 9*16*R, w, d)
        j = index[v*v % (16*R)]
        assert v*v % (16*R) == pow(w*w, q, 16*R)
        # Cross-check by powering in the unnormalized cyclic group.
        assert pow(v*v, pow(d, -1, 2*R), 16*R) == pow(9, size*j, 16*R)
        assert tag(v) in inverse_tags
        odd.symmetric_difference_update([(j, inverse_tags[tag(v)])])
    return odd


def adaptive(odd):
    """First child at parent zero stays fixed. Compare with all 128 choices."""
    fixed, possible = set(), set()
    for y in sorted(TAGS):
        word = sum(1 << j for j, tag_y in odd if tag_y == y)
        assert word.bit_count() % 2 == 0
        initial = (word & 255).bit_count() % 2
        variable = (word ^ (word >> 8)) & 254
        wins = 0
        for exchange in range(0, 256, 2):
            selected = (255 ^ exchange) | (exchange << 8)
            parity = (word & selected).bit_count() % 2
            assert parity == (initial ^ ((variable & exchange).bit_count() % 2))
            assert parity == (word & ~selected).bit_count() % 2
            wins += parity
        if initial:
            fixed.add(y)
        if wins:
            possible.add(y)
        assert wins == (64 if variable else 128*initial)
    return fixed, possible


def reference(seeds):
    """At height 7 the trace norm mod 36 matches both small base heights."""
    words = []
    for d in BASES:
        tags = Counter(tag(w) for w in seeds[d])
        odd = {x for x in TAGS if tags[x] % 2}
        mapping = source_map(7, d)
        words.append({x for x in TAGS if mapping[x] in odd})
        print("Base, odd seed tags, inverse tags", d, sorted(odd), sorted(words[-1]))
    assert words[0] == words[1]
    for q in range(5, 49, 2):
        if q % 3 == 0:
            continue
        transport = source_map(7, q)
        for d in BASES:
            a, b = source_map(q, d), source_map(7, d)
            assert all(a[transport[x]] == transport[b[x]] for x in TAGS)


def target():
    size = R//8
    qs = heights()
    seeds = {d: small_seeds(d, size) for d in BASES}
    reference(seeds)
    # 49 represents 1 at both trace period 24 and normalized index period 16.
    base = projected(49, 61, size, seeds[61]) ^ projected(49, 67, size, seeds[67])
    count = 0
    for y in sorted(TAGS):
        support = {i for i, x in base if x == y}
        parents = [i for i in range(8) if (i in support) != (i+8 in support)]
        assert any(parents)
        count += len(parents)
        print("Reference tag, full support and odd parents", y, sorted(support), parents)
    assert count == 26
    total = Counter()
    for d in BASES:
        k_low = (d*min(qs)-1)//2
        k_high = (d*max(qs)-1)//2
        bound = (R//8 if d == 61 else R//4)
        assert R+bound < k_low <= k_high < R+2*bound
        print("Base, min k, max k, best folded size, minimum support",
              d, k_low, k_high, bound, R//bound)
    for q in qs:
        odd = projected(q, 61, size, seeds[61]) ^ projected(q, 67, size, seeds[67])
        mapping = source_map(7, q)
        assert odd == {(q*j % 16, mapping[y]) for j, y in base}
        fixed, possible = adaptive(odd)
        total.update(fixed=len(fixed), possible=len(possible))
        print("q, fixed tags in both halves, adaptive tags", q, sorted(fixed), sorted(possible))
    assert total["fixed"] == 17
    print("Per orientation, adaptive intact floor", dict(total), 2*total["possible"]-3)


if __name__ == "__main__":
    for width in (16, 32, 64):
        controls(width)
    for width in (4, 8, 16):
        sparsity(width)
    target()
