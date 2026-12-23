"""All upper digits, evaluated against the first row and projected to height bands."""

from collections import Counter
from functools import cache
from time import process_time

from flint import ctx

from proth_diffusion_cartier import merged_basis, monomials, multiply
from proth_diffusion_scalar import interval, square
from proth_diffusion_slope import direct
from proth_eta import EXPONENT
from proth_eta_paths import substitute


def radix_rows(limit):
    """Build D_x, truncating A at limit. At least A >= x."""
    @cache
    def row(x):
        if x == 0:
            return 1
        result = 0
        for digit in range(x % 2, x+1, 2):
            if digit & ~(2*x+1):
                continue
            child = (x-digit)//2
            if digit+4*child <= limit:
                result ^= fourth(child) << digit
        return result & ((1 << (limit+1))-1)

    @cache
    def fourth(x):
        return sum(1 << (4*j) for j in monomials(row(x)) if 4*j <= limit)

    return row


def blocks(x, a, base):
    """Evaluate the two low residues and the pair of high offsets."""
    sigma = x & -x
    if (sigma.bit_length()-1) % 2:
        return None
    d, left = divmod(x-4*a-sigma, base)
    e, right = divmod(3*x-4*a-sigma, base)
    if left & right:
        return None
    assert 1 <= -e <= -d <= -3*e
    return -d, -e


def reference(x, a, base, height):
    """Keep all S shifts and all heights for the original Lucas path test."""
    result = 0
    sigma = 1
    while sigma <= height*base:
        for u in range(1, height+1):
            digit = u*base-4*a+x-sigma
            if digit >= 0 and not digit & ~(2*digit+2*x):
                result ^= 1 << u
        sigma *= 4
    return result


def weights(height):
    """Response of every possible coarse pair via powers of the Catalan series."""
    series = sum(1 << ((1 << i)-1) for i in range((height+1).bit_length()))
    powers = [1]
    for _ in range(height):
        powers.append(multiply(series, powers[-1], height+1))
    rows = {}
    for d in range(1, height+1):
        for e in range((d+2)//3, d+1):
            result = (powers[d-e] << d) % (1 << (height+1))
            check = sum(1 << u for u in range(d, height+1) if not (u-d) & (u-e))
            assert result == check
            rows[d, e] = result
    return rows


def check_rows():
    labels = tests = zeroes = 0
    for b, height in ((4, 11), (6, 17), (8, 29)):
        base = 1 << (b-1)
        assert height < 3*base
        limit = height*base//3
        row = radix_rows(limit)
        lookup = weights(height)
        result = reference(0, 0, base, height)
        for x in range(1, limit+1):
            for a in monomials(row(x)):
                if 4*a-x > height*base:
                    continue
                pair = blocks(x, a, base)
                value = lookup.get(pair, 0)
                assert value == reference(x, a, base, height)
                if 4*a-x < base:
                    assert value in (0, 2)
                    zeroes += 1
                result ^= value
                tests += 1
        actual = [len(direct(1+(h << (b+3)))) % 2 for h in range(height+1)]
        assert substitute(result, height+1) == sum(bit << i for i, bit in enumerate(actual))
        for hi in range(1, (height+1)//3+1):
            for lo in range(hi):
                assert interval(result, lo, hi) == sum(actual[2+3*lo:2+3*hi:3]) % 2
                labels += 1
    print("Complete upper pairs, low-cost zeros and interval checks", tests, zeroes, labels)


def run_weight(n):
    tops = n & ~(n >> 1)
    return tops-tops.bit_count()


def signed_checks():
    checks = 0
    for n in range(1, 1024, 2):
        winners = []
        # Enumerate all submasks avoiding the highest bit.
        lower = n ^ (1 << (n.bit_length()-1))
        subset = lower
        while True:
            child = n-2*subset
            excess = subset+2*run_weight(child)-run_weight(n)
            transitions = child ^ (child << 1)
            lows = n & ~(n << 1)
            assert not lows & ~transitions
            extra = transitions ^ lows
            assert 2*excess == extra-2*extra.bit_count() >= 0
            if not excess:
                winners.append(child)
            checks += 1
            if not subset:
                break
            subset = (subset-1) & lower
        assert len(winners) == 1
    print("Signed steps with unique minimum per input", checks)


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            bit = v & -v
            if bit not in pivots:
                pivots[bit] = v
                break
            v ^= pivots[bit]
    return len(pivots)


def check_slice():
    compared = 0
    for k in range(2, 10):
        count = 1 << (k-1)
        basis = merged_basis(count)
        values = [1]+[0]*(count-1)
        mask = (1 << count)-1
        for _ in range(k):
            squared = [square(a) & mask for a in values]
            new = []
            for r in range(count):
                total = 0
                for a in range(r+1):
                    if not a & ~(2*r+1):
                        total ^= squared[r-a] << a
                new.append(total & mask)
            values = new
        assert values == [v & mask for v in basis[:count]]
        assert rank(values) == count//2+1
        if k <= 5:
            row = radix_rows((2 << (2*k))-1)
            for r in range(count):
                direct_row = row((2*r+1) << k)
                value = sum(((direct_row >> ((1 << (2*k))+(z << (k+1)))) & 1) << z
                            for z in range(count))
                assert value == values[r]
                compared += count
        if not k % 2:
            for r in range(count):
                for z in monomials(values[r]):
                    x = (2*r+1) << k
                    a = (1 << (2*k))+(z << (k+1))
                    assert 4*a-x < 1 << (2*k+3)
                    assert blocks(x, a, 1 << (2*k+3)) in (None, (1, 1))
    print("Unsplit slice coefficient comparisons", compared)


def exceptional(base):
    """After the leading digit bound, at most seven x offsets can reach gap nine."""
    assert base >= 32
    hits = []
    for r in range(1, 8):
        x = 4*base+r
        for g in range(r):
            first = 2*r+1-g
            if first & ~(2*x+1) or (x-first) % 2:
                continue
            child = (x-first)//2
            if child & ~(2*child+1):
                continue
            a = first+4*child
            if blocks(x, a, base) == (29, 20):
                hits.append((r, g, first, child, a))
    assert hits == [(7, 6, 9, 2*base-1, 8*base+5)]


def gap_controls():
    responses = weights(29)
    for b in (6, 8, 10):
        base = 1 << (b-1)
        exceptional(base)
        row = radix_rows(29*base//3)
        grouped = Counter()
        special = []
        for x in range(1, 1+29*base//3):
            for a in monomials(row(x)):
                if 4*a-x > 29*base:
                    continue
                pair = blocks(x, a, base)
                if not pair:
                    continue
                d, e = pair
                assert d-e not in (10, 11) and d-e <= 16
                if d-e == 9:
                    special.append((x, a))
                if sum(responses[pair] >> u & 1 for u in (5, 21, 29)) % 2:
                    grouped[d-e] += 1
        assert special == [(4*base+7, 8*base+5)]
        n = 1+(29 << (b+3))
        assert sum(grouped.values()) % 2 == len(direct(n)) % 2
        print("m, paths at gaps 0-1, 2-8, 9, 12-16, raw bit", b+3,
              grouped[0]+grouped[1], sum(grouped[i] for i in range(2, 9)),
              grouped[9], sum(grouped[i] for i in range(12, 17)), len(direct(n)) % 2)


def target():
    basis = weights(29)
    counter = Counter(tuple(i for i in (5, 21, 29) if (value >> i) & 1)
                      for value in basis.values())
    print("Height 29 responses", sorted(counter.items()))
    assert len(basis) == 309 and sum(v for k, v in counter.items() if len(k) % 2) == 97
    active = [(d, e) for (d, e), row in basis.items()
              if sum(row >> u & 1 for u in (5, 21, 29)) % 2]
    remaining = [(d, e) for d, e in active if d-e <= 8 or 12 <= d-e <= 16]
    print("Remaining formal pairs, gap <=1 and gap >=2",
          len(remaining), sum(d-e <= 1 for d, e in remaining), sum(d-e >= 2 for d, e in remaining))
    k = (EXPONENT-3)//2-2
    assert k % 2 == 0
    print("Killed slice rank, power of two plus one", k-2)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    signed_checks()
    check_slice()
    check_rows()
    gap_controls()
    target()
    print("CPU seconds", round(process_time()-start, 4))
