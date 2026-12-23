"""Count tree nodes reached by repeatedly choosing the smaller even entry."""

from collections import Counter
from time import process_time

from flint import ctx

from proth_diffusion_farey import children, tree_counts
from proth_diffusion_strictsquare import H, bands, root_mod, single_term, unit_deficit


def endpoints(h, odd, last):
    """Group the floors of (2^u - radius)/odd; the zero-residue bands need no loop."""
    d = (odd-1).bit_length()
    counts = Counter()
    covered = 0
    for kind, a, lo, hi in bands(h, d):
        if lo > last:
            break
        hi = min(hi, last)
        assert lo == covered
        covered = hi+1
        if kind == "skip":
            counts[kind, 0] += hi-lo+1
            continue
        for t in range(lo, hi+1):
            b = h-2*t-1
            mode = kind
            if kind == "one":
                residue = int((single_term(h, t, a, odd)//odd) % 16)
            elif b >= 8+4*d:
                residue = unit_deficit(h, t, odd)
            else:
                mode = "root"
                modulus = 16*odd
                top = root_mod(h, t, odd)
                residue = ((pow(2, h-t, modulus)-1-top) % modulus)//odd
            counts[mode, residue] += 1
    assert covered == last+1
    return counts


def prefix(counts, low):
    hits = Counter()
    totals = Counter()
    for (mode, residue), count in counts.items():
        totals[mode] += count
        if low <= residue < 16-low:
            hits[mode] += count
    print("Term counts", dict(totals), "odd prefixes", dict(hits), sum(hits.values()), flush=True)
    return sum(hits.values())


def target():
    n = (H-1)//2
    last = n-3
    assert H == 2*n+1 and n == 41_524_100
    # From the completed m=4^t replay: t=n-1 contributes zero, t=n-2 contributes one.
    first = 3990-1
    start = process_time()
    top = prefix(endpoints(H-3, 1, last), 3)
    print("Upper CPU seconds", round(process_time()-start, 4), flush=True)
    start = process_time()
    lower = prefix(endpoints(H, 7, last), 3)
    print("Lower CPU seconds", round(process_time()-start, 4), flush=True)
    assert (first, top, lower) == (3989, 2797, 5618)
    print("Three counts and overall parity", first, top, lower, (first+top+lower) % 2)


def response(node):
    first = list(children(*node))
    third = [w for v in first for u in children(*v) for w in children(*u)]
    return (tree_counts([node])[2]+tree_counts(first)[1]+tree_counts(third)[0]) % 2


def listed(n, r):
    scale = 1 << (2*n-r+1)
    m = 1 << (2*r-2)
    for u in range(1, min(scale//2, 2*m//scale+1), 2):
        x, y, z = m-u*(scale-u), scale*u, scale*(scale-u)
        if x <= 0:
            break
        yield u, (x, y, z)


def checks():
    checked = 0
    for n in range(7, 24):
        total = 0
        for r in range(2, n):
            for u, node in listed(n, r):
                x, y, z = node
                assert z > 15*x+16*y
                actual = response(node)
                assert actual == int((x > 7*y and u*u % 32 == 1)
                                     or (y > 7*x and u*u % 32 == 9))
                total ^= actual
                checked += 1
        expected = 0
        for shift, odd, low in ((0, 1, 1), (0, 7, 3), (3, 1, 3)):
            h = 2*n+1-shift
            for t in range(n-2):
                radius = root_mod(h, t, odd)
                residue = ((pow(2, h-t, 16*odd)-1-radius) % (16*odd))//odd
                expected ^= int(low <= residue < 16-low)
        assert total == expected
    print("Direct three-level responses", checked)
    dense = 0
    for odd in (1, 7):
        for h in (80, 139, 256, 999, 2000, 8192, 10000):
            for t in range(max(3, (h-101)//2), (h-20)//2):
                modulus = 16*odd
                radius = root_mod(h, t, odd)
                actual = ((pow(2, h-t, modulus)-1-radius) % modulus)//odd
                assert unit_deficit(h, t, odd) == actual
                dense += 1
            groups = endpoints(h, odd, (h-7)//2)
            by_residue = Counter()
            for (_, residue), count in groups.items():
                by_residue[residue] += count
            direct = Counter()
            for t in range((h-7)//2+1):
                modulus = 16*odd
                radius = root_mod(h, t, odd)
                direct[((pow(2, h-t, modulus)-1-radius) % modulus)//odd] += 1
            assert by_residue == direct
    print("Dense controls, endpoint histograms", dense, 14)


if __name__ == "__main__":
    ctx.threads = 1
    checks()
    target()
