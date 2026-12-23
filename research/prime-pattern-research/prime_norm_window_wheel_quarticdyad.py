"""Exact signed Gaussian endpoint exclusions by a periodic square sieve."""

from collections import Counter
from math import isqrt, prod
from time import process_time

from prime_norm_window_wheel_quarticgaussian import value
from prime_norm_window_wheel_quarticthreeforms import HIGH, LOW, prime_list


V = 239
WIDTH = 2*V+1
ALLOWED = tuple(v for v in range(-V, V+1) if v not in (-3, -2, -1, 0, 2))
PERIODS = (60, 180, 360, 2520)
EXAMPLES = ((13, 1, -5, -237, 1), (15, 2, 31, -219, 1),
            (15, 3, 111, 147, 1), (14, 0, 2, 2, 1))


def branches(b):
    if not b:
        return range(-2, 3)
    end = 2 << (2*b)
    if b == 1:
        return range(-end+3, end, 4)
    return range(-end+7, end, 8)


def permitted(b, j, v):
    return b == 0 or ((v << (2*b))-j) % 8 == 1


def roots(p):
    qr = bytearray(p)
    for i in range(p//2+1):
        qr[i*i % p] = 1
    return qr


def stages(primes):
    unused = list(primes)
    levels = []
    for period in PERIODS:
        masks = []
        for p in unused.copy():
            if pow(2, period, p) != 1:
                continue
            unused.remove(p)
            qr = roots(p)
            # One extra period covers all cyclic shifts of the 479-bit window.
            digits = int(''.join(map(str, reversed(qr))), 2)
            repeat = (1 << (p*(1+(WIDTH+p-1)//p)))-1
            pattern = digits*(repeat//((1 << p)-1))
            powers = tuple(pow(2, i, p) for i in range(period))
            masks.append((p, powers, pattern))
        levels.append((period, masks))
    cleanup = [(p, tuple(pow(2, i, p) for i in range(p-1)), roots(p)) for p in unused[:64]]
    return levels, cleanup


def prepared(b, j, levels):
    size = 1 << (2*b)
    result = []
    for period, masks in levels:
        row = []
        for p, powers, pattern in masks:
            shift = j*pow(size, -1, p) % p
            lead = (1-shift*shift*pow(4, -1, p)) % p
            row.append((p, powers, pattern, lead, shift))
        result.append((period, row))
    return result


def offset(x, t, lead, shift, p):
    return (x*(lead*x+t)-shift-V) % p


def cleanup_hit(a, b, j, v, t, cleanup):
    # Directly use N - x^2 modulo the new primes, independently of the v mask.
    for index, (p, powers, qr) in enumerate(cleanup, 1):
        x = 1+j*powers[(2*(a-b)-1) % (p-1)]
        scale = powers[a % (p-1)]
        diff = (scale*scale+t*scale+v)*scale*scale+1-x*x
        if not qr[diff % p]:
            return index
    return 0


def certify(b, j, t, stages_for_j, cleanup, totals):
    initial = sum(1 << (v+V) for v in ALLOWED if permitted(b, j, v))
    cells = [(0, initial)]
    old = 1
    totals["possible"] += initial.bit_count()*(HIGH-LOW+1)
    for period, masks in stages_for_j:
        assert not period % old
        next_cells = []
        for residue, current in cells:
            for a in range(residue, period, old):
                survivors = current
                for p, powers, pattern, lead, shift in masks:
                    start = offset(powers[a], t, lead, shift, p)
                    survivors &= pattern >> start
                    if not survivors:
                        break
                if survivors:
                    next_cells.append((a, survivors))
        totals[period] += sum(m.bit_count() for _, m in next_cells)
        cells = next_cells
        old = period
    for residue, bits in cells:
        first = LOW+(residue-LOW) % old
        while bits:
            v = (bits & -bits).bit_length()-1-V
            bits &= bits-1
            for a in range(first, HIGH+1, old):
                steps = cleanup_hit(a, b, j, v, t, cleanup)
                assert steps, ("unresolved", a, b, j, v, t)
                totals["cleanup"] += 1
                totals["longest"] = max(totals["longest"], steps)


def exact_examples(levels, cleanup):
    for a, b, j, v, t in EXAMPLES:
        x = 1+(j << (2*(a-b)-1))
        diff = value(a, v, t)-x*x
        y = isqrt(diff)
        assert y*y == diff and y % (1 << (a-b)) == 0
        assert j in branches(b) and permitted(b, j, v)
        for period, masks in prepared(b, j, levels):
            for p, powers, pattern, lead, shift in masks:
                start = offset(powers[a % period], t, lead, shift, p)
                assert (pattern >> (start+V+v)) & 1
        assert cleanup_hit(a, b, j, v, t, cleanup) == 0
    print("Planted or known hits retained", len(EXAMPLES))


def direct():
    counts = Counter()
    for a in (12, 13):
        step = 1 << (2*(a-4)-1)
        for t in (-1, 1):
            for v in ALLOWED:
                n = value(a, v, t)
                radius = isqrt(n)
                for x in range(1-step*((radius+1)//step), radius+1, step):
                    diff = n-x*x
                    y = isqrt(diff)
                    if not y or y*y != diff or y % (1 << (a-4)):
                        continue
                    r = (y & -y).bit_length()-1
                    b = max(0, a-r)
                    j, rem = divmod(x-1, 1 << (2*(a-b)-1))
                    assert not rem and j in branches(b) and permitted(b, j, v)
                    z = 1 << (a-b)
                    size = 1 << b
                    square = (4*size**4-j*j)*z*z//4+t*size**3*z+v*size*size-j
                    assert square == (y//z)**2
                    counts[b] += 1
    print("Actual hits at a=12,13 by b", dict(sorted(counts.items())))


def mask_checks(levels):
    count = 0
    for a, b, j, t in ((12, 0, -2, -1), (13, 1, -5, 1), (19, 4, 511, -1)):
        x = 1+(j << (2*(a-b)-1))
        for period, masks in prepared(b, j, levels):
            for p, powers, pattern, lead, shift in masks:
                start = offset(powers[a % period], t, lead, shift, p)
                direct_mask = 0
                for v in range(-V, V+1):
                    diff = (value(a, v, t)-x*x) % p
                    if pow(diff, (p-1)//2, p) != p-1:
                        direct_mask |= 1 << (v+V)
                    count += 1
                assert (pattern >> start) & ((1 << WIDTH)-1) == direct_mask
    print("Mask entries via direct Euler checks", count)


def signs(n, p):
    return 1 if pow(n, (p-1)//2, p) == 1 else -1


def local_checks(primes):
    count = 0
    for p in primes:
        if p > 251:
            break
        qr = roots(p)
        for n in range(1, p):
            good = sum(qr[(n-x*x) % p] and (n-x*x) % p != 0 for x in range(p))
            assert 2*good == p-signs(-1, p)-1-signs(n, p)
            assert good >= 1 and 2*good >= p-3
            count += 1
    trials = 0
    for r in (2, 3, 7):
        for v in (-17, 1, 5, 19):
            a = 23
            n = value(a, v, 1)
            wheel = [p for p in primes if p <= 13 and n % p]
            expected = prod((p-signs(-1, p)-1-signs(n, p))//2 for p in wheel)
            z = 1 << r
            actual = 0
            for i in range(prod(wheel)):
                j = 8*i-(5 if r == 2 else 1)
                x = 1+j*z*z//2
                square, rem = divmod(n-x*x, z*z)
                assert not rem and square % 8 == 1
                if all(pow(square, (p-1)//2, p) == 1 for p in wheel):
                    actual += 1
            assert actual == expected
            trials += 1
    print("Nonsingular local counts and CRT controls", count, trials)


def bounds(primes):
    # Use conservative bit bounds with no large physical prime product.
    loss = len(primes)+3*18+1
    for r in (2, 3, LOW//2, 7*LOW//8):
        length_bits = 2*(LOW-r)-2
        assert length_bits >= len(primes)*18
        lower = length_bits-loss
        upper = (4*LOW+1)//18
        assert lower > upper+1
        print("r, log2 local lower bound, log2 global upper bound", r, lower, upper)
    print("Odd primes through TF18", len(primes))


def main():
    start = process_time()
    primes = prime_list(2**18)[1:]
    levels, cleanup = stages([p for p in primes if p < 65536])
    print("Fresh primes", [len(m) for _, m in levels], "cleanup", len(cleanup))
    exact_examples(levels, cleanup)
    direct()
    mask_checks(levels)
    local_checks(primes)
    bounds(primes)
    print("Setup and controls CPU", round(process_time()-start, 5))
    for b in range(5):
        start = process_time()
        totals = Counter()
        for j in branches(b):
            masks = prepared(b, j, levels)
            for t in (-1, 1):
                certify(b, j, t, masks, cleanup, totals)
        print("b, branches, totals, CPU", b, len(branches(b)), dict(totals),
              round(process_time()-start, 5))


if __name__ == "__main__":
    main()
