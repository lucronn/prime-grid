"""Quarter-length M19 correction for balanced Mersenne convolutions, CPU oracle."""

from math import gcd
from random import Random

from mersenne_radix_five import MODULUS as Q, coefficients, direct, origins, value

P = (1 << 19) - 1
N = 10 << 20
EXPONENT = 389_151_821


def envelope(n, p, phase):
    """Exact maximum |c_k| when phase = (-pk) mod n, attained at negative endpoints."""
    t = (phase - 2*p) % n
    return (2*n - 1 - t) << ((2*p + t)//n - 2)


def peaks(n, p):
    """At fixed floor the envelope decreases, and wrapping t also changes the floor."""
    r = 2*p % n

    def peak(start, stop):
        first = envelope(n, p, start)
        if start <= r < stop:
            return max(first, envelope(n, p, r))
        return first

    cut = 3*n//4
    return peak(0, cut), peak(cut, n)


def slots(n, p, i):
    """(shift, bias, digit index) relative to the first coefficient of this bucket."""
    phase = -p*i % n
    for t in range(4):
        k = i + t*(n//4)
        r = p*t % 4
        shift = (int(r*n > 4*phase) - 5*r) % 19
        bias = 8 if -p*k % n >= 3*n//4 else 16
        yield shift, bias, k


def unpack(residue, layout):
    packed = (residue + sum(b << z for z, b, k in layout)) % P
    if packed == 0:
        raise ArithmeticError("ambiguous zero or all ones")
    return [((packed >> z) & (2*b-1)) - b for z, b, k in layout]


def lift(x, p, k, residue):
    """For squares only, determine c mod 2Q even when its residue mod Q is zero."""
    parity = 0
    if k % 2 == 0:
        n = len(x)
        j = k//2
        if (-p*j) % n >= n//2:
            j += n//2
        parity = x[j] & 1
    return residue + ((residue ^ parity) & 1)*Q


def energy(digits, half):
    """Rounded-up energy in units of 1/256 of each squared digit limit."""
    return sum(((16*abs(x)+d-1)//d)**2 for x, d in zip(digits, half, strict=True))


def certified(x, y, p, e):
    n = len(x)
    half = [1 << (e[i+1]-e[i]-1) for i in range(n)]
    if any(not -d <= v < d for row in (x, y) for v, d in zip(row, half, strict=True)):
        return False
    unit = 2*Q if x is y else Q
    wide, narrow = peaks(n, p)
    if wide < 15*unit and narrow < 8*unit:
        return True

    # Bound each term at its digit limits by twice the maximum base scale.
    # The scale drops at F = (2p mod n), so each interval peaks at its left edge.
    def scale(f):
        return 1 << ((2*p + (f-2*p) % n)//n - 1)

    wide_scale = scale(0)
    narrow_scale = scale(3*n//4)
    product = energy(x, half)*energy(y, half)
    return (wide_scale**2 * product < (256*15*unit)**2
            and narrow_scale**2 * product < (256*8*unit)**2)


def recover(x, y, p):
    """Actual packed 31/61 transforms with a direct short cyclic convolution over M19."""
    n = len(x)
    assert n % 4 == 0 and gcd(n, p) == gcd(n, 19) == 1
    e = origins(n, p)
    if not certified(x, y, p, e):
        raise ArithmeticError("use the larger reference plan")
    m = n//4
    step = p*pow(n, -1, 19) % 19
    weights = [1 << ((e[i]-i*step) % 19) for i in range(n)]

    def fold(row):
        out = [0]*m
        for k, v in enumerate(row):
            out[k % m] += weights[k]*v
        return [v % P for v in out]

    base = [c % Q for c in coefficients(x, y, p)]
    a = fold(x)
    if x is y:
        base = [lift(x, p, k, c) for k, c in enumerate(base)]
        unit = 2*Q
        b = a
    else:
        unit = Q
        b = fold(y)
    known = fold(base)
    for i in range(m):
        raw = sum(a[j]*b[(i-j) % m] for j in range(m))
        residue = (raw-known[i])*pow(unit*weights[i], -1, P) % P
        layout = list(slots(n, p, i))
        for (_, _, k), correction in zip(layout, unpack(residue, layout), strict=True):
            base[k] += correction*unit
    return base


def full_width():
    # A drop in t at F = 2p mod n is the only interior candidate for a maximum.
    for multiple, last in ((8, 313_524_223), (9, 351_666_175), (10, 389_808_127)):
        n = multiple << 20
        wide, narrow = peaks(n, last)
        assert gcd(n, last) == 1 and wide < 30*Q and narrow < 16*Q
        assert peaks(n, last+2)[1] > 16*Q
        print("square limit", multiple, last, "peak / Q", wide/Q, narrow/Q)

    wide, narrow = peaks(N, EXPONENT)
    print("benchmark peak / Q", wide/Q, narrow/Q)
    assert wide < 30*Q and narrow < 16*Q
    wide, narrow = peaks(N, 384_565_247)
    assert wide < 15*Q and narrow < 8*Q < peaks(N, 384_565_249)[1]
    assert lift([1]*20, 933, 0, 0) == Q
    assert lift([0]*20, 933, 0, 0) == 0
    for p in (EXPONENT, 389_808_127, 389_808_129, 389_808_131):
        layout = sorted(slots(N, p, 0))
        truth = [envelope(N, p, -p*k % N)//(2*Q) for z, b, k in layout]
        residue = sum(v << z for (z, b, k), v in zip(layout, truth, strict=True)) % P
        decoded = unpack(residue, layout)
        assert (decoded == truth) == (p < 389_808_128)
        print("endpoint bucket", p, truth, decoded)
    assert 256*N < 2**32
    assert 15*Q//2**66 == 1_006_632_959
    extra = (3342.11041 - 3096.28653)/380_032
    print("budget ms/square", 1000*extra, "% of main", 100_000*extra/8.009926)


def miniatures():
    rng = Random(EXPONENT)
    checked = outside = fallback = 0
    for n, p in ((20, 933), (40, 1847), (80, 3653), (160, 7227)):
        e = origins(n, p)
        half = [1 << (e[i+1]-e[i]-1) for i in range(n)]
        corner = [-h for h in half]
        exact = direct(corner, corner, e)
        assert exact == [envelope(n, p, -p*k % n) for k in range(n)]
        for i in range(n//4):
            layout = sorted(slots(n, p, i))
            assert sum((2*b-1) << z for z, b, k in layout) == P
        assert not certified(corner, corner.copy(), p, e)
        assert not certified(half, half, p, e)
        for trial in range(12):
            x = corner if trial == 0 else [rng.randrange(-h, h) for h in half]
            y = [rng.randrange(-h, h) for h in half]
            for other in (x, y):
                if not certified(x, other, p, e):
                    assert other is not x
                    fallback += 1
                    continue
                got = recover(x, other, p)
                assert got == direct(x, other, e)
                assert value(got, e) == value(x, e)*value(other, e) % ((1 << p)-1)
                checked += n
                outside += sum(2*abs(v) > Q for v in got)
    assert fallback and outside
    print("checked", checked, "outside centered CRT", outside, "product fallbacks", fallback)


def window_candidates():
    """Stream just the Dec 20 census files that cover the conservative 10M window."""
    from mersenne_plan_coverage import RECEIPTS, parse, plan, refreshed

    low = plan(9)[0]
    high = 39*N
    pages = sorted(k for k in RECEIPTS if k.startswith("rows"))
    selected = [p for p in parse(refreshed("tf77.csv"), 449_999_999, 77, 95) if low < p <= high]
    for name, after in zip(pages, pages[1:]):
        if int(name[4:13]) > high or int(after[4:13]) < low:
            continue
        page = refreshed(name).partition("\r\n\r\n")[0]
        selected.extend(p for p in parse(page, 449_999_999, 1, 76) if low < p <= high)
    assert len(selected) == 788_011 and sum(selected) == 306_578_550_867_069
    selected.sort()
    assert all(a < b for a, b in zip(selected, selected[1:]))
    return selected


def coverage():
    selected = window_candidates()
    for limit in (384_565_247, 389_808_127, 39*N):
        subset = [p for p in selected if p <= limit]
        print("limit, rows, main steps", limit, len(subset), sum(subset))


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--coverage", action="store_true", help="count eligible archived candidates")
    options = parser.parse_args()
    full_width()
    miniatures()
    if options.coverage:
        coverage()
