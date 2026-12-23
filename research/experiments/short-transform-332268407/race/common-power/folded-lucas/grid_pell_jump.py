"""Shorter Euler witnesses, a shared ladder, and replacements of a masked checkpoint."""
from collections import Counter
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_pell_six import FIRST, S, WIDTH, value

DEPTH = 14
SKIP = 22_598_000


def remainder_bound(s, first, last, skip):
    """Check the two remainder estimates uniformly using integer endpoints."""
    g = 2*s+2-skip
    valuation = 4*skip-2-g
    h_min, h_max = 11*first**2, 11*last**2
    assert 1 <= first <= last and h_max < 1 << 65
    assert skip >= 160 and valuation >= 1 and valuation % 5 != 0
    # r^3.90 <= G <= r^3.91. Use bit lengths only on the small odd parts.
    assert 10*g >= 39*skip+(h_max**39).bit_length()
    assert 100*g < 391*skip+(h_min**391).bit_length()
    assert 11*(skip+65) <= 10*(2*skip-2)
    # The bounds are increasing in x = r^(-1/20) < 1/64.
    x = arb(1)/64
    assert 2*x**2+x**12 < 1
    assert 6*x**3+2*x**30+20*x**2 < 1
    assert 6*x**4+2*x**40+14*x**30+8*x**12 < 1


def descent(s, u, skip, split):
    """Sufficient inequalities for every odd multiplier up through u."""
    bits = 2*s+2-skip
    if skip < 1 or bits < 3*skip:
        return False
    ell = arb(2)**skip
    modulus = arb(2)**bits
    r = 11*u*u*ell
    if not modulus > 2*r**4:
        return False
    bound = 2*r**6/modulus
    pivot = arb(2)**split
    if not (bound**2/pivot**4+r*bound/pivot+bound.sqrt()**3 < ell**3/4):
        return False
    if split == 0:
        return True
    if 6*skip-4 < bits:
        return False
    first = r**3*bound/modulus
    second = r**4/modulus
    upper = (first+second*pivot)**2 + r*(first*pivot+second*pivot**4)+pivot**7
    return upper < arb(2)**(6*skip-4-bits)


def charged_witnesses():
    """Check the two exclusions on small primes, charging witness production."""
    cases = [(252, 11, 80, 0), (360, 11, 121, 6), (424, 21, 143, 6),
             (1394, 9, 561, None)]
    for s, u, skip, split in cases:
        if split is None:
            remainder_bound(s, u, u, skip)
        else:
            assert descent(s, u, skip, split)
        bits = 2*s+2-skip
        n = fmpz(value(u << s))
        h = 11*u*u
        assert n % 5 == 3 and 12*h**6 < 1 << (2*s+2)
        start = process_time()
        base = pow(fmpz(5), h, n)
        cube_power = pow(pow(base, h, n), h, n)
        top = pow(cube_power, fmpz(1) << (4*s+2), n)
        w = pow(top*pow(base, -1, n) % n, fmpz(1) << skip, n)
        made = process_time()
        proof = pow(w, fmpz(1) << (bits-1), n)
        done = process_time()
        assert proof == n-1
        assert w == pow(5, (int(n)-1) >> bits, int(n))
        assert pow(5, (int(n)-1)//2, int(n)) == n-1
        assert standard(n, first_power(u, s))
        assert pow(fmpz(11), (n-1)//4, n) == 1
        assert pow((w+1) % n, fmpz(1) << (bits-1), n) != n-1
        print("certified s, u, bits, check steps, produce/check ms", s, u, n.bit_length(),
              bits-1, 1000*(made-start), 1000*(done-made))


def target_bounds():
    m = 2*S+2
    h = 11*(FIRST+10*(WIDTH-1))**2
    assert h < 1 << 65
    max_skip = (m-(12*h**6).bit_length())//7
    assert (12*h**6).bit_length()+7*max_skip <= m
    assert (12*h**6).bit_length()+7*(max_skip+1) > m
    skip = 21_431_580
    assert descent(S, FIRST+10*(WIDTH-1), skip, skip//6)
    print("m, one-block skip, two-block skip, check squares from witness",
          m, max_skip, skip, m-skip-1)
    remainder_bound(S, FIRST, FIRST+10*(WIDTH-1), SKIP)
    produce = 4*S+2+SKIP
    check = m-SKIP-1
    assert produce+check == 3*(m-1)
    print("remainder skip, produce, check, total, check reduction",
          SKIP, produce, check, produce+check, SKIP/(m-1))
    # Worst-case coverage at 16 decimal GB, and on a larger subbatch.
    for count in (386, 280_000):
        lower = count*332_192_809-1180*(count*(count-1)//2)
        print("labels, LCM bytes lower bound", count, (lower+7)//8)
        assert lower > 8*16_000_000_000
    # One path and all sibling histories together for the mixed Weil estimate.
    log_error = m + 2*1_000_000 + 124*300_000 + 1_000_000 + 40 - 332_192_809//2
    assert log_error < -15_000_000
    print("worst log2 jump error exponent", log_error)
    # Height ceiling for fixed elements of the splitting field.
    rho = arb("1.83928675521416")
    assert rho**3-rho**2-rho-1 < 0
    unit = rho.log()/(6*arb(2).log())
    assert 2**31*unit < 332_192_812 < 2**32*unit
    print("unit height lower in bits", unit)


def first_power(u, s):
    return 11*u*u << (2*s+1)


def standard(n, a):
    v = pow(fmpz(5), a, n)
    return pow(pow(v, a, n), a, n) == n-v


def lift_pair(modulus, s, depth):
    # For h = 11*u^2, the witness is Z^(h^3) / W^h modulo each n.
    w = pow(fmpz(11), fmpz(1) << (2*s+2-depth), modulus)
    z = pow(w, fmpz(1) << (4*s+2), modulus)
    return pow(w, -1, modulus), z


def witness(n, u, pair):
    h = 11*u*u
    inv_w, z = pair
    # Use the same three short powers by h as the standalone base-five test.
    top = pow(pow(z % n, h, n), h, n)
    return pow(top*(inv_w % n) % n, h, n)


def decide(n, a, y, depth):
    if y == 1:
        return standard(n, a)
    return pow(y, 1 << (depth-2), n) == 1


def solve(rows, s, size):
    results = []
    for offset in range(0, len(rows), size):
        group = rows[offset:offset+size]
        modulus = fmpz(1)
        for n, _, _ in group:
            modulus *= n
        pair = lift_pair(modulus, s, DEPTH)
        for n, u, a in group:
            results.append(decide(n, a, witness(n, u, pair), DEPTH))
    return results


def windows():
    blocks = []
    for s in (128, 132, 136, 140):
        rows = []
        for i in range(256):
            u = 1+10*i
            n = fmpz(value(u << s))
            h = 11*u*u
            assert (12*h**6).bit_length()+7*(DEPTH-1) <= 2*s+2
            rows.append((n, u, first_power(u, s)))
        blocks.append((s, rows))
    exact = [bool(n.is_prime()) for _, rows in blocks for n, _, _ in rows]
    direct = [pow(fmpz(5), (n-1)//2, n) == n-1 for _, rows in blocks for n, _, _ in rows]
    assert direct == exact
    # Shorter depths exercise the fallback at actual prime inputs.
    for depth in (3, DEPTH):
        count = Counter()
        for s, rows in blocks:
            for n, u, a in rows:
                y = witness(n, u, lift_pair(n, s, depth))
                assert y == pow(fmpz(11), (n-1) >> depth, n)
                answer = decide(n, a, y, depth)
                assert answer == bool(n.is_prime())
                count[(y == 1, answer)] += 1
        print("depth, (fallback, prime) counts", depth, count)
    def timed(batch):
        if not batch:
            return [standard(n, a) for _, rows in blocks for n, _, a in rows]
        return [answer for s, rows in blocks for answer in solve(rows, s, batch)]
    sizes = [0, 1, 4, 16]
    timings = {size: [] for size in sizes}
    for i in range(len(sizes)):
        for size in sizes[i:]+sizes[:i]:
            start = process_time()
            checks = timed(size)
            timings[size].append(1000*(process_time()-start))
            assert checks == exact
    print("inputs, primes", len(exact), sum(exact))
    print("median ms, 0 = sparse base 5", [(size, median(ts)) for size, ts in timings.items()])


def fixed_bases():
    # Read depths from one short exponent per base, already given prime inputs.
    for s in (4, 8, 12):
        bins = [Counter() for _ in range(5)]
        for i in range(8192):
            b = (100_001+10*i) << s
            n = fmpz(value(b))
            if not n.is_prime():
                continue
            w = pow(fmpz(22*b*b), -1, n)
            delta = 22*b*(44*b*b-1)*(22*b*b+1) % n
            assert delta**2 % n == n-11
            assert (w**3-2*w**2+2) % n == 0
            for counts, base in zip(bins, [2, 11, w, 1-w, delta]):
                term = pow(fmpz(base), (n-1) >> 9, n)
                d = 9
                while d and term != n-1:
                    term = term*term % n
                    d -= 1
                counts[d-1 if d else 9] += 1
        assert all(min(row) >= 1 for row in bins)
        assert min(bins[1]) >= 2
        print("s, primes, depth rows (2,11,w,1-w,delta)", s, sum(bins[0].values()),
              [[row[i] for i in range(1, 10)] for row in bins])


def masked_checks():
    # A fixed 63-bit prime of the same form permits many independent trials.
    p = fmpz(value(1 << 8))
    assert p.is_prime()
    j = 5
    dmax = 8
    rng = Random(20261219)
    anchor = pow(fmpz(5), 1 << j, p)
    inverse = pow(anchor, -1, p)
    hits = [[0]*dmax for _ in range(4)]
    count = 1 << 16
    for i in range(count):
        t = fmpz(rng.randrange(1, int(p)))
        x = pow(5*t*t % p, 1 << j, p)
        shifted = (x+1) % p
        assert shifted
        adjusted = shifted if shifted.jacobi(p) == 1 else 5*shifted % p
        for row, f in zip(hits, [x, x*inverse % p, shifted, adjusted]):
            y = pow(f, (p-1) >> (j+dmax+1), p)
            for d in range(dmax, 0, -1):
                if i < 16:
                    assert y == pow(f, (p-1) >> (j+d+1), p)
                if y == p-1:
                    row[d-1] += 1
                y = y*y % p
    assert sum(hits[0]) == 0
    print("masked prime, draws, hits for d=1..8", p, count, hits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    target_bounds()
    charged_witnesses()
    windows()
    fixed_bases()
    masked_checks()
