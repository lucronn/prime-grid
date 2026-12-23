"""A split-prime address grid with a scalar cubic test and a short exact return value."""
from math import ceil, expm1, isqrt, log, log1p, prod
from statistics import median
from time import perf_counter, process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_parallel_sqchain import combined
from grid_parallel_sqtheta import product
from grid_strip_holdout import LAST, WIDTH, small_primes
from principal_factorial_screen import remainder_tree


BOUND = 76_000_000
COUNTER = 8719
READ = 2**521 - 1


def value(y, u, v):
    return ((u*u + 3*v*v)//4)*y*y - u*y + 1


def wheel(bound):
    """Read one copy of each upper-grid prime at 1 mod 6 above sqrt(bound)."""
    root = isqrt(bound)
    start = root + 1 + (-root) % 6
    last = bound - (bound-1) % 6
    size = (last-start)//6 + 1
    raw = viewer_sieve(LAST, f"""
        process.stdout.write(primeProgression({last}, {size}, 6).reverse());
    """)
    assert len(raw) == size
    pixels = np.frombuffer(raw, dtype=np.uint8)
    # Independently check the membership of every pixel by ascending strikes.
    flags = np.ones(size, dtype=np.uint8)
    for p in small_primes(root):
        if p > 3:
            i = (-start*pow(6, -1, p)) % p
            flags[i::p] = 0
    assert np.array_equal(flags, pixels)
    points = (start + 6*np.flatnonzero(pixels)).astype(np.int32)
    blocks = [fmpz(prod(points[i:i+128].tolist())) for i in range(0, len(points), 128)]
    return points, product(blocks), size


def parameters(bound, counter, read, copies, target_bits):
    points, k, size = wheel(bound)
    assert points[0] == counter and counter**2 > size
    assert fmpz(counter).is_prime() and fmpz(read).is_prime() and read % 4 == 3
    k *= counter
    m = fmpz.primorial_ui(isqrt(bound))//6 * read
    assert k.gcd(m) == 1
    # Pick the power of three for the bottom of the desired size band.
    target_bits = max(target_bits, 3*(k.bit_length()+m.bit_length()) + 16)
    shift = max(1, ceil((target_bits - k.bit_length() - m.bit_length() + 2)
                        / log(3, 2)))
    d = fmpz(3)**shift
    y = d*k
    assert (y*m).bit_length() > target_bits
    initial = int(2*pow(y, -1, m) % m)
    m = int(m)
    if initial % 2 == 0:
        initial += m
    us = []
    u = initial
    while len(us) < copies:
        u += 2*m
        if u % counter:
            assert (y*u-2) % m == 0
            us.append(u)
    largest = (us[-1]**2 + 3*bound**2)//4
    assert largest*k*k + us[-1]*k + 1 < d
    assert 4*m*m > 3*bound**2 and us[0] > 2*m
    assert y % (counter**2) == 0 and y % (counter**3) != 0
    return y, k, shift, m, us, points, size


def signed_test(y, u, v):
    n = value(y, u, v)
    residue = pow(fmpz(2), (n-1)//3, n)
    sign = 1 if ((v-u)//2) % 2 else -1
    return (v*y*(2*residue+1) - sign*(u*y-2)) % n == 0


def direct(y, u, addresses):
    return prod((value(y, u, v) for v in addresses if signed_test(y, u, v)),
                start=fmpz(1))


def shared(y, u, first, size, modulus):
    """Sweep every address first+6i using two checkpoints, including skipped pixels."""
    e = y//3
    low = pow(fmpz(2), e, modulus)
    high = pow(low, y, modulus)
    a = (u*u+3*first*first)//4
    term = pow(high, a, modulus)*pow(low, -u, modulus) % modulus
    ratio = pow(high, 9*first+27, modulus)
    step = pow(high, 54, modulus)
    acc = fmpz(1)
    for _ in range(size):
        acc = acc*((term*term+term+1) % modulus) % modulus
        term = term*ratio % modulus
        ratio = ratio*step % modulus
    return acc.gcd(modulus)


def pooled(y, u, addresses, first, size):
    modulus = product([value(y, u, v) for v in addresses])
    return shared(y, u, first, size, modulus)


def tree_power(y, u, addresses):
    """Share the two large powers and reduce once per leaf for the last 52 bits."""
    labels = [value(y, u, v) for v in addresses]
    levels = [labels]
    while len(levels[-1]) > 1:
        row = levels[-1]
        pairs = [a*b for a, b in zip(row[::2], row[1::2])]
        if len(row) % 2:
            pairs.append(row[-1])
        levels.append(pairs)
    modulus = levels.pop()[0]
    low = pow(fmpz(2), y//3, modulus)
    high = pow(low, y, modulus)
    initial = pow(high, (u*u+3)//4, modulus)*pow(low, -u, modulus) % modulus
    pairs = [(initial, high)]
    for level in reversed(levels):
        pairs = [(pairs[i//2][0] % n, pairs[i//2][1] % n) for i,n in enumerate(level)]
    result = fmpz(1)
    for n, v, (first, step) in zip(labels, addresses, pairs, strict=True):
        term = first*pow(step, 3*(v*v-1)//4, n) % n
        result *= (term*term+term+1).gcd(n)
    return result


def decode(residue, y, u, counter, read, bound):
    """Recover the count and, when the small product fits, the exact pixel values."""
    q = counter**2
    assert (residue-1) % q == 0
    count = (1-residue)//q * pow(u*(y//q), -1, q) % q
    count = int(count)
    if count > read.bit_length() or 2*bound**count >= read:
        return count, None
    scale = 3*int(y % read)**2 * pow(4, -1, read) % read
    square = int(residue % read)*pow(scale, -count, read) % read
    root = pow(square, (read+1)//4, read)
    address_product = min(root, read-root)
    assert address_product**2 % read == square
    recovered = [int(p) for p, e in fmpz(address_product).factor() for _ in range(e)]
    assert len(recovered) == count and len(set(recovered)) == count
    return count, sorted(recovered)


def reduced():
    # Keep the auxiliary prime small enough for exact full-label tests.
    rows = seen = hits = batches = composites = 0
    for bound in (73, 109, 151):
        q = next(p for p in small_primes(bound) if p > isqrt(bound) and p % 6 == 1)
        read = 2**13-1
        y, _, _, _, us, points, size = parameters(bound, q, read, 8, 0)
        addresses = points.tolist()
        first = isqrt(bound) + 1 + (-isqrt(bound)) % 6
        # Use a short contiguous section. Both prime and composite addresses occur.
        end = min(52, size)
        selected = [v for v in addresses if v < first+6*end]
        for u in us:
            expected = []
            for v in range(first, first+6*end, 6):
                n = value(y, u, v)
                if v not in selected:
                    assert n.gcd(v) > 1
                    composites += 1
                    continue
                good = bool(n.is_prime())
                assert signed_test(y, u, v) == good
                if good:
                    expected.append(v)
                seen += 1
            target = prod((value(y, u, v) for v in expected), start=fmpz(1))
            assert direct(y, u, selected) == target
            assert tree_power(y, u, selected) == target
            for vs in (selected, list(range(first, first+6*end, 6))):
                joint = pooled(y, u, vs, first, end)
                assert joint == target
                batches += 1
            count, found = decode(target % (q**4*read), y, u, q, read, bound)
            assert count == len(expected) and (found is None or found == expected)
            hits += count
            rows += 1
    print("Rows, tested, primes, composite addresses, joint tests",
          rows, seen, hits, composites, batches)


def timings():
    for bound in (73, 109, 151):
        q = next(p for p in small_primes(bound) if p > isqrt(bound) and p % 6 == 1)
        y, _, _, _, us, points, size = parameters(bound, q, 2**13-1, 1, 0)
        u = us[0]
        vs = points.tolist()
        first = isqrt(bound) + 1 + (-isqrt(bound)) % 6
        methods = (lambda: direct(y, u, vs), lambda: pooled(y, u, vs, first, size),
                   lambda: tree_power(y, u, vs))
        trials = [[], [], []]
        results = set()
        for turn in range(3):
            for i in range(3):
                idx = (i+turn) % 3
                tick = process_time()
                answer = methods[idx]()
                trials[idx].append((process_time()-tick)*1000)
                results.add(int(answer))
        assert len(results) == 1
        print("Bits, labels, median ms independent, shared sweep, shared tree",
              value(y, u, first).bit_length(), len(vs), *[round(median(t), 4) for t in trials])


def calibration():
    start = process_time()
    labels = hits = 0
    expected = 0.0
    for bound in (73, 109, 151, 199, 251):
        q = next(p for p in small_primes(bound) if p > isqrt(bound) and p % 6 == 1)
        y, _, _, _, us, points, _ = parameters(bound, q, 2**13-1, 256, 0)
        small = fmpz.primorial_ui(bound)
        # Reserve the first eight rows for the joint checks above.
        found = 0
        model = 0.0
        for u in us[8:]:
            for v in points.tolist():
                n = value(y, u, v)
                assert small.gcd(n) == 1
                good = signed_test(y, u, v)
                assert good == bool(n.is_probable_prime())
                found += good
                model += 1.781072418*log(bound)/log(int(n))
        count = (len(us)-8)*len(points)
        print("Calibration cutoff, labels, primes, rough model", bound, count, found, round(model, 3))
        labels += count
        hits += found
        expected += model
    print("Total labels, primes, model, CPU seconds", labels, hits, round(expected, 3),
          round(process_time()-start, 3))


def period(m, q, read):
    c = q**4 * read
    phi = q**3 * (q-1) * (read-1)
    return 4*m*c*phi


def collision():
    # Two actual short-return computations with exactly matching reduced inputs.
    bound, q, read = 73, 13, 127
    y, k, s, m, us, points, size = parameters(bound, q, read, 1, 380)
    c = q**4 * read
    first = isqrt(bound)+1+(-isqrt(bound)) % 6
    outputs = []
    observations = []
    for u in (us[0], us[0]+25*period(m, q, read)):
        assert k*k*((u*u+3*bound**2)//4)+u*k+1 < 3**s
        labels = [value(y,u,v) for v in range(first,first+6*size,6)]
        observations.append([(n%c, pow(2,int((n-1)//3),c)) for n in labels])
        expected = [v for v in points.tolist() if value(y,u,v).is_prime()]
        g = tree_power(y, u, points.tolist())
        outcome = decode(g % c, y, u, q, read, bound)
        assert g == prod(value(y,u,v) for v in expected)
        assert outcome[0] == len(expected)
        outputs.append((int(g % c), expected))
    assert observations[0] == observations[1] and outputs[0][0] != outputs[1][0]
    print("Reduced input collision, C, g residues and pixels", c, outputs)


def force_composites(y, k, shift, m, u, addresses, primes, roots, inv):
    """Match the raw compact inputs while prescribing divisors in a companion row."""
    start = perf_counter()
    stride = period(m, COUNTER, READ)
    count = 30_000
    assert len(addresses) == len(primes) == count
    assert stride.bit_length() <= 14_062 and max(primes) < 2**27
    # Solve for t in u' = u + stride*t separately at each extra prime.
    residues = []
    for v,p,r,z in zip(addresses,primes.tolist(),roots.tolist(),inv.tolist(), strict=True):
        target = (2*z + v*r - u)*pow(stride, -1, p) % p
        residues.append((fmpz(p), fmpz(target), fmpz(1)))
    modulus, t = combined(residues)
    assert modulus.bit_length() > 26*count
    other = u + t*stride
    assert (other-u) % stride == 0 and other > u
    assert other.bit_length() <= 824_063
    assert 2*(824_063+k.bit_length())+1 < shift*arb(3).log()/arb(2).log()
    # The independent substitution checks every assigned full-size divisor.
    yy = remainder_tree(primes, y)
    uu = remainder_tree(primes, other)
    aa = np.array(addresses, dtype=np.int64)
    residual = ((uu*yy-2) % primes)**2 + 3*(aa*yy % primes)**2
    assert np.all(residual % primes == 0)
    print("Forced composites, companion u bits, seconds", count, other.bit_length(),
          round(perf_counter()-start, 3))


def extend(y, k, shift, m, us, points):
    start = perf_counter()
    upper = 80_000_000
    first = BOUND + 1 + (-BOUND) % 6
    last = upper - (upper-1) % 6
    size = (last-first)//6 + 1
    raw = viewer_sieve(LAST, f"""
        process.stdout.write(primeProgression({last}, {size}, 6).reverse());
    """)
    primes = first + 6*np.flatnonzero(np.frombuffer(raw, dtype=np.uint8))
    assert len(raw) == size
    ys = remainder_tree(primes, y)
    inv = np.array([pow(int(r), -1, int(p)) for r,p in zip(ys, primes)], dtype=np.int64)
    roots = np.array([int(fmpz(int(p)-3).sqrtmod(int(p))) for p in primes], dtype=np.int64)
    assert np.all((roots*roots+3) % primes == 0)
    inverse_roots = roots*((primes-1)//3) % primes
    assert np.all(inverse_roots*roots % primes == 1)
    # A prime above the address interval has at most one odd hit per row.
    mask = np.zeros((BOUND+1)//2, dtype=bool)
    mask[points//2] = True
    rows = []
    for u in us:
        ures = remainder_tree(primes, fmpz(u))
        r = ((ures-2*inv) % primes)*inverse_roots % primes
        v = np.where(r % 2 == 1, r, primes-r)
        inside = np.flatnonzero(v <= BOUND)
        hits = inside[mask[v[inside]//2]]
        indices = v[hits]
        pp = primes[hits]
        residual = ((ures[hits]*ys[hits]-2) % pp)**2 + 3*(indices*ys[hits] % pp)**2
        assert np.all(residual % pp == 0)
        rows.append((indices.tolist(), pp.tolist()))
    new = sum(len(set(vs)) for vs, qs in rows)
    print("Further split primes, exclusions, remaining, seconds", len(primes), new,
          len(us)*len(points)-new, round(perf_counter()-start, 3))
    # Check the hits by computing the scale a second way, then substituting directly.
    all_primes = sorted({q for _, qs in rows for q in qs})
    residues = remainder_tree(all_primes, k)
    powers = {q: int(r)*pow(3, shift, q) % q for q,r in zip(all_primes, residues)}
    for u, (vs, qs) in zip(us, rows):
        for v,q in zip(vs, qs):
            assert fmpz(q).is_prime() and value(powers[q], u, v) % q == 0
        print("Row incidences, distinct, example", len(vs), len(set(vs)), (vs[0], qs[0]))
    mask[np.array(rows[0][0])//2] = False
    chosen = [int(v) for v in points[:40_000] if mask[v//2]][:30_000]
    force_composites(y, k, shift, m, us[0], chosen, primes[:30_000],
                     roots[:30_000], inv[:30_000])


def full():
    start = perf_counter()
    y, k, shift, m, us, points, size = parameters(BOUND, COUNTER, READ, 4, 166_096_405)
    print("Scale seconds", round(perf_counter()-start, 3))
    print("Addresses, positions, K bits, shift, Y bits, M bits",
          len(points), size, k.bit_length(), shift, y.bit_length(), m.bit_length())
    lo = value(y, us[0], int(points[0]))
    hi = value(y, us[-1], int(points[-1]))
    left = arb(lo).log()/arb(10).log()
    right = arb(hi).log()/arb(10).log()
    assert left > 100_000_000
    print("Endpoint bits and log10", lo.bit_length(), hi.bit_length(), float(left), float(right))
    modulus = COUNTER**4*READ
    yr = y % modulus
    print("Residue bits and samples", modulus.bit_length(), points[:4].tolist(),
          points[-4:].tolist())
    for u in us:
        for count in (0, 1, 2, 7, 19, 20, len(points)):
            # Synthetic masks test the decoder independently of the unknown primes.
            if count == len(points):
                g = 1 - u*yr*count
            else:
                g = 1
                for v in points[-count:].tolist() if count else []:
                    g = g*int(value(yr, u % (4*modulus), v) % modulus) % modulus
            actual, values = decode(g % modulus, yr, u, COUNTER, READ, BOUND)
            assert actual == count
            if count <= 19:
                assert values == (points[-count:].tolist() if count else [])
            else:
                assert values is None
    for pixel in [int(points[0]), int(points[-1])]:
        print("Prime pixel and upper x,y", pixel, divmod(LAST-pixel, WIDTH)[::-1])
    density = 1.781072418*log(BOUND) / float(arb(lo).log())
    print("Rough model, half, four-row probability", density,
          ceil(log(0.5)/log1p(-density)), -expm1(4*len(points)*log1p(-density)))
    squares = (y//3).bit_length() + y.bit_length() - 2
    print("Minimum row TB, two powering loops squares, write-only years at 320 GB/s",
          len(points)*(lo.bit_length()-1)/8e12, squares,
          len(points)*(lo.bit_length()-1)*squares/(8*320e9*365*86400))
    extend(y, k, shift, m, us, points)
    print("Full checks seconds", round(perf_counter()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    ctx.threads = 1
    ctx.prec = 128
    reduced()
    collision()
    timings()
    calibration()
    full()
