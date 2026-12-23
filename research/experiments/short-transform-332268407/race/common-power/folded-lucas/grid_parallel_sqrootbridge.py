"""Four orbit traces for the primitive-root grid, with a 64-label readout."""
from array import array
from collections import Counter
from math import gcd
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_sqgenerate import endpoint
from grid_parallel_sqjoint import halves
from grid_parallel_sqprimitive import HEIGHT, LAST
from grid_parallel_sqsplits import v_at


STEPS = (1, 2, 3, 6)
MODULUS = 5**28


def score(traces):
    a, b, c, d = traces
    return 6*a - 3*b - 2*c + d


def data(u, threshold):
    n = 1 + 36*u**4
    h, remainder = divmod(threshold**4, n - 1)
    assert not remainder and h % 36 == 0 and threshold**2 % h == 0
    assert threshold % 12 == 0 and fmpz(n - 1).root(3)**3 != n - 1
    l = endpoint(u)*pow(2, -1, n) % n
    assert pow(l, 6, n) == n - 1 and (pow(l, 4, n) + pow(l, 8, n) + 1) % n == 0
    return n, pow(5, threshold//12, n), l


def direct(n, q, l, redirect=None):
    """Enumerate Q-cycles, then count cycles on that quotient for each L^j."""
    ids = array("I", [0])*n
    roots = [0]
    for x in range(1, n):
        if ids[x]:
            continue
        label = len(roots)
        roots.append(x)
        y = x
        while not ids[y]:
            ids[y] = label
            y = redirect[y] if redirect and y in redirect else q*y % n
        assert y == x
    counts = []
    for step in STEPS:
        multiplier = pow(l, step, n)
        seen = bytearray(len(roots))
        cycles = 0
        for i in range(1, len(roots)):
            if seen[i]:
                continue
            cycles += 1
            j = i
            while not seen[j]:
                seen[j] = 1
                j = ids[roots[j]*multiplier % n]
            assert j == i
        counts.append(cycles)
    return tuple(counts), roots[1:]


def divisor_phi(n):
    rows = [(1, 1)]
    for fp, e in fmpz(n).factor():
        p = int(fp)
        assert fp.is_prime()
        rows += [(d*p**k, phi*(p - 1)*p**(k - 1))
                 for d, phi in rows for k in range(1, e + 1)]
    return rows[1:]


def order(q, d, phi):
    m = phi
    for fp, _ in fmpz(phi).factor():
        p = int(fp)
        while m % p == 0 and pow(q, m//p, d) == 1:
            m //= p
    return m


def factored(n, q, l):
    """Exact joint-orbit sizes from group orders on each additive order d."""
    totals = [0]*4
    for d, phi in divisor_phi(n):
        m = order(q, d, phi)
        for i, j in enumerate(STEPS):
            h = 12//j
            common = gcd(m, h)
            # For each possible intersection order e, the cyclic groups
            # intersect there iff their unique subgroups of order e agree.
            for e in range(common, 0, -1):
                if common % e:
                    continue
                target = pow(l, 12//e, d)
                if any(pow(q, m//e*k, d) == target for k in range(e)):
                    break
            size = m*h//e
            assert phi % size == 0
            totals[i] += phi//size
    return tuple(totals)


def direct_controls():
    for u in (12, 18):
        threshold = 6*u
        n, q, l = data(u, threshold)
        counts, roots = direct(n, q, l)
        assert counts == factored(n, q, l)
        assert score(counts) == (threshold//6)*bool(fmpz(n).is_prime())
        print("Direct N, Q cycles, four traces, score", n, len(roots), counts, score(counts))
        if u == 12:
            k = (n - 1)//threshold
            redirect = {}
            for root in roots:
                source = root*pow(q, k - 1, n) % n
                for _ in range(12):
                    redirect[source] = root
                    source, root = source*l % n, root*l % n
            assert len(redirect)*k == n - 1
            changed, cycles = direct(n, q, l, redirect)
            assert score(changed) == 0
            print("Redirected edges, cycles and traces", len(redirect), len(cycles), changed)


def packet(records):
    """Return four weighted traces and their decoded little-endian bit mask."""
    assert len(records) <= 64
    sums = [0]*4
    expected = 0
    for index, (u, threshold) in enumerate(records):
        n, q, l = data(u, threshold)
        traces = factored(n, q, l)
        prime = bool(fmpz(n).is_prime())
        assert score(traces) == (threshold//6)*prime
        assert (pow(q, (n - 1)//threshold, n) == l) == prime
        expected += prime << index
        weight = (1 << index)*pow(threshold//6, -1, MODULUS) % MODULUS
        for j, value in enumerate(traces):
            sums[j] = (sums[j] + weight*value) % MODULUS
    mask = score(sums) % MODULUS
    assert mask == expected < 1 << 64
    return tuple(sums), mask


def tested_packets():
    pairs = [(r, v) for r in range(1, 15) for v in range(1, 23)
             if (r + v) % 2 and gcd(2*r + 1, 2*v + 1) == 1]
    values = sorted(3**r*2**v for r, v in pairs)
    records = [(u, 6*u) for u in values if (36*u**4).bit_length() <= 105]
    total = 0
    for start in range(0, len(records), 64):
        part = records[start:start + 64]
        sums, mask = packet(part)
        total += mask.bit_count()
        print("Packet length, traces and bit mask", len(part), sums, hex(mask))
    print("Packet labels and primes", len(records), total)
    grouped = Counter()
    for r in range(2, 9):
        for v in range(2, 10):
            if (r + v) % 2 == 0:
                continue
            indices = ((r, v + 2), (r + 1, v + 1), (r + 2, v))
            if any(gcd(2*x + 1, 2*y + 1) != 1 for x, y in indices):
                continue
            threshold = 6*3**(r + 2)*2**(v + 2)
            _, mask = packet([(3**x*2**y, threshold) for x, y in indices])
            grouped[mask.bit_count()] += 1
    print("Shared threshold triples by prime count", grouped)


def divisor_controls():
    cases = cubes = offending = 0
    for a in range(2, 9):
        for b in range(2, 7):
            d = 2**a*3**b
            for c in range(2, 2*a + 1):
                for e in range(2, 2*b + 1):
                    n = 1 + 2**(4*a - c)*3**(4*b - e)
                    if n > 10**11:
                        continue
                    cube = (4*a - c) % 3 == (4*b - e) % 3 == 0
                    bad = [t for t, _ in divisor_phi(n) if t < n and t % d == 1]
                    assert cube or not bad
                    cases += 1
                    cubes += cube
                    offending += bool(bad)
    assert 1 + 36*48**4 == 1 + 576**3
    print("Divisor checks, cube exceptions, offending labels", cases, cubes, offending)


def fixed_point_traces(height):
    """Independent four-trace experiment with no factorization in the producer."""
    alpha = (4*height + 17)//3
    base2 = 1 << alpha
    beta = 1
    while 3**beta < base2:
        beta += 1
    base3 = 3**beta
    rows = [row for group in halves(height).values() for row in group
            if row.a >= alpha and row.b >= beta]
    largest2, largest3 = max(row.a for row in rows), max(row.b for row in rows)
    smallest2, smallest3 = min(row.a for row in rows), min(row.b for row in rows)
    common = (1 << smallest2)*3**smallest3
    cap = sum((int(row.n) - 1)//common for row in rows)
    modulus = 5
    while modulus <= cap:
        modulus *= 5
    powers = ((largest2, largest3), (alpha - 1, largest3),
              (largest2, beta - 1), (alpha - 1, beta - 1))
    traces = [0]*4
    for row in rows:
        n = int(row.n)
        k = (n - 1)//(base2*base3)
        assert k*(base2 + base3) < base2*base3
        for j, (a, b) in enumerate(powers):
            fixed = gcd(n, pow(5, (1 << a)*3**b, n) - 1)
            traces[j] = (traces[j] + fixed) % modulus
    raw = traces[0] - traces[1] - traces[2] + traces[3]
    encoded = raw*pow(common, -1, modulus) % modulus
    value = encoded
    positions = []
    while value:
        b, x = smallest3, value
        while x % 3 == 0:
            x //= 3
            b += 1
        row = next(t for t in rows if t.b == b)
        value -= (int(row.n) - 1)//common
        assert value >= 0
        positions.append(row.r)
    assert positions == [row.r for row in rows if row.n.is_prime()]
    print("Fixed-point labels, modulus bits, decoded positions, score",
          len(rows), modulus.bit_length(), positions, encoded)


def large():
    log3 = arb(3).log()/arb(2).log()
    assert v_at(LAST) == 1
    print("Log2 individual setup index", HEIGHT - 1, HEIGHT + 1)
    print("Log2 lower bound on K", 3*HEIGHT + log3 + 1)
    assert 5**27 < 2**64 < MODULUS and MODULUS.bit_length() == 66
    # At most 63 r increments and at most 101 v decrements per packet.
    assert 63*log3 + 2 < 102
    assert 63*log3 + HEIGHT + 1 < HEIGHT + 101
    assert v_at(LAST - 64) >= 101
    for start in (128, LAST//2, LAST - 192):
        end = start + 63
        assert 2*(v_at(start) + 1) <= 4*v_at(end) + 2
        assert 2*(end + 1) <= 4*start + 2
        print("Block start, common log2 setup index",
              start, v_at(start) - 1 + end*log3)
    alpha, beta = 110_730_943, 69_863_447
    left, right = 17_465_862, 34_931_721
    assert (beta - 1)*log3 < alpha < beta*log3
    assert 4*(left - 1) + 2 < beta <= 4*left + 2
    assert 4*v_at(right + 1) + 2 < alpha <= 4*v_at(right) + 2
    assert 4*(HEIGHT + 2) + 6 < 3*alpha - 1
    print("Fixed-point group size", right - left + 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    large()
    divisor_controls()
    direct_controls()
    tested_packets()
    fixed_point_traces(117)
    print("CPU seconds", round(process_time() - started, 3))
